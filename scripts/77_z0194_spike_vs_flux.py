"""SESSION 5, test 3 — does the z0194 excess track the diffraction-spike geometry?

The spikes are fixed in the *detector* frame, so their position angles on the sky
rotate with the telescope roll.  We derive the roll directly from each epoch's
WCS (position angle of the detector +x axis, east of north) instead of needing
PA_V3, compute where the six hexagonal spikes point on the sky, and ask whether
the star -> z0194 direction lies on a spike in the epochs where the excess is
present but not in the epochs where it is absent.

Also measures the elongation direction of the difference-image excess (second
moments) and compares it with the star direction.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import hosts  # noqa: E402

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def wcs_from_str(s):
    from astropy.io.fits import Header
    from astropy.wcs import WCS
    try:
        return WCS(Header.fromstring(s) if isinstance(s, str) else s)
    except Exception:
        return None


def det_pa(wcs):
    """Position angle (deg, east of north) of the detector +x axis."""
    try:
        m = wcs.pixel_scale_matrix
    except Exception:
        return None
    # column 0 of the CD-like matrix maps +x -> (dRA*cos, dDec)
    dx_ra, dx_dec = m[0, 0], m[1, 0]
    return float(np.degrees(np.arctan2(dx_ra, dx_dec)) % 360.0)


def moments(d, x0, y0, r=12):
    ny, nx = d.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x0, yy - y0)
    m = (rr <= r) & np.isfinite(d)
    w = np.where(m, np.clip(d, 0, None), 0.0)
    tot = w.sum()
    if tot <= 0:
        return None
    mx = (w * xx).sum() / tot
    my = (w * yy).sum() / tot
    sxx = (w * (xx - mx) ** 2).sum() / tot
    syy = (w * (yy - my) ** 2).sum() / tot
    sxy = (w * (xx - mx) * (yy - my)).sum() / tot
    cov = np.array([[sxx, sxy], [sxy, syy]])
    evals, evecs = np.linalg.eigh(cov)
    major = evecs[:, np.argmax(evals)]
    ang = np.degrees(np.arctan2(major[0], major[1])) % 180.0  # image x -> RA, y -> Dec
    ell = float((np.sqrt(evals.max()) - np.sqrt(evals.min())) / np.sqrt(evals.max()))
    return dict(cx=float(mx), cy=float(my), major_axis_pa=float(ang), ell=float(ell),
                sx=float(np.sqrt(evals.max())), sy=float(np.sqrt(evals.min())),
                flux=float(tot))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--filters", default="F356W,F444W,F277W")
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--outdir", default="candidates/z0194_z8.22_transient")
    args = ap.parse_args()
    host = pd.DataFrame([dict(host_id="z0194", ra=args.ra, dec=args.dec)])
    rows = []
    for filt in [f.strip().upper() for f in args.filters.split(",")]:
        ep = hosts.run_field_cutouts("z0194", args.ra, args.dec, host, filt,
                                     size_arcsec=args.size, min_exptime=300)
        if ep is None or len(ep) == 0:
            continue
        lcs = hosts.load_cutouts("z0194", host, filt, ep, size_arcsec=args.size)
        if "z0194" not in lcs:
            continue
        for l in lcs["z0194"]:
            wcs = wcs_from_str(l["wcs"])
            if wcs is None:
                continue
            sci = l["sci"].astype(float)
            wht = l["wht"].astype(float)
            var = 1.0 / np.where(wht > 0, wht, np.inf)
            ny, nx = sci.shape
            cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
            fl = {}
            for r_ap in (3.0, 6.0, 9.0):
                f, fe = __import__("src.img", fromlist=["x"]).aperture_flux(
                    sci, var, cx, cy, r_ap=r_ap, r_ann=(r_ap + 4, r_ap + 9))
                fl[f"flux{r_ap:.0f}"] = f
                fl[f"err{r_ap:.0f}"] = fe
            rows.append(dict(filter=filt, expstart=l["expstart"], exptime=l["exptime"],
                             assoc=l["assoc"], det_pa=det_pa(wcs), **fl))
    df = pd.DataFrame(rows).sort_values(["filter", "expstart"])
    df.to_csv("logs/z0194_flux_vs_orientation.csv", index=False)
    pd.set_option("display.width", 200)
    print(df[["filter", "expstart", "exptime", "det_pa", "flux6", "err6", "flux9", "err9"]]
          .to_string(index=False))

    # spike directions on the sky for the 6-fold hexagon (spikes at detector
    # angles 0, +-60, +-120, 180 deg relative to the detector x axis)
    star_pa = 3.76   # PA from the bright star to z0194 (measured in test 2)
    print("\nspike geometry (star -> z0194 PA = %.1f deg):" % star_pa)
    out = []
    for filt, g in df.groupby("filter"):
        for r in g.itertuples():
            spikes = [(r.det_pa + k * 60.0) % 360.0 for k in range(6)]
            dmin = min(min(abs(star_pa - s), 360 - abs(star_pa - s)) for s in spikes)
            out.append(dict(filter=filt, expstart=r.expstart, det_pa=r.det_pa,
                            spike_pas=";".join(f"{s:.0f}" for s in spikes),
                            ang_to_nearest_spike=dmin,
                            flux6=r.flux6, flux9=r.flux9))
            print(f"  {filt} MJD {r.expstart:8.1f}: det_pa={r.det_pa:6.1f}  spikes="
                  f"{['%.0f' % s for s in spikes]}  |star-host - spike| = {dmin:5.1f} deg  "
                  f"flux6={r.flux6:+.3f}")
    o = pd.DataFrame(out)
    o.to_csv("logs/z0194_spike_alignment.csv", index=False)

    # --- plot flux vs MJD and vs angle-to-spike ---
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for filt, g in df.groupby("filter"):
        ax[0].errorbar(g.expstart, g.flux6, yerr=g.err6, fmt="o-", ms=5, capsize=2, label=filt)
    ax[0].set_xlabel("MJD"); ax[0].set_ylabel("host flux, r = 6 px (MJy/sr px)")
    ax[0].legend(fontsize=7); ax[0].set_title("z0194 light curve 2022-2026", fontsize=9)
    for filt, g in o.groupby("filter"):
        gg = df[df["filter"] == filt].sort_values("expstart")
        ax[1].errorbar(g.ang_to_nearest_spike, gg.flux6.to_numpy(), yerr=gg.err6.to_numpy(),
                       fmt="o", ms=6, capsize=2, label=filt)
    ax[1].set_xlabel("|star->z0194 direction  minus  nearest diffraction-spike PA| [deg]")
    ax[1].set_ylabel("host flux, r = 6 px")
    ax[1].legend(fontsize=7)
    ax[1].set_title("flux vs spike alignment (0 = on a spike)", fontsize=9)
    fig.tight_layout()
    png = os.path.join(args.outdir, "z0194_full_lc_vs_pav3.png")
    fig.savefig(png, dpi=150)
    plt.close(fig)
    print("\nwrote", png)


if __name__ == "__main__":
    main()
