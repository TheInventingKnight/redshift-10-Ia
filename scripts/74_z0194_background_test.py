"""STEP 1 (decisive) — is the z0194 "excess" a background/halo artifact?

A bright star sits ~2" from z0194.  Its diffraction halo differs between epochs
because the dithers sample the PSF differently.  An aperture-flux error of
delta_b per pixel over N_ap = 28 pixels mimics the entire reported excess
(0.004 MJy/sr x 28 = 0.112 MJy/sr px).

This script measures, in every dither of both epochs:
  * the median background in annuli at r = 5-10, 10-15, 15-25, 25-40, 40-60 px
    around the host (mapping the star's halo gradient),
  * the host flux with several background definitions:
      - local annulus (6-11 px, the original method)
      - annulus 15-25 px, 25-40 px (further from the star)
      * a *global* background from the same annulus in the OTHER epoch
        (i.e. forcing the same background for both epochs)
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util  # noqa: E402
spec = importlib.util.spec_from_file_location(
    "ctl", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "71_z0194_control_test.py"))
ctl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ctl)

RADII = [(5, 10), (10, 15), (15, 25), (25, 40), (40, 60)]


def measure(path, ra, dec, r_ap=3.0, bkg_ann=(6, 11), half=70):
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sci, err, dq, hdr = ctl.read_cal(path)
    wcs = WCS(hdr, naxis=2)
    px, py = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
    px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
    ny, nx = sci.shape
    if not (half < px < nx - half and half < py < ny - half):
        return None
    xi, yi = int(round(px)), int(round(py))
    d = sci[yi - half:yi + half + 1, xi - half:xi + half + 1].astype(float)
    q = dq[yi - half:yi + half + 1, xi - half:xi + half + 1] if dq is not None else None
    yy, xx = np.mgrid[0:2 * half + 1, 0:2 * half + 1]
    rr = np.hypot(xx - half, yy - half)
    good = np.isfinite(d)
    if q is not None:
        good &= (q == 0)
    out = {}
    for (r0, r1) in RADII:
        m = (rr >= r0) & (rr <= r1) & good
        out[f"bkg_{r0}_{r1}"] = float(np.median(d[m])) if m.sum() > 20 else np.nan
    ap = (rr <= r_ap) & good
    out["ap_sum"] = float(np.sum(d[ap]))
    out["n_ap"] = int(ap.sum())
    for (r0, r1) in [(6, 11), (15, 25), (25, 40)]:
        m = (rr >= r0) & (rr <= r1) & good
        if m.sum() > 20:
            b = float(np.median(d[m]))
            out[f"flux_bkg{r0}_{r1}"] = out["ap_sum"] - b * out["n_ap"]
        else:
            out[f"flux_bkg{r0}_{r1}"] = np.nan
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--quiet", type=int, default=224908640)
    ap.add_argument("--bright", type=int, default=200061690)
    ap.add_argument("--filter", default="F356W")
    ap.add_argument("--out", default="validation/z0194_background_test")
    args = ap.parse_args()

    files = {}
    for lab, obsid in [("quiet2022", args.quiet), ("bright2023", args.bright)]:
        keep = []
        for p in ctl.cal_products(obsid):
            if p["detector"] != "nrcalong":
                continue
            dest = os.path.join(ctl.CAL, p["filename"])
            try:
                ctl.download_mast(p["dataURI"], dest)
                keep.append(dict(**p, path=dest))
            except Exception as exc:
                print(f"  !! {p['filename']}: {exc}")
        files[lab] = keep
        print(f"[{lab}] {len(keep)} files")

    rows = []
    for lab, fl in files.items():
        for k, f in enumerate(fl):
            m = measure(f["path"], args.ra, args.dec)
            if m is None:
                continue
            m.update(epoch=lab, dither=k, file=f["filename"])
            rows.append(m)
    df = pd.DataFrame(rows)
    df.to_csv(f"{args.out}_{args.filter}.csv", index=False)
    pd.set_option("display.width", 240)
    cols = ["epoch", "dither", "n_ap", "ap_sum"] + [f"bkg_{a}_{b}" for a, b in RADII] + \
           ["flux_bkg6_11", "flux_bkg15_25", "flux_bkg25_40"]
    print(df[cols].to_string(index=False))
    g = df.groupby("epoch")[cols[2:]].mean()
    print("\nepoch means:\n", g.to_string())
    print("\nbackground difference (bright - quiet) by radius:")
    for a, b in RADII:
        k = f"bkg_{a}_{b}"
        d = g.loc["bright2023", k] - g.loc["quiet2022", k]
        print(f"  r={a:2d}-{b:2d} px: quiet {g.loc['quiet2022', k]:+.4f}  "
              f"bright {g.loc['bright2023', k]:+.4f}  diff {d:+.4f} MJy/sr")
    print("\nhost flux with different background definitions (MJy/sr px):")
    for k in ["flux_bkg6_11", "flux_bkg15_25", "flux_bkg25_40"]:
        q = g.loc["quiet2022", k]
        b = g.loc["bright2023", k]
        print(f"  {k}: quiet {q:.3f} bright {b:.3f} ratio {b/q:.3f}")
    for lab, fl in files.items():
        for f in fl:
            try:
                os.remove(f["path"])
            except OSError:
                pass


if __name__ == "__main__":
    main()
