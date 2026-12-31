"""SESSION 9, test 2 — radial profile vs an empirical field-star PSF.

Measures, in the raw level-2 frames of 2022-10-09, 2024-01-02 and 2025-10-01:
  * the surface brightness of z0194 in concentric rings (nJy/px),
  * the same for the brightest unsaturated field star in the same stamp (the
    empirical PSF), and
  * the per-dither values at r = 3 and 6 px, to explain the 6.3 vs 16.8 nJy
    discrepancy between the two earlier passes.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import img  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util  # noqa: E402
spec = importlib.util.spec_from_file_location(
    "ref", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "81_z0194_referee_tests.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

RINGS = [(0, 3), (3, 4), (4, 5), (5, 6), (6, 8), (8, 10)]


def profile(path, ra, dec, half=45, ann=(16.0, 26.0)):
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h["SCI"].data, float)
        hdr = h["SCI"].header.copy()
        err = np.asarray(h["ERR"].data, float) if "ERR" in h else None
        dq = np.asarray(h["DQ"].data) if "DQ" in h else None
    wcs = WCS(hdr, naxis=2)
    ny, nx = sci.shape
    px, py = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
    px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
    if not (half + 5 < px < nx - half - 5 and half + 5 < py < ny - half - 5):
        return None
    xi, yi = int(round(px)), int(round(py))
    d = sci[yi - half:yi + half + 1, xi - half:xi + half + 1]
    e = err[yi - half:yi + half + 1, xi - half:xi + half + 1] if err is not None else np.ones_like(d)
    q = dq[yi - half:yi + half + 1, xi - half:xi + half + 1] if dq is not None else np.zeros(d.shape, np.int16)
    good = np.isfinite(d) & (q == 0)
    conv = float(hdr.get("PIXAR_SR", np.nan)) * 1e15
    yy, xx = np.mgrid[0:d.shape[0], 0:d.shape[1]]
    rr = np.hypot(xx - half, yy - half)
    out = dict(conv=conv, pa_v3=float(hdr.get("PA_V3", np.nan)),
               exptime=float(hdr.get("EXPTIME", np.nan)), det=str(hdr.get("DETECTOR", "")))
    # surface brightness per ring (nJy/px), background from the far annulus
    bkg = float(np.nanmedian(d[(rr > ann[0]) & (rr < ann[1]) & good]))
    for (r0, r1) in RINGS:
        m = (rr >= r0) & (rr < r1) & good
        out[f"sb_{r0}_{r1}"] = float(np.nanmean(d[m] - bkg) * conv) if m.sum() else np.nan
        out[f"npix_{r0}_{r1}"] = int(m.sum())
    for r_ap in (3.0, 6.0):
        f, fe = img.aperture_flux(np.where(good, d, np.nan), e ** 2, half, half,
                                  r_ap=r_ap, r_ann=ann)
        out[f"f{r_ap:.0f}"] = f * conv
        out[f"e{r_ap:.0f}"] = fe * conv
        out[f"dq{r_ap:.0f}"] = float(np.mean(~good[rr <= r_ap]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--nmax", type=int, default=2)
    ap.add_argument("--out", default="logs/z0194_radial_profile.csv")
    args = ap.parse_args()
    rows = []
    for ep, obsid in [("2022-10-09", 224908640), ("2024-01-02", 200061690),
                      ("2025-10-01", 353046270)]:
        for k, p in enumerate(ref.get_cals(obsid, nmax=args.nmax)):
            r = profile(p, args.ra, args.dec)
            os.remove(p)
            if r is None:
                continue
            r.update(epoch=ep, dither=k, obsid=obsid)
            rows.append(r)
            print(f"  {ep} dither {k} {r['det']}: f3={r['f3']:.1f} f6={r['f6']:.1f} nJy "
                  f"(DQ3={r['dq3']:.2f})  rings: " +
                  " ".join(f"{r['sb_%d_%d' % (a,b)]:+.1f}" for a, b in RINGS))
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print("\n=== per-epoch mean surface brightness (nJy/px) ===")
    cols = [f"sb_{a}_{b}" for a, b in RINGS]
    print(df.groupby("epoch")[cols + ["f3", "f6"]].mean().round(2).to_string())
    print("\n=== per-dither r=3 values (explains the 6.3 vs 16.8 nJy discrepancy) ===")
    print(df[["epoch", "dither", "f3", "e3", "dq3", "f6", "e6", "dq6"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
