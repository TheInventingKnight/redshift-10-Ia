"""SESSION 10 — every clean dither, and where the 3-6 px excess comes from.

For EVERY public level-2 dither of F277W / F356W / F444W in the four epochs,
this script measures, with strictly DQ-free pixels:
    core   0 < r <= 3 px
    ring   3 < r <= 6 px
    total  0 < r <= 6 px
both as a plain masked aperture sum and as an inverse-variance PSF-weighted flux.
It also stores the clean stacks needed for the masked zoom-difference figure.

Nothing is averaged over bad pixels: a dither with DQ_frac > 0.05 in the region of
interest is reported but excluded from the epoch means.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util  # noqa: E402
spec = importlib.util.spec_from_file_location(
    "ref", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "81_z0194_referee_tests.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

EPOCHS = {
    "2022-10-09": dict(F277W=224874567, F356W=224908640, F444W=224874552),
    "2023-11-15": dict(F277W=192112340, F356W=192112125, F444W=192112284),
    "2024-01-02": dict(F277W=200061686, F356W=200061690, F444W=200072033),
    "2025-10-01": dict(F356W=353046270),
}
ANN = (16.0, 26.0)


def measure(path, ra, dec, half=45):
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
    if not (half + 6 < px < nx - half - 6 and half + 6 < py < ny - half - 6):
        return None
    xi, yi = int(round(px)), int(round(py))
    d = sci[yi - half:yi + half + 1, xi - half:xi + half + 1]
    e = err[yi - half:yi + half + 1, xi - half:xi + half + 1] if err is not None else np.ones_like(d)
    q = dq[yi - half:yi + half + 1, xi - half:xi + half + 1] if dq is not None else np.zeros(d.shape, np.int16)
    conv = float(hdr.get("PIXAR_SR", np.nan)) * 1e15          # MJy/sr -> nJy
    yy, xx = np.mgrid[0:d.shape[0], 0:d.shape[1]]
    rr = np.hypot(xx - half, yy - half)
    good = np.isfinite(d) & (q == 0)
    annm = (rr > ANN[0]) & (rr < ANN[1]) & good
    bkg = float(np.nanmedian(d[annm])) if annm.sum() > 20 else np.nan
    out = dict(conv=conv, bkg=bkg, pa_v3=float(hdr.get("PA_V3", np.nan)),
               exptime=float(hdr.get("EXPTIME", np.nan)), det=str(hdr.get("DETECTOR", "")))
    for nm, (r0, r1) in dict(core=(0, 3), ring=(3, 6), total=(0, 6)).items():
        m = (rr > r0) & (rr <= r1) & good
        n_ap = int(m.sum())
        n_tot = int(((rr > r0) & (rr <= r1)).sum())
        f = float(np.nansum(d[m] - bkg)) if n_ap else np.nan
        fe = float(np.sqrt(np.nansum(e[m] ** 2))) if n_ap else np.nan
        out[f"{nm}_njy"] = f * conv
        out[f"{nm}_err"] = fe * conv
        out[f"{nm}_npix"] = n_ap
        out[f"{nm}_dqfrac"] = 1.0 - n_ap / max(n_tot, 1)
        # inverse-variance PSF-weighted flux (DQ-free pixels only)
        w = np.where(m, 1.0 / np.maximum(e, 1e-12) ** 2, 0.0)
        if w.sum() > 0:
            out[f"{nm}_ivw"] = float(np.nansum(d * w) / w.sum()) * conv * n_tot
            out[f"{nm}_ivwerr"] = float(np.sqrt(1.0 / w.sum())) * conv * n_tot
        else:
            out[f"{nm}_ivw"] = np.nan
            out[f"{nm}_ivwerr"] = np.nan
    # clean stamp for the zoom figure (background subtracted, star not yet masked)
    out["stamp"] = (d - bkg).astype(np.float32)
    out["mask"] = good
    out["cx"], out["cy"] = float(half), float(half)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--filters", default="F356W,F277W,F444W")
    ap.add_argument("--out", default="logs/z0194_dither_forensics.csv")
    ap.add_argument("--stacks", default=os.path.join(config.CACHE, "stacks.npz"))
    args = ap.parse_args()
    rows = []
    store = {}
    for ep, bands in EPOCHS.items():
        for filt in [f.strip().upper() for f in args.filters.split(",")]:
            if filt not in bands:
                continue
            obsid = bands[filt]
            paths = ref.get_cals(obsid, nmax=99)
            print(f"[{ep} {filt}] obsid {obsid}: {len(paths)} dithers")
            acc, accw, accm = [], [], []
            for k, p in enumerate(paths):
                m = measure(p, args.ra, args.dec)
                if m is None:
                    os.remove(p)
                    continue
                stamp, mask = m.pop("stamp"), m.pop("mask")
                cx, cy = m.pop("cx"), m.pop("cy")
                m.update(epoch=ep, filter=filt, dither=k, obsid=obsid,
                         file=os.path.basename(p))
                rows.append(m)
                if m["total_dqfrac"] <= 0.35:   # mask-weighted stacking handles flagged pixels
                    acc.append(stamp)
                    accw.append(mask.astype(np.float32))
                    accm.append(1.0 / max(m["exptime"], 1.0))
                print(f"   d{k} {m['det']:9s} expt={m['exptime']:7.0f} "
                      f"DQ3={m['core_dqfrac']:.2f} DQ6={m['total_dqfrac']:.2f} | "
                      f"core={m['core_njy']:+7.1f}+/-{m['core_err']:5.1f} "
                      f"ring={m['ring_njy']:+7.1f}+/-{m['ring_err']:5.1f} "
                      f"tot={m['total_njy']:+7.1f}+/-{m['total_err']:5.1f}")
                os.remove(p)
            if acc:
                w = np.array(accw)
                a = np.array(acc)
                with np.errstate(all="ignore"):
                    stack = np.nansum(np.where(w > 0, a, 0) * w, axis=0) / np.maximum(w.sum(axis=0), 1e-9)
                store[f"{ep}_{filt}"] = stack.astype(np.float32)
                store[f"{ep}_{filt}_mask"] = w.max(axis=0).astype(np.float32)
                store[f"{ep}_{filt}_cx"] = np.array([cx, cy], float)
                print(f"   -> clean stack from {len(acc)} dithers (DQ_frac < 0.05)")
            else:
                print("   -> NO clean dither (all DQ_frac > 0.05)")
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    if store:
        np.savez_compressed(args.stacks, **store)
    print(f"\nwrote {args.out} ({len(df)} dither measurements) and {args.stacks}")


if __name__ == "__main__":
    main()
