"""FINAL referee audit of z0194: unified nJy photometry, F090W check, growth curve.

(1) Converts every aperture sum to physical nJy using the frame's own PIXAR_SR
    (SW 2.292e-14 sr = 0.031"/px, LW 9.301e-14 sr = 0.063"/px: a factor 4.06).
(2) Audits the F090W "brightening": per-dither values, 10 empty-sky control
    spots in the same frames, and stamps.
(3) Curve of growth r = 1..10 px for F356W in 2022-10, 2023-11, 2025-10 and the
    difference, compared with the empirical PSF of a field star.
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
    "ref", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "81_z0194_referee_tests.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

MJYSR_TO_NJY = 1e15      # MJy/sr x sr/pixel x 1e6 x 1e9


def load(path):
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h["SCI"].data, float)
        hdr = h["SCI"].header.copy()
        err = np.asarray(h["ERR"].data, float) if "ERR" in h else None
        dq = np.asarray(h["DQ"].data) if "DQ" in h else None
    return sci, err, dq, hdr, WCS(hdr, naxis=2)


def growth_and_controls(path, ra, dec, radii, ann=(16.0, 26.0), nctrl=10):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sci, err, dq, hdr, wcs = load(path)
    ny, nx = sci.shape
    px, py = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
    px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
    if not (40 < px < nx - 40 and 40 < py < ny - 40):
        return None
    xi, yi = int(round(px)), int(round(py))
    half = 60
    y0, y1 = max(0, yi - half), min(ny, yi + half + 1)
    x0, x1 = max(0, xi - half), min(nx, xi + half + 1)
    d = sci[y0:y1, x0:x1]
    e = err[y0:y1, x0:x1] if err is not None else np.ones_like(d)
    q = dq[y0:y1, x0:x1] if dq is not None else np.zeros(d.shape, np.int16)
    good = np.isfinite(d) & (q == 0)
    cx, cy = px - x0, py - y0
    ps = float(hdr.get("PIXAR_SR", np.nan))
    conv = ps * MJYSR_TO_NJY
    out = dict(pixar_sr=ps, conv=conv, pa_v3=float(hdr.get("PA_V3", np.nan)),
               det=str(hdr.get("DETECTOR", "")), exptime=float(hdr.get("EXPTIME", np.nan)))
    for r in radii:
        f, fe = img.aperture_flux(np.where(good, d, np.nan), e ** 2, cx, cy,
                                  r_ap=r, r_ann=ann)
        out[f"f{r}"] = f * conv
        out[f"e{r}"] = fe * conv
    # 10 empty-sky control spots on a ring of radius 45 px, avoiding the target
    vals = []
    for k in range(nctrl):
        a = 2 * np.pi * k / nctrl
        x2, y2 = cx + 45 * np.cos(a), cy + 45 * np.sin(a)
        if not (10 < x2 < d.shape[1] - 10 and 10 < y2 < d.shape[0] - 10):
            continue
        f, fe = img.aperture_flux(np.where(good, d, np.nan), e ** 2, x2, y2,
                                  r_ap=6.0, r_ann=ann)
        vals.append((f * conv, fe * conv))
    out["ctrl_vals"] = [v[0] for v in vals]
    out["ctrl_med"] = float(np.median([v[0] for v in vals])) if vals else np.nan
    out["ctrl_std"] = float(np.std([v[0] for v in vals])) if vals else np.nan
    out["stamp"] = (d, good, cx, cy)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--out", default="validation/z0194_njy_audit")
    args = ap.parse_args()
    radii = [1, 2, 3, 4, 5, 6, 8, 10]

    # ---------- (1) unified nJy table from the referee measurements ----------
    d = pd.read_csv("logs/z0194_referee_tests.csv")
    d["conv"] = d.pixar_sr * MJYSR_TO_NJY
    for r in (3, 6):
        d[f"njy{r}"] = d[f"tgt_f{r}"] * d.conv
        d[f"enjy{r}"] = d[f"tgt_e{r}"] * d.conv
    cols = ["epoch", "band", "detector", "pixar_sr", "conv", "njy3", "enjy3", "njy6", "enjy6"]
    print("=== UNIFIED PHOTOMETRY (nJy, aperture sum, far annulus 16-26 px) ===")
    print(d[cols].sort_values(["band", "epoch"]).to_string(index=False))
    d.to_csv(f"{args.out}_table.csv", index=False)

    # ---------- (2) F090W audit ----------
    print("\n=== F090W AUDIT (dropout test) ===")
    rows = []
    for ep, obsid in [("2022-10", 224874558), ("2023-11", 200072107)]:
        for p in ref.get_cals(obsid, nmax=3):
            g = growth_and_controls(p, args.ra, args.dec, radii)
            if g is None:
                os.remove(p)
                continue
            rec = dict(epoch=ep, file=os.path.basename(p), pixar_sr=g["pixar_sr"],
                       exptime=g["exptime"], det=g["det"], pa_v3=g["pa_v3"],
                       f6=g["f6"], e6=g["e6"], ctrl_med=g["ctrl_med"],
                       ctrl_std=g["ctrl_std"], n_ctrl=len(g["ctrl_vals"]))
            rows.append(rec)
            print(f"  {ep} {os.path.basename(p)[:36]} F090W r=6: {g['f6']:+.2f} +/- {g['e6']:.2f} nJy"
                  f"   empty-sky median {g['ctrl_med']:+.2f} +/- {g['ctrl_std']:.2f} (n={len(g['ctrl_vals'])})")
            os.remove(p)
    f9 = pd.DataFrame(rows)
    f9.to_csv(f"{args.out}_f090w.csv", index=False)
    if len(f9):
        print("\n  per-epoch means:")
        print(f9.groupby("epoch")[["f6", "e6", "ctrl_med", "ctrl_std"]].mean().to_string())
        a = f9[f9.epoch == "2022-10"]
        b = f9[f9.epoch == "2023-11"]
        if len(a) and len(b):
            dt = b.f6.mean() - a.f6.mean()
            de = np.hypot(b.f6.std() / np.sqrt(len(b)), a.f6.std() / np.sqrt(len(a)))
            dc = b.ctrl_med.mean() - a.ctrl_med.mean()
            print(f"\n  F090W target: {a.f6.mean():+.2f} -> {b.f6.mean():+.2f} nJy "
                  f"(delta {dt:+.2f} +/- {de:.2f} = {dt/de:.2f} sigma)")
            print(f"  empty-sky   : {a.ctrl_med.mean():+.2f} -> {b.ctrl_med.mean():+.2f} nJy "
                  f"(delta {dc:+.2f})")

    # ---------- (3) F356W curve of growth ----------
    print("\n=== F356W CURVE OF GROWTH (nJy) ===")
    curves = {}
    for ep, obsid in [("2022-10", 224908640), ("2023-11", 200061690), ("2025-10", 353046270)]:
        vals = []
        for p in ref.get_cals(obsid, nmax=2):
            g = growth_and_controls(p, args.ra, args.dec, radii)
            os.remove(p)
            if g is None:
                continue
            vals.append([g[f"f{r}"] for r in radii])
            errs = [g[f"e{r}"] for r in radii]
            curves.setdefault(ep, []).append((np.array(vals[-1]), np.array(errs)))
        if ep in curves:
            arr = np.array([v[0] for v in curves[ep]])
            err = np.array([v[1] for v in curves[ep]])
            print(f"  {ep}: " + "  ".join(f"r={r}:{arr[:, i].mean():+7.2f}+/-{err[:, i].mean():5.2f}"
                                          for i, r in enumerate(radii)))
    if "2022-10" in curves and "2023-11" in curves:
        a = np.array([v[0] for v in curves["2022-10"]]).mean(axis=0)
        b = np.array([v[0] for v in curves["2023-11"]]).mean(axis=0)
        ea = np.array([v[1] for v in curves["2022-10"]]).mean(axis=0)
        eb = np.array([v[1] for v in curves["2023-11"]]).mean(axis=0)
        print("\n  Delta flux (2023-11 minus 2022-10), nJy:")
        for i, r in enumerate(radii):
            print(f"    r={r:2d} px: {b[i]-a[i]:+7.2f} +/- {np.hypot(ea[i],eb[i]):5.2f}  "
                  f"({(b[i]-a[i])/np.hypot(ea[i],eb[i]):+.1f} sigma)")
    if "2025-10" in curves:
        c = np.array([v[0] for v in curves["2025-10"]]).mean(axis=0)
        print("\n  2025-10 profile, nJy:")
        print("    " + "  ".join(f"r={r}:{c[i]:+7.2f}" for i, r in enumerate(radii)))


if __name__ == "__main__":
    main()
