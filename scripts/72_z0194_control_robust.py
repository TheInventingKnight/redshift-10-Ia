"""STEP 1 (refined) — aperture/DQ systematics of the z0194 brightening.

The first control test found that *constant* field sources change by -38 % to
+71 % between the same two epochs, with a target ratio of 1.51 sitting inside
that distribution (z = 0.14).  This script isolates the cause by re-measuring
everything in several configurations:

  aperture radius      : 3, 6, 9 px   (0.12", 0.24", 0.36")
  DQ handling          : masked / unmasked
  background           : local annulus (as before)

For each configuration it prints the control ratio distribution and the target's
z-score, so we can see whether the "brightening" survives when the measurement
is made robust (large aperture, no DQ bias).
"""
import argparse
import json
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


def measure_cfg(sci, err, dq, wcs, ras, decs, r_ap, r_ann, use_dq, half=14):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sc = SkyCoord(np.asarray(ras) * u.deg, np.asarray(decs) * u.deg)
    px, py = wcs.world_to_pixel(sc)
    ny, nx = sci.shape
    out = []
    for x, y in zip(np.atleast_1d(px), np.atleast_1d(py)):
        if not (half + 1 < x < nx - half - 1 and half + 1 < y < ny - half - 1):
            out.append((np.nan, np.nan))
            continue
        xi, yi = int(round(x)), int(round(y))
        sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
        d = sci[sl].astype(float)
        e = err[sl].astype(float) if err is not None else np.ones_like(d)
        q = dq[sl] if dq is not None else np.zeros(d.shape, np.int16)
        good = np.isfinite(d)
        if use_dq:
            good &= (q == 0)
        f, fe = img.aperture_flux(np.where(good, d, np.nan), e ** 2, half, half,
                                  r_ap=r_ap, r_ann=r_ann)
        out.append((f, fe))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--quiet", type=int, default=224908640)
    ap.add_argument("--bright", type=int, default=200061690)
    ap.add_argument("--filter", default="F356W")
    ap.add_argument("--box", type=float, default=60.0)
    ap.add_argument("--nmax", type=int, default=40)
    ap.add_argument("--out", default="validation/z0194_control_robust")
    args = ap.parse_args()

    epochs = {"quiet2022": args.quiet, "bright2023": args.bright}
    files = {}
    for lab, obsid in epochs.items():
        prods = ctl.cal_products(obsid)
        keep = []
        for p in prods:
            # only the detector that actually contains the target: stacking
            # NRCALONG with NRCBLONG images mixes two different sky regions and
            # destroys the source detection (this was a real bug in pass 1).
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

    from astropy.wcs import WCS
    stacks, hdrs = {}, {}
    for lab, fl in files.items():
        arrs = []
        for f in fl:
            sci, err, dq, hdr = ctl.read_cal(f["path"])
            arrs.append(sci)
            hdrs[lab] = hdr
        stacks[lab] = np.nanmedian(np.array(arrs), axis=0)

    ref, refhdr = stacks["quiet2022"], hdrs["quiet2022"]
    cat = ctl.detect_sources(ref, refhdr, args.ra, args.dec, box_arcsec=args.box,
                             plo=0.02, phi=5.0)
    dsep = np.hypot((cat.ra - args.ra) * np.cos(np.radians(args.dec)),
                    cat.dec - args.dec) * 3600
    cat = cat[dsep > 0.8].sort_values("peak", ascending=False).head(args.nmax)
    print(f"{len(cat)} control sources in {args.box}\" box")
    ras = np.concatenate([[args.ra], cat.ra.to_numpy()])
    decs = np.concatenate([[args.dec], cat.dec.to_numpy()])
    names = ["z0194"] + [f"c{i:02d}" for i in range(len(cat))]

    cfgs = []
    for r_ap in (3.0, 6.0, 9.0):
        for use_dq in (True, False):
            cfgs.append(dict(r_ap=r_ap, r_ann=(r_ap + 4.0, r_ap + 9.0), use_dq=use_dq))
    results = []
    raw_rows = []
    diag_rows = []
    for cfg in cfgs:
        vals = {}
        for lab, fl in files.items():
            per = []
            for k, f in enumerate(fl):
                sci, err, dq, hdr = ctl.read_cal(f["path"])
                wcs = WCS(hdr, naxis=2)
                m = measure_cfg(sci, err, dq, wcs, ras, decs, cfg["r_ap"],
                                cfg["r_ann"], cfg["use_dq"])
                per.append(m[:, 0])
                # diagnostics for the target pixel in this dither
                from astropy.coordinates import SkyCoord as _SC
                import astropy.units as _u
                _w = WCS(hdr, naxis=2)
                _px, _py = _w.world_to_pixel(_SC(args.ra * _u.deg, args.dec * _u.deg))
                _px, _py = float(np.atleast_1d(_px)[0]), float(np.atleast_1d(_py)[0])
                _xi, _yi = int(round(_px)), int(round(_py))
                _d = sci[_yi - 6:_yi + 7, _xi - 6:_xi + 7]
                _q = dq[_yi - 6:_yi + 7, _xi - 6:_xi + 7] if dq is not None else None
                _e = err[_yi - 6:_yi + 7, _xi - 6:_xi + 7] if err is not None else None
                diag_rows.append(dict(
                    epoch=lab, dither=k, file=f["filename"],
                    px=float(_px), py=float(_py),
                    edge_dist_px=float(min(_px, _py, sci.shape[1] - _px, sci.shape[0] - _py)),
                    bkg=float(np.nanmedian(_d)), peak=float(np.nanmax(_d)),
                    dq_frac=float(np.mean(_q != 0)) if _q is not None else np.nan,
                    err_med=float(np.nanmedian(_e)) if _e is not None else np.nan,
                    pixar_sr=float(hdr.get("PIXAR_SR", np.nan)),
                    photmjsr=float(hdr.get("PHOTMJSR", np.nan)),
                    crval1=float(hdr.get("CRVAL1", np.nan)),
                    crval2=float(hdr.get("CRVAL2", np.nan))))
                for j, nm in enumerate(names):
                    raw_rows.append(dict(cfg=f"r{cfg['r_ap']:.0f}_dq{int(cfg['use_dq'])}",
                                         epoch=lab, dither=k, name=nm,
                                         flux=m[j, 0], flux_err=m[j, 1]))
            vals[lab] = np.nanmean(np.array(per), axis=0)
            vals[lab + "_scatter"] = np.nanstd(np.array(per), axis=0)
        q, b = vals["quiet2022"], vals["bright2023"]
        with np.errstate(all="ignore"):
            ratio = b / q
        delta = b - q
        ctrl = slice(1, None)
        good = np.isfinite(ratio[ctrl]) & np.isfinite(delta[ctrl]) & (q[ctrl] > 0.02)
        rr = ratio[ctrl][good]
        dd = delta[ctrl][good]
        res = dict(r_ap=cfg["r_ap"], use_dq=cfg["use_dq"], n_ctrl=int(good.sum()),
                   target_quiet=float(q[0]), target_bright=float(b[0]),
                   target_ratio=float(ratio[0]), target_delta=float(delta[0]),
                   ctrl_ratio_median=float(np.median(rr)) if len(rr) else np.nan,
                   ctrl_ratio_std=float(np.std(rr)) if len(rr) else np.nan,
                   ctrl_ratio_p16=float(np.percentile(rr, 16)) if len(rr) else np.nan,
                   ctrl_ratio_p84=float(np.percentile(rr, 84)) if len(rr) else np.nan,
                   ctrl_delta_median=float(np.median(dd)) if len(dd) else np.nan,
                   ctrl_delta_std=float(np.std(dd)) if len(dd) else np.nan,
                   z_ratio=float((ratio[0] - np.median(rr)) / max(np.std(rr), 1e-6))
                   if len(rr) else np.nan,
                   z_delta=float((delta[0] - np.median(dd)) / max(np.std(dd), 1e-6))
                   if len(dd) else np.nan,
                   frac_ctrl_ratio_ge=float(np.mean(rr >= ratio[0])) if len(rr) else np.nan)
        results.append(res)
        print(f"\nr_ap={cfg['r_ap']:.0f}px dq={cfg['use_dq']}: target "
              f"{q[0]:.3f}->{b[0]:.3f} (ratio {ratio[0]:.3f}); controls n={res['n_ctrl']} "
              f"ratio {res['ctrl_ratio_median']:.3f}±{res['ctrl_ratio_std']:.3f} "
              f"[{res['ctrl_ratio_p16']:.2f},{res['ctrl_ratio_p84']:.2f}] "
              f"-> z_ratio={res['z_ratio']:.2f}, frac>=target={res['frac_ctrl_ratio_ge']:.2f}")
    out = pd.DataFrame(results)
    out.to_csv(f"{args.out}_{args.filter}.csv", index=False)
    pd.DataFrame(raw_rows).to_csv(f"{args.out}_{args.filter}_raw.csv", index=False)
    print(f"\nwrote {args.out}_{args.filter}.csv")
    dd = pd.DataFrame(diag_rows)
    dd.to_csv(f"{args.out}_{args.filter}_diagnostics.csv", index=False)
    print("\n=== per-dither target diagnostics ===")
    print(dd[["epoch", "dither", "px", "py", "edge_dist_px", "bkg", "peak",
              "dq_frac", "err_med", "pixar_sr", "photmjsr"]].to_string(index=False))
    print("\nepoch means:")
    print(dd.groupby("epoch")[["px", "py", "edge_dist_px", "bkg", "peak", "dq_frac",
                               "err_med", "pixar_sr", "photmjsr"]].mean().to_string())
    for lab, fl in files.items():
        for f in fl:
            try:
                os.remove(f["path"])
            except OSError:
                pass


if __name__ == "__main__":
    main()
