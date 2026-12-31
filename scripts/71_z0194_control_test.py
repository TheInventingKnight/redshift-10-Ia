"""STEP 1 — hostile control test for z0194: 20-30 same-detector field sources.

The bright epoch (obsid 200061690, 2023-11-26) has a per-dither scatter 2.5x
larger than the quiet epoch (obsid 224908640, 2022-10-01).  Before believing a
36.7 % brightening we measure 20-30 *constant* field sources of similar
brightness on the SAME detector (NRCALONG) in BOTH epochs, with the identical
aperture, annulus and background method, in every dither.

Outputs
  validation/z0194_controls_<filter>.csv   per-source quiet/bright fluxes
  validation/z0194_control_stats.json      the ratio distribution + z-score
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402

CAL = os.path.join(config.CACHE, "cal_audit")


def cal_products(obsid):
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    if len(o) == 0:
        return []
    pl = Observations.get_product_list(o)
    out = []
    for r in pl:
        fn = str(r["productFilename"])
        if fn.endswith("_cal.fits"):
            out.append(dict(filename=fn, dataURI=str(r["dataURI"]),
                            filt=str(o["filters"][0]), exptime=float(o["t_exptime"][0]),
                            t_min=float(o["t_min"][0]), detector=fn.split("_")[-2]))
    return sorted(out, key=lambda r: r["filename"])


def download_mast(uri, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    import requests
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri
    with requests.get(url, stream=True, timeout=1200) as r:
        r.raise_for_status()
        tmp = dest + ".part"
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def read_cal(path):
    from astropy.io import fits
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h["SCI"].data, dtype=np.float32)
        hdr = h["SCI"].header.copy()
        err = np.asarray(h["ERR"].data, dtype=np.float32) if "ERR" in h else None
        dq = np.asarray(h["DQ"].data) if "DQ" in h else None
    return sci, err, dq, hdr


def detect_sources(sci, hdr, ra0, dec0, box_arcsec=20.0, fwhm_px=2.4,
                   plo=0.05, phi=3.0):
    """Detect compact sources in a box around (ra0, dec0); return sky positions."""
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    wcs = WCS(hdr, naxis=2)
    ny, nx = sci.shape
    px0, py0 = wcs.world_to_pixel(SkyCoord(ra0 * u.deg, dec0 * u.deg))
    half = int(box_arcsec / 2 / 0.031)
    x0, x1 = max(0, int(px0) - half), min(nx, int(px0) + half)
    y0, y1 = max(0, int(py0) - half), min(ny, int(py0) + half)
    sub = sci[y0:y1, x0:x1].astype(float)
    if sub.size == 0:
        return pd.DataFrame()
    _, med, std = sigma_clipped_stats(sub, sigma=3.0)
    daofind = DAOStarFinder(fwhm=fwhm_px, threshold=8.0 * std,
                            sharpness_range=(0.3, 1.0), roundness_range=(-0.6, 0.6))
    tbl = daofind(sub - med)
    if tbl is None:
        return pd.DataFrame()
    rows = []
    for r in tbl:
        x = float(r["x_centroid"]) + x0
        y = float(r["y_centroid"]) + y0
        peak = float(r["peak"]) + med
        if not (plo <= peak <= phi):
            continue
        sc = wcs.pixel_to_world(x, y)
        rows.append(dict(ra=float(sc.ra.deg), dec=float(sc.dec.deg),
                         x=float(x), y=float(y), peak=float(peak),
                         sharp=float(r["sharpness"]), round=float(r["roundness1"])))
    return pd.DataFrame(rows)


def measure(img_arr, err_arr, dq_arr, wcs, ras, decs, r_ap=3.0, r_ann=(6.0, 11.0)):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    sc = SkyCoord(np.asarray(ras) * u.deg, np.asarray(decs) * u.deg)
    px, py = wcs.world_to_pixel(sc)
    ny, nx = img_arr.shape
    out = []
    for x, y in zip(np.atleast_1d(px), np.atleast_1d(py)):
        if not (15 < x < nx - 15 and 15 < y < ny - 15):
            out.append((np.nan, np.nan, np.nan, np.nan, np.nan))
            continue
        xi, yi = int(round(x)), int(round(y))
        sl = (slice(yi - 15, yi + 16), slice(xi - 15, xi + 16))
        d = img_arr[sl].astype(float)
        e = err_arr[sl].astype(float) if err_arr is not None else np.ones_like(d)
        q = dq_arr[sl] if dq_arr is not None else np.zeros(d.shape, np.int16)
        yy, xx = np.mgrid[0:31, 0:31]
        rr = np.hypot(xx - 15, yy - 15)
        ap = rr <= r_ap
        an = (rr >= r_ann[0]) & (rr <= r_ann[1])
        good = np.isfinite(d) & (q == 0)
        f, fe = img.aperture_flux(np.where(good, d, np.nan), e ** 2, 15, 15,
                                  r_ap=r_ap, r_ann=r_ann)
        bkg = np.nanmedian(np.where(an & good, d, np.nan))
        dq_frac = float(np.mean(q[ap] != 0))
        out.append((f, fe, bkg, dq_frac, float(np.nanmax(np.where(ap & good, d, np.nan)))))
    return np.array(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--quiet", type=int, default=224908640)
    ap.add_argument("--bright", type=int, default=200061690)
    ap.add_argument("--filter", default="F356W")
    ap.add_argument("--nmax", type=int, default=30)
    ap.add_argument("--out", default="validation/z0194_controls")
    args = ap.parse_args()

    epochs = {"quiet2022": args.quiet, "bright2023": args.bright}
    files = {}
    for lab, obsid in epochs.items():
        prods = [p for p in cal_products(obsid) if p["detector"] in
                 ("nrcalong", "nrcblong", "nrca1", "nrca2", "nrca3", "nrca4",
                  "nrcb1", "nrcb2", "nrcb3", "nrcb4")]
        print(f"[{lab}] obsid {obsid}: {len(prods)} cal files "
              f"({sum(p['size_mb'] if 'size_mb' in p else 118 for p in prods):.0f} MB)")
        keep = []
        for p in prods:
            dest = os.path.join(CAL, p["filename"])
            try:
                download_mast(p["dataURI"], dest)
            except Exception as exc:
                print(f"   !! {p['filename']}: {exc}")
                continue
            keep.append(dict(**p, path=dest))
        files[lab] = keep
        print(f"   {len(keep)} downloaded")

    # ---- detect control sources in the quiet-epoch stack ----
    from astropy.wcs import WCS
    stacks = {}
    for lab, fl in files.items():
        arrs, hdr0 = [], None
        for f in fl:
            sci, err, dq, hdr = read_cal(f["path"])
            arrs.append(sci)
            if hdr0 is None:
                hdr0 = hdr
        stacks[lab] = (np.nanmedian(np.array(arrs), axis=0), hdr0)
        print(f"[{lab}] stacked {len(arrs)} dithers, shape {stacks[lab][0].shape}")

    ref, refhdr = stacks["quiet2022"]
    cat = detect_sources(ref, refhdr, args.ra, args.dec)
    print(f"detected {len(cat)} candidate control sources in a 20\" box")
    if len(cat) == 0:
        print("no controls found")
        return
    # exclude sources within 0.6" of the target
    dsep = np.hypot((cat.ra - args.ra) * np.cos(np.radians(args.dec)),
                    cat.dec - args.dec) * 3600
    cat = cat[dsep > 0.6].copy()
    cat = cat.sort_values("peak", ascending=False).head(args.nmax).reset_index(drop=True)
    print(f"{len(cat)} control sources kept (peak {cat.peak.min():.2f}-{cat.peak.max():.2f} MJy/sr)")

    ras = np.concatenate([[args.ra], cat.ra.to_numpy()])
    decs = np.concatenate([[args.dec], cat.dec.to_numpy()])
    names = ["z0194"] + [f"ctrl{i:02d}" for i in range(len(cat))]

    rows = []
    for lab, fl in files.items():
        for k, f in enumerate(fl):
            sci, err, dq, hdr = read_cal(f["path"])
            wcs = WCS(hdr, naxis=2)
            m = measure(sci, err, dq, wcs, ras, decs)
            for j, nm in enumerate(names):
                rows.append(dict(epoch=lab, dither=k, name=nm, ra=ras[j], dec=decs[j],
                                 flux=m[j, 0], flux_err=m[j, 1], bkg=m[j, 2],
                                 dq_frac=m[j, 3], peak=m[j, 4], exptime=f["exptime"],
                                 filt=f["filt"]))
    df = pd.DataFrame(rows)
    out_csv = f"{args.out}_{args.filter}.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")

    # ---- per-source epoch means and the ratio distribution ----
    g = df.groupby(["name", "epoch"]).agg(flux=("flux", "mean"),
                                          scatter=("flux", "std"),
                                          err=("flux_err", "median"),
                                          bkg=("bkg", "mean"),
                                          dq=("dq_frac", "mean"),
                                          peak=("peak", "mean"),
                                          n=("flux", "size")).reset_index()
    wide = g.pivot(index="name", columns="epoch")
    if ("flux", "quiet2022") not in wide or ("flux", "bright2023") not in wide:
        print("missing epochs")
        return
    res = pd.DataFrame(dict(
        name=wide.index,
        quiet=wide[("flux", "quiet2022")].to_numpy(),
        bright=wide[("flux", "bright2023")].to_numpy(),
        quiet_scatter=wide[("scatter", "quiet2022")].to_numpy(),
        bright_scatter=wide[("scatter", "bright2023")].to_numpy(),
        quiet_err=wide[("err", "quiet2022")].to_numpy(),
        bright_err=wide[("err", "bright2023")].to_numpy(),
        quiet_bkg=wide[("bkg", "quiet2022")].to_numpy(),
        bright_bkg=wide[("bkg", "bright2023")].to_numpy(),
        quiet_dq=wide[("dq", "quiet2022")].to_numpy(),
        bright_dq=wide[("dq", "bright2023")].to_numpy(),
        quiet_peak=wide[("peak", "quiet2022")].to_numpy(),
        bright_peak=wide[("peak", "bright2023")].to_numpy(),
    ))
    res["ratio"] = res.bright / res.quiet
    res["delta"] = res.bright - res.quiet
    res = res.sort_values("quiet", ascending=False)
    res.to_csv(f"{args.out}_{args.filter}_ratios.csv", index=False)
    print("\n" + res[["name", "quiet", "bright", "ratio", "delta",
                      "quiet_scatter", "bright_scatter", "quiet_dq", "bright_dq"]]
          .to_string(index=False))

    ctrl = res[res.name != "z0194"]
    tgt = res[res.name == "z0194"].iloc[0]
    stats = dict(
        filter=args.filter, n_controls=int(len(ctrl)),
        quiet_epoch=args.quiet, bright_epoch=args.bright,
        target_quiet=float(tgt.quiet), target_bright=float(tgt.bright),
        target_ratio=float(tgt.ratio), target_delta=float(tgt.delta),
        ctrl_ratio_median=float(np.nanmedian(ctrl.ratio)),
        ctrl_ratio_std=float(np.nanstd(ctrl.ratio)),
        ctrl_ratio_min=float(np.nanmin(ctrl.ratio)),
        ctrl_ratio_max=float(np.nanmax(ctrl.ratio)),
        ctrl_delta_median=float(np.nanmedian(ctrl.delta)),
        ctrl_delta_std=float(np.nanstd(ctrl.delta)),
        ctrl_quiet_scatter_median=float(np.nanmedian(ctrl.quiet_scatter)),
        ctrl_bright_scatter_median=float(np.nanmedian(ctrl.bright_scatter)),
        target_quiet_scatter=float(tgt.quiet_scatter),
        target_bright_scatter=float(tgt.bright_scatter),
        target_dq_quiet=float(tgt.quiet_dq), target_dq_bright=float(tgt.bright_dq),
        ctrl_dq_quiet_median=float(np.nanmedian(ctrl.quiet_dq)),
        ctrl_dq_bright_median=float(np.nanmedian(ctrl.bright_dq)),
    )
    # z-score of the target against the control distribution of ratios and deltas
    stats["z_ratio"] = float((stats["target_ratio"] - stats["ctrl_ratio_median"]) /
                             max(stats["ctrl_ratio_std"], 1e-6))
    stats["z_delta"] = float((stats["target_delta"] - stats["ctrl_delta_median"]) /
                             max(stats["ctrl_delta_std"], 1e-6))
    # empirical p-value (how many controls are as extreme?)
    stats["n_ctrl_ratio_ge_target"] = int(np.sum(ctrl.ratio >= tgt.ratio))
    stats["n_ctrl_delta_ge_target"] = int(np.sum(ctrl.delta >= tgt.delta))
    with open(f"{args.out}_{args.filter}_stats.json", "w") as fh:
        json.dump(stats, fh, indent=2)
    print("\n=== CONTROL-TEST VERDICT ===")
    for k, v in stats.items():
        print(f"  {k}: {v}")
    # clean up the large files
    for lab, fl in files.items():
        for f in fl:
            try:
                os.remove(f["path"])
            except OSError:
                pass


if __name__ == "__main__":
    main()
