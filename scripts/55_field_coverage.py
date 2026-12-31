"""Honest searched-area accounting for a field/filter from the cached mosaics.

The tiled blind search can only difference a position that at least two epochs
cover *and* whose epochs span more than one season.  Different DJA associations
are drizzled to different sub-regions of a field, so the usable area is much
smaller than the field's nominal size.  This script measures it directly on a
sky grid from the cached weight maps and writes the area used by the volumetric
limit.

Example
  python3 scripts/55_field_coverage.py --name CEERS-F444W --ra 214.83 --dec 52.82 \
      --filter F444W --step 5
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import blind  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--min-exptime", type=float, default=800.0)
    ap.add_argument("--box-arcmin", type=float, default=3.0)
    ap.add_argument("--step", type=float, default=5.0, help="grid step in arcsec")
    ap.add_argument("--radius", type=float, default=4.0,
                    help="tile-centre coverage radius in arcsec")
    ap.add_argument("--out", default="validation/field_coverage.csv")
    args = ap.parse_args()

    from scipy.spatial import cKDTree

    epochs, _ = blind._cache_mosaics(args.ra, args.dec, args.filter, max_epochs=0,
                                     min_exptime=args.min_exptime, epoch_bin_days=0,
                                     box_arcmin=args.box_arcmin)
    if len(epochs) < 2:
        print("not enough epochs")
        return

    covs = []
    for e in epochs:
        wht = np.load(e["wht_npy"], mmap_mode="r")
        sub = np.asarray(wht[::8, ::8])
        ys, xs = np.where(sub > 0)
        if len(ys) < 20:
            continue
        sky = e["wcs"].pixel_to_world(xs * 8.0, ys * 8.0)
        ra = np.atleast_1d(sky.ra.deg)
        dec = np.atleast_1d(sky.dec.deg)
        covs.append(dict(ra=ra, dec=dec, t=e["expstart"], assoc=e["assoc"],
                         tree=cKDTree(np.column_stack([ra, dec]))))
    if len(covs) < 2:
        print("not enough footprints")
        return

    all_ra = np.concatenate([c["ra"] for c in covs])
    all_dec = np.concatenate([c["dec"] for c in covs])
    lo0, lo1 = float(all_ra.min()), float(all_ra.max())
    la0, la1 = float(all_dec.min()), float(all_dec.max())
    step = args.step / 3600.0
    rad = args.radius / 3600.0
    ras = np.arange(lo0, lo1, step)
    decs = np.arange(la0, la1, step)

    rows = []
    for dec in decs:
        pts = np.column_stack([ras, np.full_like(ras, dec)])
        n_cov = np.zeros(len(pts), int)
        tmin = np.full(len(pts), np.inf)
        tmax = np.full(len(pts), -np.inf)
        seasons = [set() for _ in pts]
        for c in covs:
            res = c["tree"].query_ball_point(pts, r=rad)
            hit = np.array([len(r) > 0 for r in res])
            n_cov += hit
            tmin[hit] = np.minimum(tmin[hit], c["t"])
            tmax[hit] = np.maximum(tmax[hit], c["t"])
            for i in np.where(hit)[0]:
                seasons[i].add(int(c["t"] // 365))
        sel = n_cov >= 2
        for i in np.where(sel)[0]:
            rows.append((float(pts[i, 0]), float(dec), int(n_cov[i]),
                         len(seasons[i]), float(tmax[i] - tmin[i])))
    if not rows:
        print("no usable area")
        return
    df = pd.DataFrame(rows, columns=["ra", "dec", "n_epoch", "n_season", "baseline_d"])
    point_area = (step * 3600.0) ** 2 / 3600.0            # arcsec^2 -> arcmin^2
    sel = (df.n_epoch >= 2) & (df.n_season >= 2)
    area = float(sel.sum()) * point_area
    area_any = float(len(df)) * point_area
    print(f"[{args.name}] {len(epochs)} epochs; {len(df)} grid points covered by >=2 epochs")
    print(f"[{args.name}] usable (>=2 epochs and >=2 seasons): {int(sel.sum())} points "
          f"= {area:.2f} arcmin^2 (any 2 epochs: {area_any:.2f})")
    df["field"] = args.name
    df["filter"] = args.filter
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    header = not os.path.exists(args.out)
    df.to_csv(args.out, mode="a", header=header, index=False)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
