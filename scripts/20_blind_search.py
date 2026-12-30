"""Blind difference-imaging search driver (Tracks 2, 3 and 4).

Example
-------
python3 scripts/20_blind_search.py --name GOODS-S-f444w --ra 53.16 --dec -27.80 \
        --filter F444W --roi 75 --max-epochs 12 --min-exptime 1000
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import blind, config, img, plots  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--roi", type=float, default=75.0, help="ROI size in arcsec")
    ap.add_argument("--max-epochs", type=int, default=12)
    ap.add_argument("--min-exptime", type=float, default=1000.0)
    ap.add_argument("--box-arcmin", type=float, default=3.0)
    ap.add_argument("--thresh", type=float, default=5.0)
    ap.add_argument("--round-epoch", type=int, default=30)
    args = ap.parse_args()

    os.makedirs("logs", exist_ok=True)
    os.makedirs("validation", exist_ok=True)
    stamps, ep = blind.fetch_roi(args.ra, args.dec, args.filter, roi_arcsec=args.roi,
                                 min_exptime=args.min_exptime, max_epochs=args.max_epochs,
                                 box_arcmin=args.box_arcmin, tag=f" {args.name}",
                                 round_epoch=args.round_epoch)
    if len(stamps) < 2:
        print("not enough epochs")
        return
    results, ref, ref_wht = blind.subtract_all(stamps)
    cand, per_epoch = blind.detect_all(results, thresh=args.thresh)
    print(f"[{args.name}] {len(per_epoch)} epoch detections -> {len(cand)} merged candidates")
    if cand.empty:
        print("no candidates above threshold")
        return
    vet = blind.vet_candidates(cand, results, ref, ref_wht)
    wcs = stamps[0]["wcs"]
    sky = wcs.pixel_to_world(vet["x"].to_numpy(), vet["y"].to_numpy())
    vet["ra"] = np.atleast_1d(sky.ra.deg)
    vet["dec"] = np.atleast_1d(sky.dec.deg)
    vet["field"] = args.name
    vet["filter"] = args.filter
    vet["n_epochs_total"] = len(stamps)
    out = f"logs/blind_candidates_{args.name}.csv"
    vet.to_csv(out, index=False)
    print(f"wrote {out}")
    cols = [c for c in ["ra", "dec", "n_epochs", "max_snr", "sharpness", "neg_lobe_ratio",
                        "ref_peak_snr", "snr_list"] if c in vet.columns]
    print(vet.sort_values("max_snr", ascending=False)[cols].head(15).to_string(index=False))

    # montage for the top few candidates
    for i, c in vet.sort_values("max_snr", ascending=False).head(3).iterrows():
        x0, y0 = int(c.x), int(c.y)
        h = 25
        sub = [dict(expstart=r["expstart"], exptime=r["exptime"],
                    sci=r["diff"][max(0, y0 - h):y0 + h, max(0, x0 - h):x0 + h],
                    diff=r["diff"][max(0, y0 - h):y0 + h, max(0, x0 - h):x0 + h])
               for r in results]
        # science cutouts
        for s, d, st in zip(sub, results, stamps):
            y0i, x0i = max(0, y0 - h), max(0, x0 - h)
            s["sci"] = st["sci"][y0i:y0 + h, x0i:x0 + h]
        tag = f"cand{i}"
        plots.epoch_montage(sub, candidate=dict(x=min(h, x0), y=min(h, y0)),
                            out=f"validation/{args.name}_{tag}_montage.png", nshow=6)
    print("wrote validation montages")


if __name__ == "__main__":
    main()
