"""Tiled wide-baseline blind search driver (full common-mosaic footprint).

Example
  python3 scripts/50_tiled_blind.py --name GOODS-S-f444w --ra 53.16 --dec -27.80 \
      --filter F444W --tile 30 --max-epochs 8 --min-exptime 1000 --epoch-bin 365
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
    ap.add_argument("--tile", type=float, default=30.0)
    ap.add_argument("--max-epochs", type=int, default=8)
    ap.add_argument("--min-exptime", type=float, default=1000.0)
    ap.add_argument("--epoch-bin", type=int, default=365)
    ap.add_argument("--season-bin", type=int, default=365)
    ap.add_argument("--thresh", type=float, default=5.0)
    ap.add_argument("--max-tiles", type=int, default=0)
    args = ap.parse_args()

    os.makedirs("logs", exist_ok=True)
    cand, det = blind.tiled_blind(args.name, args.ra, args.dec, args.filter,
                                  tile_arcsec=args.tile, max_epochs=args.max_epochs,
                                  min_exptime=args.min_exptime,
                                  epoch_bin_days=args.epoch_bin,
                                  season_bin_days=args.season_bin,
                                  thresh=args.thresh,
                                  max_tiles=args.max_tiles or None)
    if len(det):
        det.to_csv(f"logs/tiled_detections_{args.name}.csv", index=False)
    if not len(cand):
        print("no candidates")
        return
    cand.to_csv(f"logs/tiled_candidates_{args.name}.csv", index=False)
    # monopole selection: a real transient is a monopole on (or near) a source
    sel = cand[(cand.max_mono_snr >= 5.0) & (cand.min_dipole_ratio <= 2.0)]
    print(f"\n{len(cand)} merged candidates, {len(sel)} pass the monopole filter")
    cols = [c for c in ["ra", "dec", "n_epochs", "max_snr", "max_mono_snr",
                        "min_dipole_ratio", "ref_peak_snr", "amp_max_njy", "snr_list"]
            if c in sel.columns]
    if len(sel):
        print(sel.sort_values("max_mono_snr", ascending=False)[cols].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
