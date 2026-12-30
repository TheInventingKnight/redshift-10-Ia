"""MIRI F560W/F770W/F1000W multi-epoch difference search.

DJA does not process MIRI, so level-3 `_i2d` products are pulled from MAST,
cut out on the native 0.11"/pix grid and differenced with the NIRCam engine.
At z ~ 10 F560W/F770W probe rest-frame V/R, where the SN Ia secondary NIR bump
lives.

Example
  python3 scripts/60_miri_search.py --target MIRI-XDF-new --ra 53.155 --dec -27.7836 --filter F1000W
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, hosts, img, miri  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--filter", default="F770W")
    ap.add_argument("--size", type=float, default=25.0)
    ap.add_argument("--max-epochs", type=int, default=6)
    ap.add_argument("--thresh", type=float, default=5.0)
    ap.add_argument("--blind", action="store_true")
    args = ap.parse_args()

    os.makedirs("logs", exist_ok=True)
    lc = miri.miri_lightcurve(args.target, args.ra, args.dec, filt=args.filter,
                              size_arcsec=args.size, max_epochs=args.max_epochs)
    if lc.empty:
        print("no MIRI light curve")
        return
    tag = f"{args.target}_{args.filter}".replace(" ", "_")
    lc.to_csv(f"logs/miri_lc_{tag}.csv", index=False)
    print(lc.to_string(index=False))
    print(f"\nmedian 5-sigma point-source limit: {lc.lim5_mag.median():.2f} AB "
          f"({lc.lim5_njy.median():.1f} nJy)")
    if args.blind:
        det = miri.miri_blind(args.target, args.ra, args.dec, filt=args.filter,
                              size_arcsec=args.size, max_epochs=args.max_epochs,
                              thresh=args.thresh)
        if len(det):
            det.to_csv(f"logs/miri_detections_{tag}.csv", index=False)
            sel = det[(det.mono_snr >= 5) & (det.dipole_ratio <= 2)]
            print(f"\n{len(det)} epoch detections, {len(sel)} monopole candidates")
            print(det.sort_values("mono_snr", ascending=False).head(12).to_string(index=False))
        else:
            print("no blind detections")


if __name__ == "__main__":
    main()
