"""Phase 4 vetting at an arbitrary sky position: multi-band SED, Lyman-break
dropout test, flat-prior photo-z, and archival epoch history.

Example (positive control of the dropout machinery on a real z = 14.1 galaxy):
  python3 scripts/31_vet_position.py --ra 53.0743 --dec -27.8859 \
      --name JADES-GS-z14-0 --zspec 14.08
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import plots, vet  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--name", default="position")
    ap.add_argument("--zspec", type=float, default=np.nan)
    ap.add_argument("--size", type=float, default=4.0)
    ap.add_argument("--outdir", default="validation")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    cut = vet.multiband_cutouts(args.ra, args.dec, size_arcsec=args.size)
    sed = vet.measure_sed(cut)
    sed["name"] = args.name
    sed.to_csv(os.path.join(args.outdir, f"sed_{args.name}.csv"), index=False)
    print(sed.to_string(index=False))

    drop = vet.dropout_test(sed, z=args.zspec if np.isfinite(args.zspec) else None)
    print("\ndropout test:", {k: (round(v, 3) if isinstance(v, float) else v)
                              for k, v in drop.items()})
    pz = vet.photoz_grid(sed)
    if not pz.empty:
        pz.to_csv(os.path.join(args.outdir, f"photoz_{args.name}.csv"), index=False)
        p810 = float(pz.loc[(pz.z >= 8) & (pz.z <= 12), "pz"].sum())
        pgt3 = float(pz.loc[pz.z > 3, "pz"].sum())
        plt4 = float(pz.loc[pz.z < 4, "pz"].sum())
        print(f"photo-z: P(8-12)={p810:.3f}  P(>3)={pgt3:.3f}  P(<4)={plt4:.3f}"
              + (f"   (NIRSpec z_spec = {args.zspec})" if np.isfinite(args.zspec) else ""))
        plots.pz_plot(pz, out=os.path.join(args.outdir, f"pz_{args.name}.png"),
                      title=f"{args.name}: flat-prior photo-z")
    plots.sed_plot(sed.flux_njy.to_numpy(), sed.err_njy.to_numpy(),
                   [b.replace("-CLEAR", "") for b in sed.band],
                   out=os.path.join(args.outdir, f"sed_{args.name}.png"),
                   title=f"{args.name}: dropout / SED")

    ex = vet.archival_epochs(args.ra, args.dec)
    if len(ex):
        ex.to_csv(os.path.join(args.outdir, f"epochs_{args.name}.csv"), index=False)
        print(f"\narchival exposures touching the position: {len(ex)} "
              f"({ex.expstart.min():.0f} -> {ex.expstart.max():.0f})")


if __name__ == "__main__":
    main()
