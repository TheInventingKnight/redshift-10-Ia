"""Print the full per-epoch raw light curve of selected bulk-test survivors."""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import blind  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module  # noqa: E402
bulk = import_module("53_bulk_survivor_rawtest") if False else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--field", default="GOODS-S")
    ap.add_argument("--ra", type=float, default=53.16)
    ap.add_argument("--dec", type=float, default=-27.80)
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--cand", required=True, help="csv with ra,dec")
    ap.add_argument("--nmax", type=int, default=12)
    ap.add_argument("--out", default="logs/bulk_candidate_lightcurves.csv")
    args = ap.parse_args()

    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "bulk", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "53_bulk_survivor_rawtest.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)

    cand = pd.read_csv(args.cand).sort_values("max_excess", ascending=False).head(args.nmax)
    epochs = mod.epoch_table(args.ra, args.dec, args.filter)
    print(f"{len(epochs)} epochs, {len(cand)} candidates")
    flux, eflux = mod.vectorised_photometry(epochs, cand.ra.to_numpy(), cand.dec.to_numpy())
    exp = np.array([e["expstart"] for e in epochs])
    rows = []
    for j, r in enumerate(cand.itertuples()):
        lc = pd.DataFrame(dict(ra=r.ra, dec=r.dec, expstart=exp,
                               flux=flux[:, j], err=eflux[:, j]))
        lc["assoc"] = [e["assoc"] for e in epochs]
        lc["exptime"] = [e["exptime"] for e in epochs]
        lc["season"] = (lc.expstart // 365).astype(int)
        rows.append(lc)
        print(f"\n=== {r.ra:.5f} {r.dec:+.5f}  max_excess={r.max_excess:.2f} "
              f"quiet={r.quiet:.2f} peak={r.peak:.2f}")
        print(lc[["expstart", "exptime", "flux", "err", "season"]].to_string(index=False))
    pd.concat(rows).to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
