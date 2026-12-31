"""Collect every blind-search survivor and its anti-artifact verdict.

Reads all ``logs/bulk_rawtest_*.csv`` (the season-split raw-photometry excess of
*every* filtered blind peak), keeps the peaks at or above 4.5 sigma, merges the
per-candidate JSON written by ``scripts/88_antiart_vet.py`` and writes one
registry used by RESULTS.md.

Example
  python3 scripts/89_collect_candidates.py --out validation/round2_candidates.csv
"""
import argparse
import glob
import json
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

COLS = ["field", "ra", "dec", "max_excess", "quiet", "peak", "n_epochs",
        "max_local_snr", "max_mono_snr", "min_dipole_ratio", "ref_peak_snr",
        "peak_epoch", "verdict", "final_verdict", "quad_N", "quad_E", "quad_S",
        "quad_W", "star_pa", "max_dq_frac"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threshold", type=float, default=4.5)
    ap.add_argument("--out", default="validation/round2_candidates.csv")
    ap.add_argument("--verdict-dir", default="validation/antiart")
    args = ap.parse_args()

    rows = []
    for f in sorted(glob.glob("logs/bulk_rawtest_*.csv")):
        d = pd.read_csv(f)
        if "max_excess" not in d:
            continue
        field = os.path.basename(f)[len("bulk_rawtest_"):-len(".csv")]
        d = d[d.max_excess >= args.threshold].copy()
        d["field"] = field
        rows.append(d)
    if not rows:
        print("no survivors")
        return
    cat = pd.concat(rows, ignore_index=True)

    verdicts = {}
    for f in sorted(glob.glob(os.path.join(args.verdict_dir, "*.json"))):
        try:
            with open(f) as fh:
                j = json.load(fh)
        except Exception:
            continue
        verdicts[j["name"]] = j
    cat["verdict"] = ""
    cat["final_verdict"] = ""
    for name, j in verdicts.items():
        # match by position (the vetting script uses its own short names)
        m = ((cat.ra - j["ra"]).abs() < 3e-5) & ((cat.dec - j["dec"]).abs() < 3e-5)
        if m.any():
            cat.loc[m, "verdict"] = j["name"]
            cat.loc[m, "final_verdict"] = j.get("final_verdict", "")
            q = j.get("quadrant") or {}
            for k in ("N", "E", "S", "W"):
                if k in q:
                    cat.loc[m, f"quad_{k}"] = q[k]
            if q.get("star_pa") is not None:
                cat.loc[m, "star_pa"] = q["star_pa"]
            cat.loc[m, "max_dq_frac"] = j.get("max_dq_frac", float("nan"))
    cat = cat.sort_values(["field", "max_excess"], ascending=[True, False])
    for c in COLS:
        if c not in cat:
            cat[c] = ""
    cat[COLS].to_csv(args.out, index=False)
    print(f"{len(cat)} survivors >= {args.threshold} sigma from "
          f"{cat.field.nunique()} fields -> {args.out}")
    print(cat.groupby("field").size().to_string())
    if cat.final_verdict.astype(str).str.len().max():
        print("\nvetoed:")
        print(cat[cat.final_verdict.astype(str).str.len() > 0]
              [["field", "ra", "dec", "max_excess", "verdict", "final_verdict"]]
              .to_string(index=False))


if __name__ == "__main__":
    main()
