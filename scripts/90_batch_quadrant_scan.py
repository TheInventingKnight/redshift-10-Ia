"""Cheap batch triage of every blind survivor: quadrant split + dropout.

The per-dither ``_cal.fits`` audit downloads tens of megabytes per epoch, so it
is run only on candidates that survive the two cheap mandatory tests:

1. **N/E/S/W quadrant split** of the season-split difference image, together
   with the direction of the nearest bright star (redistribution veto).
2. **Lyman-break dropout**: a z ~ 10 source must be absent in F090W/F115W; a
   blue continuum means a low-redshift object.

Input: the registry written by ``scripts/89_collect_candidates.py``.
Output: the same rows with ``quad_*``, ``star_pa``, ``quad_verdict``,
``max_blue_snr``, ``triage``.

Example
  python3 scripts/90_batch_quadrant_scan.py --in validation/round2_candidates.csv \
      --out validation/round2_triage.csv
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import qa, vet  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util  # noqa: E402
_spec = importlib.util.spec_from_file_location(
    "ant", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "88_antiart_vet.py"))
ant = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ant)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default="validation/round2_candidates.csv")
    ap.add_argument("--out", default="validation/round2_triage.csv")
    ap.add_argument("--min-exptime", type=float, default=800.0)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-dropout", action="store_true",
                    help="skip the multiband dropout test (it downloads "
                         "one mosaic per band; run it only on finalists)")
    args = ap.parse_args()

    cat = pd.read_csv(args.inp)
    if args.limit:
        cat = cat.head(args.limit)
    rows = []
    for i, r in enumerate(cat.itertuples(), 1):
        filt = str(getattr(r, "filter", "F444W") or "F444W")
        rec = dict(field=r.field, ra=r.ra, dec=r.dec, max_excess=r.max_excess,
                   ref_peak_snr=getattr(r, "ref_peak_snr", np.nan), filter=filt)
        best, verdict, _ = ant.mosaic_quadrants(r.ra, r.dec, filt,
                                                min_exptime=args.min_exptime,
                                                log=lambda *a: None)
        if best is not None:
            rec.update(quad_N=best["quad"]["N"], quad_E=best["quad"]["E"],
                       quad_S=best["quad"]["S"], quad_W=best["quad"]["W"],
                       star_pa=best["star_pa"],
                       star_sep_px=(best["star"]["sep_px"] if best["star"] else np.nan),
                       diff_peak_snr=best["peak_snr"],
                       quad_verdict=verdict["verdict"])
        drop = ({} if args.no_dropout else
                ant.dropout_check(r.ra, r.dec, log=lambda *a: None))
        rec["max_blue_snr"] = drop.get("max_blue_snr", np.nan)
        rec["dropout"] = drop.get("dropout", None)
        qv = rec.get("quad_verdict", "INCOMPLETE")
        if qv == "REDISTRIBUTION_TOWARD_STAR":
            tri = "KILLED_REDISTRIBUTION"
        elif np.isfinite(rec.get("max_blue_snr", np.nan)) and rec["max_blue_snr"] > 5:
            tri = "LOWZ_BLUE_CONTINUUM"
        else:
            tri = "NEEDS_DITHER_AUDIT"
        rec["triage"] = tri
        rows.append(rec)
        print(f"[{i}/{len(cat)}] {r.field:18s} {r.ra:.5f} {r.dec:+.5f} "
              f"{r.max_excess:6.2f} sig  {tri:22s} quad={qv:28s} "
              f"blueSNR={rec['max_blue_snr']:.1f}", flush=True)
    out = pd.DataFrame(rows)
    out.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    print(out.triage.value_counts().to_string())


if __name__ == "__main__":
    main()
