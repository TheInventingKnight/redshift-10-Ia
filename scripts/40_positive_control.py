"""Real-sky positive control: blind recovery of published JWST transients.

Takes a published transient position (e.g. the JADES z = 2.90 SN Ia
AT2023adsy at 53.13485 -27.82088) and runs the *identical* difference-imaging
pipeline used for the high-z search, with season-level leave-one-out
references.  A correct pipeline must return a large positive monopole
(mono_snr >> 5, dipole_ratio << 1) at the published position in the epochs
where the SN is visible, and no signal in the epochs before it exploded.

Usage
  python3 scripts/40_positive_control.py --name AT2023adsy \
      --ra 53.13485 --dec -27.82088 --zspec 2.903 --filters F444W,F356W,F277W
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import dja, hosts, img, plots  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--zspec", type=float, default=np.nan)
    ap.add_argument("--filters", default="F444W")
    ap.add_argument("--min-exptime", type=float, default=300.0)
    ap.add_argument("--max-epochs", type=int, default=0)
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--loo-mode", default="season")
    ap.add_argument("--bin-days", type=int, default=365)
    args = ap.parse_args()

    os.makedirs("validation", exist_ok=True)
    host = pd.DataFrame([dict(host_id=args.name, ra=args.ra, dec=args.dec)])
    allrows = []
    for filt in args.filters.split(","):
        filt = filt.strip().upper()
        ep = hosts.run_field_cutouts(args.name, args.ra, args.dec, host, filt,
                                     size_arcsec=args.size, max_epochs=args.max_epochs,
                                     min_exptime=args.min_exptime)
        if ep is None or len(ep) == 0:
            print(f"[{args.name}/{filt}] no epochs")
            continue
        lcs = hosts.load_cutouts(args.name, host, filt, ep, size_arcsec=args.size)
        if args.name not in lcs:
            print(f"[{args.name}/{filt}] no cutouts")
            continue
        tab, ref, refw = hosts.host_lightcurve(lcs[args.name], loo_mode=args.loo_mode,
                                               bin_days=args.bin_days)
        tab["filter"] = filt
        tab["name"] = args.name
        allrows.append(tab)
        print(f"\n=== {args.name} {filt}: {len(tab)} epochs "
              f"(baseline {tab.expstart.max()-tab.expstart.min():.0f} d)")
        cols = [c for c in ["expstart", "exptime", "snr", "mono_snr", "dipole_ratio",
                            "amp_njy", "raw_njy", "raw_err_njy", "ref_min_dt_days", "assoc"]
                if c in tab.columns]
        print(tab[cols].to_string(index=False))
        plots.lightcurve_plot(tab, out=f"validation/pc_{args.name}_{filt}_lc.png",
                              title=f"{args.name} ({filt}, z={args.zspec})")

    if allrows:
        out = pd.concat(allrows, ignore_index=True)
        out["zspec"] = args.zspec
        tag = f"validation/positive_control_{args.name}.csv"
        out.to_csv(tag, index=False)
        print(f"\nwrote {tag}")
        ok = out[np.isfinite(out["mono_snr"])]
        if len(ok):
            print(f"max monopole S/N = {ok.mono_snr.max():.2f} "
                  f"at MJD {ok.loc[ok.mono_snr.idxmax(), 'expstart']:.0f} "
                  f"({ok.loc[ok.mono_snr.idxmax(), 'filter']}); "
                  f"dipole ratio there = {ok.loc[ok.mono_snr.idxmax(), 'dipole_ratio']:.2f}")


if __name__ == "__main__":
    main()
