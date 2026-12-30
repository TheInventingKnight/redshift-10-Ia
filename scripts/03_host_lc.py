"""Track 1 driver: forced difference photometry of spec-z hosts in one field.

Usage:
  python3 scripts/03_host_lc.py --field GOODS-S --ra 53.15 --dec -27.80 \
      --filter F444W --zmin 8 --max-epochs 40 --radius 1.0
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja, hosts, img  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--field", default="GOODS-S")
    ap.add_argument("--ra", type=float, default=53.15)
    ap.add_argument("--dec", type=float, default=-27.80)
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--zmin", type=float, default=8.0)
    ap.add_argument("--zmax", type=float, default=20.0)
    ap.add_argument("--radius", type=float, default=1.0, help="arcmin")
    ap.add_argument("--size", type=float, default=8.0, help="cutout arcsec")
    ap.add_argument("--max-epochs", type=int, default=60)
    ap.add_argument("--min-exptime", type=float, default=150.0)
    ap.add_argument("--host-limit", type=int, default=200)
    ap.add_argument("--round-epoch", type=int, default=30)
    args = ap.parse_args()

    os.makedirs("logs", exist_ok=True)
    cat = hosts.build_host_catalog()
    sel = cat[(cat.z_best >= args.zmin) & (cat.z_best < args.zmax)]
    sel = hosts.group_hosts(sel, args.ra, args.dec, args.radius)
    sel = sel.sort_values("z_best", ascending=False).head(args.host_limit)
    print(f"[{args.field}] {len(sel)} hosts with {args.zmin}<=z<{args.zmax} within {args.radius}'")
    if sel.empty:
        return

    ep = hosts.run_field_cutouts(args.field, args.ra, args.dec, sel, args.filter,
                                 size_arcsec=args.size, max_epochs=args.max_epochs,
                                 min_exptime=args.min_exptime, round_epoch=args.round_epoch)
    if ep.empty:
        return

    lcs = hosts.load_cutouts(args.field, sel, args.filter, ep, size_arcsec=args.size)
    print(f"[{args.field}/{args.filter}] cutout sets for {len(lcs)} hosts")

    allrows = []
    stats = []
    for hid, lc in lcs.items():
        if len(lc) < 2:
            continue
        t0 = time.time()
        try:
            tab, ref, ref_wht = hosts.host_lightcurve(lc)
        except Exception as exc:
            print(f"  !! {hid}: {exc}")
            continue
        tab["host_id"] = hid
        tab["filter"] = args.filter
        tab["field"] = args.field
        allrows.append(tab)
        st = hosts.lc_stats(tab)
        st.update(host_id=hid, field=args.field, filter=args.filter)
        stats.append(st)
        print(f"  {hid}: n={st.get('n_epochs')} maxSNR={st.get('max_abs_snr', np.nan):.2f} "
              f"rawChi2={st.get('raw_chi2_red', np.nan):.2f} ({time.time()-t0:.0f}s)")

    if not allrows:
        print("no light curves produced")
        return
    out = pd.concat(allrows, ignore_index=True)
    tag = f"logs/hostlc_{args.field}_{args.filter}.csv"
    out.to_csv(tag, index=False)
    print(f"wrote {tag} ({len(out)} rows)")

    s = pd.DataFrame(stats).sort_values("max_abs_snr", ascending=False)
    s.to_csv(f"logs/hostlc_summary_{args.field}_{args.filter}.csv", index=False)
    cols = [c for c in ["host_id", "n_epochs", "max_abs_snr", "max_pos_snr", "n_epochs_snr5",
                        "chi2_red", "raw_chi2_red", "raw_med_njy", "raw_med_err_njy", "raw_mag"]
            if c in s.columns]
    print(s[cols].head(20).to_string(index=False))


if __name__ == "__main__":
    main()
