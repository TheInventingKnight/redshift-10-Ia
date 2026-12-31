"""Step 2: host-first forced difference photometry for ALL spec-z hosts.

Runs the Track-1 pipeline (season-level leave-one-out references, monopole/dipole
decomposition, independent raw-photometry excess statistic) for every
spectroscopically confirmed host in `logs/hosts_zspec.csv`, grouping hosts by the
public field that covers them.

Wide-baseline by construction: the reference stack for an epoch is built only
from *other seasons*, so a z ~ 10 SN Ia that stays visible for ~7-24 months
observed is never subtracted against itself.

Usage
  python3 scripts/04_host_scan_all.py --zmin 8 --filters F444W,F356W
  python3 scripts/04_host_scan_all.py --zmin 3 --zmax 8 --fields GOODS-S,GOODS-N
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, hosts  # noqa: E402

FIELDS = [
    ("GOODS-S", 53.12, -27.80, 0.30),
    ("GOODS-N", 189.15, 62.24, 0.30),
    ("COSMOS-Web", 214.90, 52.90, 0.40),
    ("UDS", 34.35, -5.15, 0.35),
    ("MoM-COSMOS", 150.12, 2.30, 0.30),
    ("Abell2744", 3.5866, -30.3997, 0.12),
    ("MACS0416", 64.0381, -24.0675, 0.12),
    ("AbellS1063", 342.1833, -44.5307, 0.12),
    ("Abell370", 39.9700, -1.5767, 0.12),
    ("MACS1149", 177.3980, 22.3986, 0.12),
    ("SMACS0723", 110.8322, -73.4552, 0.12),
    ("MACS0417", 64.3945, -11.8953, 0.12),
    ("MACS0647", 101.9590, 70.1843, 0.12),
    ("ElGordo", -53.6355, -49.2425, 0.12),
    ("RXJ2129", 322.4160, 0.0897, 0.12),
    ("NEXUS", 150.10, 2.20, 0.20),
    ("CEERS", 214.83, 52.82, 0.20),
    # PID 2079 (NGDEEP) actually points at the HUDF; the old (3.55, -30.40)
    # entry was the Abell 2744 parallel field
    ("NGDEEP-UDF", 53.16, -27.78, 0.20),
    ("A2744-parallel", 3.55, -30.40, 0.20),
]


def assign_field(ra, dec):
    best, bestd = None, 1e9
    for name, fra, fdec, rad in FIELDS:
        d = np.hypot((ra - fra) * np.cos(np.radians(fdec)), dec - fdec)
        if d < bestd:
            best, bestd = name, d
    for name, fra, fdec, rad in FIELDS:
        if best == name:
            return name if bestd <= rad else None
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zmin", type=float, default=8.0)
    ap.add_argument("--zmax", type=float, default=99.0)
    ap.add_argument("--filters", default="F444W,F356W")
    ap.add_argument("--fields", default="")
    ap.add_argument("--host-limit", type=int, default=500)
    ap.add_argument("--min-exptime", type=float, default=300.0)
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--bin-days", type=int, default=365)
    ap.add_argument("--out", default="logs/hostscan.csv")
    ap.add_argument("--summary", default="logs/hostscan_summary.csv")
    args = ap.parse_args()

    cat = hosts.build_host_catalog()
    sel = cat[(cat.z_best >= args.zmin) & (cat.z_best < args.zmax)].copy()
    sel["field"] = [assign_field(r.ra, r.dec) for r in sel.itertuples()]
    sel = sel[sel.field.notna()]
    if args.fields:
        want = set(f.strip() for f in args.fields.split(","))
        sel = sel[sel.field.isin(want)]
    sel = sel.sort_values("z_best", ascending=False).head(args.host_limit)
    print(f"[scan] {len(sel)} hosts with {args.zmin} <= z < {args.zmax} in "
          f"{sel.field.nunique()} fields")
    print(sel.groupby("field").size().sort_values(ascending=False).to_string())

    done = set()
    if os.path.exists(args.out):
        prev = pd.read_csv(args.out)
        done = set(zip(prev.host_id, prev["filter"]))
        print(f"[scan] resuming: {len(done)} (host, filter) pairs already done")

    for field, grp in sel.groupby("field"):
        name, fra, fdec, rad = next(f for f in FIELDS if f[0] == field)
        for filt in [f.strip().upper() for f in args.filters.split(",")]:
            todo = grp[[h not in done for h in grp.host_id]]
            if todo.empty:
                continue
            t0 = time.time()
            print(f"\n[{field}/{filt}] {len(todo)} hosts")
            ep = hosts.run_field_cutouts(field, fra, fdec, todo, filt,
                                         size_arcsec=args.size,
                                         min_exptime=args.min_exptime)
            if ep is None or len(ep) == 0:
                print("  no epochs")
                continue
            lcs = hosts.load_cutouts(field, todo, filt, ep, size_arcsec=args.size)
            print(f"  cutout sets for {len(lcs)} hosts")
            rows, stats = [], []
            for hid, lc in lcs.items():
                if len(lc) < 2:
                    continue
                try:
                    tab, ref, refw = hosts.host_lightcurve(
                        lc, loo_mode="season", bin_days=args.bin_days)
                except Exception as exc:
                    print(f"  !! {hid}: {exc}")
                    continue
                tab["host_id"] = hid
                tab["filter"] = filt
                tab["field"] = field
                rows.append(tab)
                st = hosts.transient_statistics(tab)
                st.update(host_id=hid, field=field, filter=filt)
                stats.append(st)
            if not rows:
                continue
            out = pd.concat(rows, ignore_index=True)
            out.to_csv(args.out, mode="a", header=not os.path.exists(args.out), index=False)
            sdf = pd.DataFrame(stats)
            sdf.to_csv(args.summary, mode="a", header=not os.path.exists(args.summary),
                       index=False)
            det = sdf[sdf.detected] if "detected" in sdf else sdf.iloc[:0]
            print(f"  {len(sdf)} light curves, {len(det)} with a >=5 sigma raw excess "
                  f"({time.time()-t0:.0f}s)")
            if len(det):
                cols = [c for c in ["host_id", "n_epochs", "max_raw_excess_snr",
                                    "max_abs_snr", "mono_snr_at_peak", "dipole_ratio_at_peak"]
                        if c in det.columns]
                print(det.sort_values("max_raw_excess_snr", ascending=False)[cols]
                      .head(10).to_string(index=False))


if __name__ == "__main__":
    main()
