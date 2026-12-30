"""Phase 2 reconnaissance: multi-epoch inventory of every high-value field.

For each field we ask the DJA per-epoch mosaic service how many independent,
already-drizzled epochs cover the position, in which filters, with what depth
and over what time baseline.  The output drives the search priority.
"""
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja  # noqa: E402

FIELDS = [
    # name, ra, dec, box_arcmin, role
    ("GOODS-S", 53.15, -27.80, 1.0, "deepest"),
    ("UDS", 34.40, -5.15, 1.0, "deepest"),
    ("COSMOS-Web", 214.85, 52.85, 1.0, "wide"),
    ("GOODS-N", 189.15, 62.24, 1.0, "deep"),
    ("MoM-COSMOS", 150.12, 2.30, 1.0, "spec-z hosts"),
    ("EGS", 214.90, 52.95, 1.0, "cross-program"),
    ("Abell2744", 3.5866, -30.3997, 1.5, "lensed"),
    ("MACS0416", 64.0381, -24.0675, 1.5, "lensed"),
    ("MACS0417", 64.3945, -11.8953, 1.5, "lensed"),
    ("ElGordo", -53.6355, -49.2425, 1.5, "lensed"),
    ("MACS0308", 47.1060, -26.5820, 1.5, "lensed"),
    ("SMACS0723", 110.8322, -73.4552, 1.5, "lensed"),
    ("AbellS1063", 342.1833, -44.5307, 1.5, "lensed"),
    ("MACS0647", 101.9590, 70.1843, 1.5, "lensed"),
    ("RXJ2129", 322.4160, 0.0897, 1.5, "lensed"),
    ("Abell370", 39.9700, -1.5767, 1.5, "lensed"),
    ("MACS1149", 177.3980, 22.3986, 1.5, "lensed"),
    ("PLCKG165", 165.7192, 42.4661, 1.5, "lensed"),
    ("JADES-CDFS-Deep", 53.16, -27.78, 0.5, "deepest-core"),
    ("CEERS", 214.83, 52.82, 1.0, "blank"),
    ("PRIMER-UDS", 34.30, -5.20, 1.0, "blank"),
    ("NEXUS", 150.10, 2.20, 1.0, "blank"),
    ("NGDEEP", 3.55, -30.40, 1.0, "blank"),
]

FILTERS = ["F090W", "F115W", "F150W", "F200W", "F277W", "F356W", "F410M", "F444W"]


def main():
    rows = []
    for name, ra, dec, box, role in FIELDS:
        for filt in FILTERS:
            try:
                df = dja.assoc_mosaic(ra, dec, box_arcmin=box, filters=[filt], round_epoch=30)
            except Exception as exc:
                print(f"  !! {name} {filt}: {exc}")
                continue
            if df.empty:
                rows.append(dict(field=name, ra=ra, dec=dec, role=role, filter=filt,
                                 n_epochs=0))
                continue
            df = df[df["status"] >= 2]
            t = np.array(df["expstart"], dtype=float)
            t = t[np.isfinite(t)]
            rows.append(dict(
                field=name, ra=ra, dec=dec, role=role, filter=filt,
                n_epochs=len(df),
                n_programs=df["assoc_name"].str.split("_").str[0].nunique(),
                exptime_sum=float(np.nansum(df["exptime"])),
                exptime_med=float(np.nanmedian(df["exptime"])),
                exptime_max=float(np.nanmax(df["exptime"])) if len(df) else np.nan,
                baseline_days=float(t.max() - t.min()) if len(t) > 1 else 0.0,
                t_first=float(t.min()) if len(t) else np.nan,
                t_last=float(t.max()) if len(t) else np.nan,
                pixscale_mas=float(df["pixscale_mas"].iloc[0]) if len(df) else np.nan,
            ))
            print(f"{name:18s} {filt:6s} n={len(df):3d} med_exp={np.nanmedian(df['exptime']):8.0f}s "
                  f"baseline={rows[-1]['baseline_days']:6.0f}d")
        time.sleep(0.3)

    out = pd.DataFrame(rows)
    out.to_csv("logs/fields_epochs.csv", index=False)
    print("\nwrote logs/fields_epochs.csv")

    # ranking: deep F444W/F356W multi-epoch coverage (rest-frame B/UV at z=10)
    key = out[out["filter"].isin(["F444W", "F356W", "F277W"])].copy()
    key["signal_depth"] = key["exptime_sum"].fillna(0) ** 0.5
    agg = (key.groupby(["field", "role"])
             .agg(n_epochs=("n_epochs", "sum"),
                  best_epochs=("n_epochs", "max"),
                  depth_proxy=("signal_depth", "sum"),
                  baseline=("baseline_days", "max"))
             .reset_index()
             .sort_values("depth_proxy", ascending=False))
    agg.to_csv("logs/field_ranking.csv", index=False)
    print(agg.to_string(index=False))


if __name__ == "__main__":
    main()
