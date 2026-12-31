"""SESSION 6, test 1 — reconcile the F277W "-9 %" vs "+56 %" discrepancy.

Session 3/4 measured F277W with a 3-px aperture, DQ masking and an (8,14) px
annulus and found 11.60 -> 11.44 -> 10.59 nJy (-9 %).  Session 5 measured the
same data with a 6-px aperture, no DQ masking and a (10,15) px annulus and found
+56 %.  This script measures every epoch with a *matched* set of apertures and one
fixed, large background annulus, so the origin of the difference is explicit.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import hosts, img  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--filters", default="F277W,F356W,F444W")
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--out", default="validation/z0194_aperture_reconcile.csv")
    args = ap.parse_args()
    host = pd.DataFrame([dict(host_id="z0194", ra=args.ra, dec=args.dec)])
    rows = []
    radii = [3.0, 4.0, 5.0, 6.0, 8.0, 10.0]
    for filt in [f.strip().upper() for f in args.filters.split(",")]:
        ep = hosts.run_field_cutouts("z0194", args.ra, args.dec, host, filt,
                                     size_arcsec=args.size, min_exptime=300)
        if ep is None or len(ep) == 0:
            continue
        lcs = hosts.load_cutouts("z0194", host, filt, ep, size_arcsec=args.size)
        if "z0194" not in lcs:
            continue
        for l in lcs["z0194"]:
            sci = l["sci"].astype(float)
            wht = l["wht"].astype(float)
            var = 1.0 / np.where(wht > 0, wht, np.inf)
            ny, nx = sci.shape
            cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
            row = dict(filter=filt, expstart=l["expstart"], exptime=l["exptime"])
            for r in radii:
                f, fe = img.aperture_flux(sci, var, cx, cy, r_ap=r,
                                          r_ann=(16.0, 26.0))   # fixed far annulus
                row[f"f{r:.0f}_njy"] = f * 10.0
                row[f"e{r:.0f}_njy"] = fe * 10.0
            # also the Session-3/4 recipe (r=3, annulus 8-14) and the Session-5
            # recipe (r=6, annulus 10-15)
            f34, e34 = img.aperture_flux(sci, var, cx, cy, r_ap=3.0, r_ann=(8.0, 14.0))
            f5, e5 = img.aperture_flux(sci, var, cx, cy, r_ap=6.0, r_ann=(10.0, 15.0))
            row["s34_r3_ann8_14_njy"] = f34 * 10.0
            row["s5_r6_ann10_15_units"] = f5
            rows.append(row)
    df = pd.DataFrame(rows).sort_values(["filter", "expstart"])
    df.to_csv(args.out, index=False)
    pd.set_option("display.width", 250)
    for filt, g in df.groupby("filter"):
        print(f"\n=== {filt} ===")
        print(g[["expstart", "exptime"] + [f"f{r:.0f}_njy" for r in radii]].to_string(index=False))
        # relative change from the first epoch for each aperture
        base = g.iloc[0]
        last = g.iloc[-1]
        print("   change first -> last epoch (%) by aperture, fixed 16-26 px annulus:")
        print("   " + "  ".join(f"{r:.0f}px:{100*(last[f'f{r:.0f}_njy']/base[f'f{r:.0f}_njy']-1):+6.1f}%"
                                for r in radii))
        print(f"   Session-3/4 recipe (r=3, ann 8-14): "
              f"{base['s34_r3_ann8_14_njy']:.2f} -> {last['s34_r3_ann8_14_njy']:.2f} nJy "
              f"({100*(last['s34_r3_ann8_14_njy']/base['s34_r3_ann8_14_njy']-1):+.1f}%)")
        print(f"   Session-5 recipe   (r=6, ann 10-15): "
              f"{base['s5_r6_ann10_15_units']:.2f} -> {last['s5_r6_ann10_15_units']:.2f} units "
              f"({100*(last['s5_r6_ann10_15_units']/base['s5_r6_ann10_15_units']-1):+.1f}%)")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
