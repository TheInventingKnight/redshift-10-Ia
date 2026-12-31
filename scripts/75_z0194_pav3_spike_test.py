"""SESSION 5, test 1 — every JWST observation of z0194 with its roll angle PA_V3.

Fetches only the FITS headers (range reads, ~2 s each) of one exposure per
observation, so the full 2022-2026 record of roll angles, filters, detectors and
exposure times is assembled without downloading the data.
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config  # noqa: E402

HDRKEYS = ["PA_V3", "PA_APER", "ROLL_REF", "INSTRUME", "DETECTOR", "FILTER", "PUPIL",
           "EXPSTART", "EXPTIME", "TARGPROP", "PROGRAM", "OBS_ID"]


def obs_list(ra, dec, radius_deg=0.004):
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST",
                                    coordinates=f"{ra} {dec}", radius=f"{radius_deg} deg")
    if len(o) == 0:
        return pd.DataFrame()
    d = o.to_pandas()
    return d.sort_values("t_min").reset_index(drop=True)


def header_for(obsid):
    from astroquery.mast import Observations
    from astropy.io import fits
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    if len(o) == 0:
        return None
    pl = Observations.get_product_list(o)
    cands = [r for r in pl if str(r["productFilename"]).endswith("_cal.fits")]
    if not cands:
        cands = [r for r in pl if str(r["productFilename"]).endswith("_i2d.fits")]
    if not cands:
        return None
    r = cands[0]
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + str(r["dataURI"])
    try:
        h = fits.getheader(url, ext=1)
    except Exception:
        try:
            h = fits.getheader(url)
        except Exception as exc:
            print(f"   !! header {obsid}: {exc}")
            return None
    return {k: h.get(k) for k in HDRKEYS}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--radius", type=float, default=0.004)
    ap.add_argument("--out", default="logs/z0194_epochs_pav3.csv")
    args = ap.parse_args()

    obs = obs_list(args.ra, args.dec, args.radius)
    print(f"{len(obs)} JWST observations within {args.radius*3600:.0f}\" of z0194")
    rows = []
    for r in obs.itertuples():
        h = header_for(r.obsid)
        rec = dict(obsid=int(r.obsid), obs_id=str(r.obs_id), t_min=float(r.t_min),
                   filters=str(r.filters), instrument=str(r.instrument_name),
                   exptime_obs=float(r.t_exptime), proposal=str(r.proposal_id))
        if h:
            rec.update({f"h_{k}": v for k, v in h.items()})
        rows.append(rec)
        print(f"  {r.t_min:9.2f} {str(r.filters):22s} {str(r.instrument_name):14s} "
              f"PA_V3={h.get('PA_V3') if h else None}")
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    if "h_PA_V3" in df:
        print("\nPA_V3 summary by filter:")
        print(df.groupby("filters")["h_PA_V3"].agg(["count", "min", "max"]).to_string())


if __name__ == "__main__":
    main()
