"""SESSION 6, test 2 — TRUE roll angles from raw `_cal.fits` headers.

The DJA mosaics are drizzled north-up (CD matrix fixed at PA = 270 deg), so any
orientation derived from them is meaningless.  This script reads only the first
200 kB of each level-2 exposure over an HTTP range request (the FITS headers live
at the start of the file) and prints the real PA_V3, PA_APER, detector, program,
exposure time and the *unrotated* detector CD matrix for every epoch.
"""
import argparse
import io
import os
import sys

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def range_header(url, nbytes=400_000):
    """Fetch the first nbytes of a remote FITS file and parse all headers."""
    r = requests.get(url, headers={"Range": f"bytes=0-{nbytes}"}, timeout=120)
    r.raise_for_status()
    buf = io.BytesIO(r.content)
    out = {}
    try:
        with fits.open(buf, ignore_missing_end=True) as h:
            for i, hdu in enumerate(h):
                if hdu.header and len(hdu.header) > 5:
                    out[i] = hdu.header.copy()
    except Exception:
        pass
    return out


def pick(hdrs, key):
    for h in hdrs.values():
        if h.get(key) is not None:
            return h.get(key)
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--radius", type=float, default=0.004)
    ap.add_argument("--filters", default="F277W,F356W,F444W")
    ap.add_argument("--out", default="logs/z0194_raw_pav3.csv")
    args = ap.parse_args()

    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST",
                                    coordinates=f"{args.ra} {args.dec}",
                                    radius=f"{args.radius} deg")
    d = o.to_pandas()
    d = d[d["filters"].astype(str).apply(
        lambda s: any(f in s for f in args.filters.split(",")))]
    d = d[d["instrument_name"].astype(str).str.contains("NIRCAM")]
    d = d.sort_values("t_min").reset_index(drop=True)
    print(f"{len(d)} NIRCam observations within {args.radius*3600:.0f}\" of z0194 "
          f"in {args.filters}")

    rows = []
    for r in d.itertuples():
        oo = Observations.query_criteria(obs_collection="JWST", obsid=int(r.obsid))
        pl = Observations.get_product_list(oo)
        c = [x for x in pl if str(x["productFilename"]).endswith("_cal.fits")]
        if not c:
            continue
        uri = str(c[0]["dataURI"])
        url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri
        try:
            hdrs = range_header(url)
        except Exception as exc:
            print(f"   !! {int(r.obsid)}: {exc}")
            continue
        h = {}
        for key in ["PA_V3", "PA_APER", "DETECTOR", "FILTER", "PUPIL", "EXPTIME",
                    "EXPSTART", "PROGRAM", "OBS_ID", "TARGPROP", "SUBARRAY"]:
            h[key] = pick(hdrs, key)
        cd = {}
        for key in ["CD1_1", "CD1_2", "CD2_1", "CD2_2"]:
            cd[key] = pick(hdrs, key)
        if cd["CD1_1"] is not None:
            # position angle of the detector +x axis on the sky (east of north)
            det_pa = float(np.degrees(np.arctan2(cd["CD1_1"], cd["CD2_1"])) % 360)
        else:
            det_pa = np.nan
        rows.append(dict(obsid=int(r.obsid), obs_id=str(r.obs_id),
                         t_min=float(r.t_min), filters=str(r.filters),
                         det=str(h["DETECTOR"]), exptime=h["EXPTIME"],
                         program=str(h["PROGRAM"]), pa_v3=h["PA_V3"],
                         pa_aper=h["PA_APER"], det_pa_from_cd=det_pa,
                         cd11=cd["CD1_1"], cd21=cd["CD2_1"]))
        print(f"  MJD {r.t_min:8.2f} {str(r.filters):8s} {str(h['DETECTOR']):10s} "
              f"PA_V3={h['PA_V3']}  det_pa(CD)={det_pa:.1f}  prog={h['PROGRAM']}  "
              f"exptime={h['EXPTIME']}")
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print(f"\nwrote {args.out}")
    if len(df):
        print("\nPA_V3 spread over the epochs: %.1f - %.1f deg"
              % (df.pa_v3.min(), df.pa_v3.max()))
        print("detector PA (from raw CD): %.1f - %.1f deg"
              % (df.det_pa_from_cd.min(), df.det_pa_from_cd.max()))


if __name__ == "__main__":
    main()
