"""SESSION 6, test 3 — the decisive late-epoch measurement.

MAST (not DJA) shows public NIRCam F356W images of the z0194 field at
MJD 60948.65 / 60948.85 (2025-10-24, proposal 4549) and F150W at the same time.
If the 2023-11 excess has faded by 2025 the event was a transient; if it is still
high it is a persistent variable (AGN).

This script downloads those exposures, measures z0194 with several apertures and
measures 20+ constant field sources in the same image as controls.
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
from src import config, img  # noqa: E402

CACHE = os.path.join(config.CACHE, "late")


def get_cal(obsid, max_mb=200):
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    pl = Observations.get_product_list(o)
    c = [r for r in pl if str(r["productFilename"]).endswith("_cal.fits")]
    out = []
    for r in c:
        if float(r["size"]) / 1e6 > max_mb:
            continue
        dest = os.path.join(CACHE, str(r["productFilename"]))
        os.makedirs(CACHE, exist_ok=True)
        if not (os.path.exists(dest) and os.path.getsize(dest) > 1024):
            url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + str(r["dataURI"])
            with requests.get(url, stream=True, timeout=1800) as rr:
                rr.raise_for_status()
                with open(dest + ".part", "wb") as fh:
                    for ch in rr.iter_content(1 << 20):
                        fh.write(ch)
            os.replace(dest + ".part", dest)
        out.append(dest)
    return out


def measure_all(paths, ra, dec, nctrl=25):
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    import astropy.units as u
    res = []
    for p in paths:
        with fits.open(p, memmap=False) as h:
            sci = np.asarray(h["SCI"].data, float)
            hdr = h["SCI"].header.copy()
            err = np.asarray(h["ERR"].data, float) if "ERR" in h else None
            dq = np.asarray(h["DQ"].data) if "DQ" in h else None
        wcs = WCS(hdr, naxis=2)
        ny, nx = sci.shape
        cx, cy = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
        cx, cy = float(np.atleast_1d(cx)[0]), float(np.atleast_1d(cy)[0])
        if not (60 < cx < nx - 60 and 60 < cy < ny - 60):
            res.append(dict(file=os.path.basename(p), ok=False))
            continue
        xi, yi = int(round(cx)), int(round(cy))
        half = 60
        d = sci[yi - half:yi + half + 1, xi - half:xi + half + 1]
        e = err[yi - half:yi + half + 1, xi - half:xi + half + 1] if err is not None else np.ones_like(d)
        q = dq[yi - half:yi + half + 1, xi - half:xi + half + 1] if dq is not None else np.zeros(d.shape, np.int16)
        good = np.isfinite(d)
        # --- control sources in the same stamp ---
        _, med, std = sigma_clipped_stats(np.where(good, d, np.nan), sigma=3.0)
        dao = DAOStarFinder(fwhm=2.4, threshold=6 * std, sharpness_range=(0.3, 1.0),
                            roundness_range=(-0.6, 0.6))
        tbl = dao(np.where(good, d - med, 0.0))
        yy, xx = np.mgrid[0:d.shape[0], 0:d.shape[1]]
        rr_c = np.hypot(xx - half, yy - half)
        ctrl = []
        if tbl is not None:
            for r in tbl:
                x, y = float(r["x_centroid"]), float(r["y_centroid"])
                if np.hypot(x - half, y - half) < 6:
                    continue
                if not (8 < x < 2 * half - 8 and 8 < y < 2 * half - 8):
                    continue
                ctrl.append((x, y))
                if len(ctrl) >= nctrl:
                    break
        def ap(x, y, r_ap, ann):
            m = np.hypot(xx - x, yy - y)
            g = good & (q == 0)
            f, fe = img.aperture_flux(np.where(g, d, np.nan), e ** 2, x, y,
                                      r_ap=r_ap, r_ann=ann)
            return f, fe
        row = dict(file=os.path.basename(p), ok=True, n_ctrl=len(ctrl),
                   bkg=float(np.nanmedian(d)), exptime=float(hdr.get("EXPTIME", np.nan)),
                   pa_v3=float(hdr.get("PA_V3", np.nan)),
                   t=float(hdr.get("EXPSTART", np.nan)))
        for r_ap in (3.0, 6.0):
            f, fe = ap(half, half, r_ap, (r_ap + 4, r_ap + 9))
            row[f"flux{r_ap:.0f}"] = f
            row[f"err{r_ap:.0f}"] = fe
            cf = [ap(x, y, r_ap, (r_ap + 4, r_ap + 9))[0] for x, y in ctrl]
            row[f"ctrl_med{r_ap:.0f}"] = float(np.nanmedian(cf)) if cf else np.nan
        res.append(row)
        for pth in [p]:
            pass
    return pd.DataFrame(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--obsids", default="353046270,353046466")
    ap.add_argument("--label", default="F356W_2025")
    ap.add_argument("--out", default="validation/z0194_late_epoch")
    args = ap.parse_args()
    paths = []
    for o in [int(x) for x in args.obsids.split(",")]:
        paths += get_cal(o)
    print(f"{len(paths)} cal files")
    df = measure_all(paths, args.ra, args.dec)
    df["label"] = args.label
    print(df.to_string(index=False))
    df.to_csv(f"{args.out}_{args.label}.csv", index=False)
    print(f"\nwrote {args.out}_{args.label}.csv")
    for p in paths:
        try:
            os.remove(p)
        except OSError:
            pass


if __name__ == "__main__":
    main()
