"""SESSION 7 — referee-level tests 1-3 on z0194 in raw `_cal.fits` dithers.

TEST 1  same-detector controls (20-30 field sources) in four epochs and three bands
TEST 2  azimuthal bright-star-wing test: 12 empty-sky apertures on the 2.75" circle
        around the bright star plus the two mirror points, in the same frames
TEST 3  Lyman-break dropout: F090W / F115W / F150W / F200W across the epochs

Every measurement uses the same aperture set (r = 3 and 6 px) and the same
16-26 px far annulus, on the *unrotated* level-2 exposures.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402

CACHE = os.path.join(config.CACHE, "referee")

EPOCHS = {
    "2022-10": dict(F090W=224874558, F115W=224200473, F150W=224908639,
                    F200W=224908641, F277W=224874567, F356W=224908640,
                    F444W=224874552),
    "2023-10": dict(F090W=192112560, F115W=192111962, F150W=192112447,
                    F200W=192112181, F277W=192112340, F356W=192112125,
                    F444W=192112284),
    "2023-11": dict(F090W=200072107, F115W=200072077, F150W=200072059,
                    F200W=200061663, F277W=200061686, F356W=200061690,
                    F444W=200072033),
    "2025-10": dict(F150W=353046272, F356W=353046270),
}


def get_cals(obsid, nmax=2):
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    pl = Observations.get_product_list(o)
    c = [r for r in pl if str(r["productFilename"]).endswith("_cal.fits")]
    out = []
    for r in c[:nmax]:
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


def measure_frame(path, tgt, star_sky, ring_pts, mirror_pts, r_aps=(3.0, 6.0), ann=(16.0, 26.0)):
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    import astropy.units as u
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h["SCI"].data, float)
        hdr = h["SCI"].header.copy()
        err = np.asarray(h["ERR"].data, float) if "ERR" in h else None
        dq = np.asarray(h["DQ"].data) if "DQ" in h else None
    wcs = WCS(hdr, naxis=2)
    ny, nx = sci.shape
    px, py = wcs.world_to_pixel(SkyCoord(tgt[0] * u.deg, tgt[1] * u.deg))
    px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
    if not (40 < px < nx - 40 and 40 < py < ny - 40):
        return None
    xi, yi = int(round(px)), int(round(py))
    half = 120
    y0, y1 = max(0, yi - half), min(ny, yi + half + 1)
    x0, x1 = max(0, xi - half), min(nx, xi + half + 1)
    d = sci[y0:y1, x0:x1]
    e = err[y0:y1, x0:x1] if err is not None else np.ones_like(d)
    q = dq[y0:y1, x0:x1] if dq is not None else np.zeros(d.shape, np.int16)
    good = np.isfinite(d)
    cx, cy = px - x0, py - y0
    spx, spy = wcs.world_to_pixel(SkyCoord(star_sky[0] * u.deg, star_sky[1] * u.deg))
    star = (float(np.atleast_1d(spx)[0]), float(np.atleast_1d(spy)[0]))
    yy, xx = np.mgrid[0:d.shape[0], 0:d.shape[1]]
    out = dict(ok=True, px=px, py=py, naxis=(ny, nx),
               photmjsr=float(hdr.get("PHOTMJSR", np.nan)),
               pixar_sr=float(hdr.get("PIXAR_SR", np.nan)),
               pa_v3=float(hdr.get("PA_V3", np.nan)),
               detector=str(hdr.get("DETECTOR", "")),
               exptime=float(hdr.get("EXPTIME", np.nan)),
               expstart=float(hdr.get("EXPSTART", np.nan)),
               dq_frac_ap=float(np.mean(q[(np.hypot(xx - cx, yy - cy) <= 6)] != 0)),
               dq_bits=sorted(set(int(v) for v in np.unique(q[(np.hypot(xx - cx, yy - cy) <= 6)]))))
    for r_ap in r_aps:
        f, fe = img.aperture_flux(np.where(good & (q == 0), d, np.nan), e ** 2,
                                  cx, cy, r_ap=r_ap, r_ann=ann)
        out[f"tgt_f{r_ap:.0f}"] = f
        out[f"tgt_e{r_ap:.0f}"] = fe
    # --- control sources ---
    _, med, std = sigma_clipped_stats(np.where(good, d, np.nan), sigma=3.0)
    dao = DAOStarFinder(fwhm=2.4, threshold=5 * std, sharpness_range=(0.3, 1.0),
                        roundness_range=(-0.6, 0.6))
    tbl = dao(np.where(good, d - med, 0.0))
    ctrl = []
    if tbl is not None:
        for r in tbl:
            x, y = float(r["x_centroid"]), float(r["y_centroid"])
            if np.hypot(x - cx, y - cy) < 6 or not (10 < x < d.shape[1] - 10
                                                    and 10 < y < d.shape[0] - 10):
                continue
            if np.hypot(x - (star[0] - x0), y - (star[1] - y0)) < 12:
                continue          # skip the bright star itself
            ctrl.append((x, y))
    out["n_ctrl"] = len(ctrl)
    for r_ap in r_aps:
        vals = [img.aperture_flux(np.where(good & (q == 0), d, np.nan), e ** 2, x, y,
                                  r_ap=r_ap, r_ann=ann)[0] for x, y in ctrl]
        vals = np.array([v for v in vals if np.isfinite(v)])
        out[f"ctrl_med{r_ap:.0f}"] = float(np.median(vals)) if len(vals) else np.nan
        out[f"ctrl_std{r_ap:.0f}"] = float(np.std(vals)) if len(vals) else np.nan
        if len(vals) and out[f"tgt_f{r_ap:.0f}"] is not None and len(vals) > 2:
            out[f"ctrl_z{r_ap:.0f}"] = float((out[f"tgt_f{r_ap:.0f}"] - np.median(vals))
                                             / max(np.std(vals), 1e-30))
    # --- azimuthal ring + mirror points ---
    for tag, pts in [("ring", ring_pts), ("mirror", mirror_pts)]:
        vals = []
        for ra_, dec_ in pts:
            p2 = wcs.world_to_pixel(SkyCoord(ra_ * u.deg, dec_ * u.deg))
            x2, y2 = float(np.atleast_1d(p2[0])[0]) - x0, float(np.atleast_1d(p2[1])[0]) - y0
            if not (8 < x2 < d.shape[1] - 8 and 8 < y2 < d.shape[0] - 8):
                continue
            f, fe = img.aperture_flux(np.where(good & (q == 0), d, np.nan), e ** 2,
                                      x2, y2, r_ap=6.0, r_ann=ann)
            if np.isfinite(f):
                vals.append(f)
        out[f"{tag}_n"] = len(vals)
        out[f"{tag}_med"] = float(np.median(vals)) if vals else np.nan
        out[f"{tag}_std"] = float(np.std(vals)) if vals else np.nan
        out[f"{tag}_max"] = float(np.max(vals)) if vals else np.nan
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--star-ra", type=float, default=53.135630)
    ap.add_argument("--star-dec", type=float, default=-27.839600)
    ap.add_argument("--ring-radius", type=float, default=2.75)
    ap.add_argument("--nmax", type=int, default=2)
    ap.add_argument("--out", default="logs/z0194_referee_tests.csv")
    args = ap.parse_args()

    # ring of 12 positions on the 2.75" circle around the bright star,
    # plus the two mirror points of z0194 through the star
    ring, mirror = [], []
    for k in range(12):
        pa = np.radians(k * 30.0)
        dra = args.ring_radius * np.sin(pa) / 3600.0 / np.cos(np.radians(args.dec))
        ddec = args.ring_radius * np.cos(pa) / 3600.0
        ring.append((args.star_ra + dra, args.star_dec + ddec))
    # reflection of z0194 through the star (opposite side, same radius) and the
    # same radius rotated by 90 deg -- both must be empty if the excess is real
    dra = (args.ra - args.star_ra)
    ddec = (args.dec - args.star_dec)
    mirror.append((args.star_ra - dra, args.star_dec - ddec))
    mirror.append((args.star_ra - ddec, args.star_dec + dra))

    rows = []
    for ep, bands in EPOCHS.items():
        for band, obsid in bands.items():
            paths = get_cals(obsid, nmax=args.nmax)
            for p in paths:
                m = measure_frame(p, (args.ra, args.dec),
                                  (args.star_ra, args.star_dec), ring, mirror)
                if m is None:
                    continue
                m.update(epoch=ep, band=band, obsid=obsid, file=os.path.basename(p))
                rows.append(m)
                print(f"  {ep} {band} {os.path.basename(p)[:34]} "
                      f"tgt6={m.get('tgt_f6', np.nan):+.3f} n_ctrl={m['n_ctrl']} "
                      f"ring_med={m['ring_med']:+.3f} mirror_med={m['mirror_med']:+.3f}")
            for p in paths:
                try:
                    os.remove(p)
                except OSError:
                    pass
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    print(f"\nwrote {args.out} ({len(df)} measurements)")


if __name__ == "__main__":
    main()
