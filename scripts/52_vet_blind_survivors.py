"""Decisive raw-photometry test for blind-search survivors.

For each candidate position the *raw* (un-subtracted) flux is measured in every
cached epoch; a genuine transient must show a significant excess over the
faintest season.  This is the same statistic that blindly recovered the three
published JWST supernovae (validation/positive_controls_summary.csv), and it is
immune to image-subtraction systematics.

  python3 scripts/52_vet_blind_survivors.py --survivors logs/tiled_survivors_GOODS-S-F444W.csv \
      --nmax 25 --out logs/tiled_survivors_rawtest.csv
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, hosts, img  # noqa: E402


def load_epochs(cdir):
    from astropy.io import fits
    from astropy.wcs import WCS
    eps = []
    for hf in sorted(glob.glob(os.path.join(cdir, "*_hdr.fits"))):
        tag = os.path.basename(hf).replace("_hdr.fits", "")
        sci = os.path.join(cdir, tag + "_sci.npy")
        wht = os.path.join(cdir, tag + "_wht.npy")
        if not (os.path.exists(sci) and os.path.exists(wht)):
            continue
        eps.append(dict(assoc=tag, sci=sci, wht=wht,
                        wcs=WCS(fits.getheader(hf), naxis=2)))
    return eps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--survivors", default="logs/tiled_survivors_GOODS-S-F444W.csv")
    ap.add_argument("--cdir", default=os.path.join(config.CACHE, "mosaic_npy"))
    ap.add_argument("--nmax", type=int, default=25)
    ap.add_argument("--size", type=float, default=8.0)
    ap.add_argument("--out", default="logs/tiled_survivors_rawtest.csv")
    args = ap.parse_args()

    surv = pd.read_csv(args.survivors).sort_values("max_local_snr", ascending=False).head(args.nmax)
    eps = load_epochs(args.cdir)
    print(f"{len(surv)} survivors to test against {len(eps)} cached epochs")
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    rows = []
    for r in surv.itertuples():
        pos = SkyCoord(r.ra * u.deg, r.dec * u.deg)
        fluxes, errs, times, seasons = [], [], [], []
        for e in eps:
            wht = np.load(e["wht"], mmap_mode="r")
            sci = np.load(e["sci"], mmap_mode="r")
            try:
                px, py = e["wcs"].world_to_pixel(pos)
            except Exception:
                continue
            if not (0 <= px < wht.shape[1] and 0 <= py < wht.shape[0]):
                continue
            if float(np.nanmax(np.asarray(wht[max(0, int(py) - 2):int(py) + 3,
                                            max(0, int(px) - 2):int(px) + 3]))) <= 0:
                continue
            try:
                cs = Cutout2D(np.asarray(sci), pos, args.size * u.arcsec, wcs=e["wcs"],
                              mode="partial", fill_value=np.nan)
                cw = Cutout2D(np.asarray(wht), pos, args.size * u.arcsec, wcs=e["wcs"],
                              mode="partial", fill_value=0.0)
            except Exception:
                continue
            if np.nanmean(cw.data > 0) < 0.9:
                continue
            d = cs.data.astype(float)
            var = 1.0 / np.where(cw.data > 0, cw.data, np.inf)
            ny, nx = d.shape
            f, fe = img.aperture_flux(d, var, (nx - 1) / 2, (ny - 1) / 2,
                                      r_ap=3.0, r_ann=(8.0, 14.0))
            if not np.isfinite(f):
                continue
            fluxes.append(f * 10)
            errs.append(fe * 10)
            times.append(np.nan)  # MJD not stored in the npy cache; use file order
            seasons.append(0)
        if len(fluxes) < 3:
            rows.append(dict(ra=r.ra, dec=r.dec, n_epochs=len(fluxes), max_raw_excess_snr=np.nan))
            continue
        lc = pd.DataFrame(dict(raw_njy=fluxes, raw_err_njy=errs,
                               expstart=np.arange(len(fluxes), dtype=float), season=0))
        lc = hosts.raw_excess_snr(lc)
        rows.append(dict(ra=r.ra, dec=r.dec, n_epochs=len(fluxes),
                         max_raw_excess_snr=float(np.nanmax(lc.raw_excess_snr)),
                         quiet_njy=float(lc.quiet_flux_njy.iloc[0]),
                         peak_njy=float(np.nanmax(lc.raw_njy)),
                         max_local_snr=float(r.max_local_snr),
                         max_mono_snr=float(r.max_mono_snr)))
    out = pd.DataFrame(rows).sort_values("max_raw_excess_snr", ascending=False)
    out.to_csv(args.out, index=False)
    print(out.to_string(index=False))
    print(f"\n{int((out.max_raw_excess_snr >= 5).sum())} of {len(out)} show a >=5 sigma "
          f"raw flux excess")


if __name__ == "__main__":
    main()
