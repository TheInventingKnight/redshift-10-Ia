"""DAWN JWST Archive (DJA) API client and per-epoch mosaic cutout cache.

The DJA ``assoc_mosaic`` endpoint returns, for a sky position, every public
association (program/filter/epoch) with sub-mosaics drizzled to a *common*
tangent point on a common 40 mas grid.  That makes epochs directly
comparable pixel-to-pixel -- exactly what a z~10 (7-month observed timescale)
transient search needs.
"""
import gzip
import os
import shutil
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from astropy.nddata import Cutout2D
from astropy.coordinates import SkyCoord
import astropy.units as u

from . import config

SESSION = requests.Session()
SESSION.headers.update({"User-Agent": "z10-snia-search/1.0"})


def _get(url, params=None, timeout=180, retries=3):
    last = None
    for attempt in range(retries):
        try:
            r = SESSION.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            last = f"HTTP {r.status_code}: {r.text[:200]}"
        except Exception as exc:  # transient network errors
            last = repr(exc)
        time.sleep(2 + 3 * attempt)
    raise RuntimeError(f"GET {url} failed: {last}")


def _frame_from_csv(text):
    text = text.strip()
    if not text or text.startswith("No associations"):
        return pd.DataFrame()
    from io import StringIO
    return pd.read_csv(StringIO(text))


def assoc_mosaic(ra, dec, box_arcmin=0.5, filters=None, round_epoch=30, timeout=240):
    """Per-epoch sub-mosaic table covering (ra, dec).

    Returns columns: file, assoc_name, filter, tile, pixscale_mas, exptime,
    expstart, dateobs, version, status, nexp, visit, instrument, ...
    """
    params = {
        "coords": f"{ra},{dec},{box_arcmin}",
        "round_epoch": int(round_epoch),
        "output": "csv",
    }
    if filters:
        params["filters"] = ",".join(f if f.endswith("-CLEAR") else f + "-CLEAR" for f in filters)
    r = _get(config.DJA_API + "/assoc_mosaic", params=params, timeout=timeout)
    return _frame_from_csv(r.text)


def assoc(ra, dec, arcmin=0.5, timeout=180):
    r = _get(config.DJA_API + "/assoc",
             params={"ra": ra, "dec": dec, "arcmin": arcmin, "output": "csv"}, timeout=timeout)
    return _frame_from_csv(r.text)


def exposures(ra, dec, arcmin=0.1, timeout=180):
    """Individual exposure metadata (exptime, expstart, filter, footprint)."""
    r = _get(config.DJA_API + "/exposures",
             params={"ra": ra, "dec": dec, "arcmin": arcmin, "output": "csv"}, timeout=timeout)
    return _frame_from_csv(r.text)


def nirspec_slits(ra, dec, size=0.5, timeout=180):
    r = _get(config.DJA_API + "/nirspec_slits",
             params={"coords": f"{ra},{dec}", "size": size, "output": "csv"}, timeout=timeout)
    return _frame_from_csv(r.text)


# --------------------------------------------------------------------------- #
# mosaic download + cutout extraction
# --------------------------------------------------------------------------- #

def _wht_url(sci_url):
    return sci_url.replace("_sci.fits.gz", "_wht.fits.gz")


def download(url, dest, timeout=600):
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + ".part"
    with SESSION.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def _read_fits_any(path):
    """Read a (possibly gzipped) FITS file into (data, header)."""
    if path.endswith(".gz"):
        with gzip.open(path, "rb") as fh:
            with fits.open(fh, memmap=False) as hdul:
                return np.asarray(hdul[0].data, dtype=np.float32), hdul[0].header.copy()
    with fits.open(path, memmap=False) as hdul:
        return np.asarray(hdul[0].data, dtype=np.float32), hdul[0].header.copy()


def cutout_key(row, ra, dec, size_arcsec):
    tag = row["assoc_name"].replace("/", "_")
    return os.path.join(config.CUTOUT, f"{tag}_{ra:.4f}{dec:+.4f}_{size_arcsec:.1f}.npz")


def extract_cutout(sci_url, ra, dec, size_arcsec=12.0, keep_source=False):
    """Download one association mosaic and return a cutout dict (cached .npz).

    Returns dict with 'sci', 'wht', 'wcs' (WCS header dict), 'header', 'exptime',
    'expstart', 'mask' (bool: unusable pixels).
    """
    os.makedirs(config.MOSAIC, exist_ok=True)
    base = os.path.basename(sci_url)
    sci_path = os.path.join(config.MOSAIC, base)
    wht_path = os.path.join(config.MOSAIC, os.path.basename(_wht_url(sci_url)))
    download(sci_url, sci_path)
    try:
        download(_wht_url(sci_url), wht_path)
        have_wht = True
    except Exception:
        have_wht = False

    sci, hdr = _read_fits_any(sci_path)
    if have_wht:
        wht, _ = _read_fits_any(wht_path)
    else:
        wht = np.where(np.isfinite(sci), 1.0, 0.0).astype(np.float32)

    wcs = WCS(hdr, naxis=2)
    pos = SkyCoord(ra * u.deg, dec * u.deg)
    try:
        cs = Cutout2D(sci, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial", fill_value=np.nan)
        cw = Cutout2D(wht, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial", fill_value=0.0)
        out = {
            "sci": np.asarray(cs.data, dtype=np.float32),
            "wht": np.asarray(cw.data, dtype=np.float32),
            "wcs_header": cs.wcs.to_header_string(),
            "header": dict(hdr),
            "exptime": float(hdr.get("EXPTIME", np.nan)),
            "expstart": float(hdr.get("EXPSTART", np.nan)),
            "pixscale": float(np.abs(hdr.get("CD1_1", 0.0)) * 3600),
        }
    finally:
        del sci, wht

    if not keep_source:
        for p in (sci_path, wht_path):
            try:
                os.remove(p)
            except OSError:
                pass
    return out


#: tokens that identify a *dispersive* DJA product (grism / prism / MRS)
DISPERSIVE_TOKENS = ("GRISM", "GRISMR", "GRISMC", "GR150", "G102", "G141", "PRISM", "MRS")


def annotate_mode(df):
    """Add ``is_direct`` / ``is_grism_program`` / ``shallow_grism_ref`` columns.

    The **product filter** decides whether an association mosaic is direct
    imaging, not the association name: the direct reference images of a grism
    program are drizzled with a normal imaging filter (``F444W-CLEAR``) and are
    perfectly usable epochs (PID 4549 supplies an otherwise missing 2025 F356W
    epoch of GOODS-S).  Only products whose filter carries a dispersive token
    are rejected.  ``shallow_grism_ref`` flags the short direct images taken
    inside grism programs so that callers can weight or veto them explicitly.
    """
    if df.empty:
        return df
    df = df.copy()
    flt = df["filter"].astype(str).str.upper()
    name = df["assoc_name"].astype(str).str.upper()
    dispersive = flt.str.contains("|".join(DISPERSIVE_TOKENS))
    df["is_direct"] = (~dispersive) & (
        flt.str.endswith("-CLEAR") | flt.str.match(r"^F\d{3}[WMN](-CLEAR)?$")
        | flt.str.match(r"^F\d{2,3}W$"))
    df["is_grism_program"] = name.str.contains("GRISM|GR150|G102|G141|PRISM")
    df["shallow_grism_ref"] = df["is_grism_program"] & (df["exptime"] < 1500.0)
    return df


def get_epochs(ra, dec, filters=("F444W",), box_arcmin=0.3, round_epoch=30,
               min_exptime=200.0, status_min=2, verbose=True, exclude_grism=True,
               drop_shallow_grism_ref=False, grism_ref_min_exptime=0.0):
    """Epoch table of usable public mosaics covering (ra, dec) for given filters.

    ``exclude_grism`` now rejects only genuinely *dispersive* products (grism,
    prism, MRS) using the product filter/mode, never the program name, so the
    direct imaging frames of grism programs stay in the epoch list.
    """
    df = assoc_mosaic(ra, dec, box_arcmin=box_arcmin, filters=filters, round_epoch=round_epoch)
    if df.empty:
        return df
    df = annotate_mode(df)
    df["filter_short"] = df["filter"].str.replace("-CLEAR", "", regex=False).str.replace("-GRISM", "", regex=False)
    df = df[df["status"] >= status_min]
    df = df[df["exptime"] >= min_exptime]
    df = df[df["file"].str.contains("_sci.fits.gz", na=False)]
    if exclude_grism:
        df = df[df["is_direct"]]
    if drop_shallow_grism_ref:
        df = df[~df["shallow_grism_ref"]]
    if grism_ref_min_exptime:
        df = df[~df["shallow_grism_ref"] | (df["exptime"] >= grism_ref_min_exptime)]
    df = df.sort_values("expstart").reset_index(drop=True)
    if verbose:
        print(f"[dja] {len(df)} usable epochs for ({ra:.4f},{dec:+.4f}) filters={filters}")
    return df


def free_cache_gb():
    return shutil.disk_usage(config.CACHE).free / 1e9


def cache_used_gb(path=None):
    """Bytes actually held by the cache directory (not the whole filesystem).

    ``shutil.disk_usage`` reports the filesystem, which on a shared overlay is
    tens of gigabytes even when the cache itself is small — using it as the cap
    made ``prune_cache`` delete mosaics out from under running jobs.
    """
    root_dir = path or config.CACHE
    total = 0
    for root, _, files in os.walk(root_dir):
        for f in files:
            try:
                total += os.path.getsize(os.path.join(root, f))
            except OSError:
                pass
    return total / 1e9


def prune_cache(cap_gb=None):
    """Delete raw mosaics if the cache exceeds the hard cap."""
    cap = cap_gb or config.CACHE_CAP_GB
    used = cache_used_gb()
    if used <= cap:
        return 0
    removed = 0
    for root, _, files in os.walk(config.MOSAIC):
        for f in files:
            try:
                os.remove(os.path.join(root, f))
                removed += 1
                if cache_used_gb() <= cap * 0.8:
                    return removed
            except OSError:
                pass
    return removed
