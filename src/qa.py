"""Anti-artifact quality assurance for candidate transients.

Three failure modes produced every false positive in this project so far, and
each gets a dedicated, mandatory test here:

1. **DQ-corrupted dithers.**  One dither with 72 % of the aperture flagged moved
   the 2022 reference of `z0194` by a factor of five.  Every dither is therefore
   measured individually from the raw level-2 ``_cal.fits`` and a dither is
   dropped (never averaged) when ``DQ_frac > max_dq``.
2. **Flux redistribution from a nearby bright star.**  A PSF/wing change moves
   flux out of the quadrants facing away from the star and into the quadrant
   facing it, which mimics a source.  `z0194`'s "+19.2 nJy, 9.9 sigma" was
   entirely in the south quadrant (N/E/W negative).  Every measurement is
   therefore split N/E/S/W and compared with the direction of the nearest bright
   star.
3. **Wrong roll angle.**  ``PA_V3`` is read from the raw ``_cal.fits`` header,
   never from a north-up mosaic, because a 104 deg roll change re-samples every
   PSF wing in the field.

Nothing in this module needs a transient catalogue, a redshift or a rate prior.
"""
import os

import numpy as np
import pandas as pd

from . import config, img

CAL_CACHE = os.path.join(config.CACHE, "cal")
QUAD_NAMES = ("N", "E", "S", "W")
QUAD_PA = {"N": 0.0, "E": 90.0, "S": 180.0, "W": 270.0}


# --------------------------------------------------------------------------- #
# MAST level-2 exposures
# --------------------------------------------------------------------------- #

def cal_products(obsid):
    """All ``_cal.fits`` products of one MAST observation id."""
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    if len(o) == 0:
        return []
    pl = Observations.get_product_list(o)
    out = []
    for r in pl:
        fn = str(r["productFilename"])
        if fn.endswith("_cal.fits"):
            out.append(dict(filename=fn, dataURI=str(r["dataURI"]),
                            size_mb=float(r["size"]) / 1e6,
                            obsid=int(obsid), filt=str(o["filters"][0]),
                            expstart=float(o["t_min"][0])))
    return sorted(out, key=lambda r: r["filename"])


def download_mast(uri, dest, timeout=900):
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    import requests
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri
    with requests.get(url, stream=True, timeout=timeout) as r:
        r.raise_for_status()
        tmp = dest + ".part"
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def epoch_exposures(ra, dec, filt, expstart, window_days=6.0, exptime_min=100.0,
                    radius_arcmin=None):
    """MAST observations of one filter within +/- ``window_days`` of an epoch.

    Only observations whose aperture contains (ra, dec) are kept, so a mosaic
    epoch of one pointing does not pick up dithers of a neighbouring field.
    """
    from astroquery.mast import Observations
    lo = expstart - window_days
    hi = expstart + window_days
    obs = Observations.query_criteria(obs_collection="JWST", filters=[filt],
                                      t_min=[lo, hi], dataproduct_type="image")
    if len(obs) == 0:
        return pd.DataFrame()
    cols = set(obs.colnames)
    rows = []
    for r in obs:
        s_ra, s_dec = float(r["s_ra"]), float(r["s_dec"])
        fov = (float(r["s_fov"]) if "s_fov" in cols and r["s_fov"] is not None
               else 0.0) * 60.0                       # arcmin
        sep = _sep_arcmin(ra, dec, s_ra, s_dec)
        region = str(r["s_region"]) if "s_region" in cols else ""
        inside = point_in_region(region, ra, dec)
        if inside is None:
            rad = radius_arcmin if radius_arcmin is not None else max(fov / 2.0, 0.9)
            inside = sep <= rad
        elif not inside and sep > (radius_arcmin or 3.0):
            continue
        if not inside:
            continue
        if float(r["t_exptime"]) < exptime_min:
            continue
        rows.append(dict(obsid=int(r["obsid"]),
                         filt=str(r["filters"]) if "filters" in cols else "",
                         expstart=float(r["t_min"]), exptime=float(r["t_exptime"]),
                         instrument=str(r["instrument_name"]) if "instrument_name" in cols else "",
                         sep_arcmin=sep,
                         target=str(r["target_name"]) if "target_name" in cols else ""))
    df = pd.DataFrame(rows)
    if len(df):
        df = df.sort_values("expstart").reset_index(drop=True)
    return df


def point_in_region(region, ra, dec):
    """True/False if (ra, dec) is inside a MAST ``s_region``; None if unparsable.

    MAST returns either ``POLYGON ra dec ra dec ...`` (with or without
    parentheses, possibly several polygons whose union is the footprint) or
    ``CIRCLE ra dec radius``.  A footprint test is what we need: the pointing
    centre of a drizzled mosaic can be several arcminutes away from a candidate
    that the mosaic still covers.
    """
    if not region:
        return None
    import re
    txt = region.strip().replace("(", " ").replace(")", " ")
    up = txt.upper()
    if up.startswith("CIRCLE"):
        nums = _floats(txt[6:])
        if len(nums) < 3:
            return None
        return _sep_arcmin(ra, dec, nums[0], nums[1]) <= nums[2] * 60.0
    if "POLYGON" in up:
        polys = re.split("POLYGON", txt, flags=re.I)[1:]
        for poly in polys:
            nums = _floats(poly)
            if len(nums) < 6:
                continue
            if _ray_cast(ra, dec, nums[0::2], nums[1::2]):
                return True
        return False
    return None


def _floats(text):
    out = []
    for tok in text.replace(",", " ").split():
        try:
            out.append(float(tok))
        except ValueError:
            pass
    return out


def _ray_cast(x, y, xs, ys):
    inside = False
    n = len(xs)
    for i in range(n):
        x1, y1 = xs[i], ys[i]
        x2, y2 = xs[(i + 1) % n], ys[(i + 1) % n]
        if (y1 > y) != (y2 > y):
            xint = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
            if x < xint:
                inside = not inside
    return inside


def _sep_arcmin(ra1, dec1, ra2, dec2):
    dra = (ra1 - ra2) * np.cos(np.radians(0.5 * (dec1 + dec2)))
    return float(np.hypot(dra, dec1 - dec2) * 60.0)


# --------------------------------------------------------------------------- #
# per-dither measurement
# --------------------------------------------------------------------------- #

def measure_cal(path, ra, dec, r_ap=3.0, r_ann=(16.0, 26.0), quad_r=(3.0, 6.0),
                half=40, delete=False):
    """DQ-aware aperture photometry of one level-2 exposure at (ra, dec).

    Returns ``dq_frac`` inside ``r_ap`` (the veto statistic), the aperture flux
    in nJy, the four quadrant sums in nJy, and ``PA_V3``/``EXPTIME``/``DETECTOR``
    straight from the ``_cal.fits`` header.
    """
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    try:
        with fits.open(path, memmap=False) as h:
            sci = np.asarray(h["SCI"].data, dtype=float)
            hdr = h["SCI"].header.copy()
            err = np.asarray(h["ERR"].data, dtype=float) if "ERR" in h else None
            dq = np.asarray(h["DQ"].data) if "DQ" in h else None
    except Exception:
        return None
    finally:
        if delete:
            try:
                os.remove(path)
            except OSError:
                pass

    wcs = WCS(hdr, naxis=2)
    ny, nx = sci.shape
    px, py = wcs.world_to_pixel(SkyCoord(ra * u.deg, dec * u.deg))
    px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
    if not (half < px < nx - half and half < py < ny - half):
        return None
    xi, yi = int(round(px)), int(round(py))
    sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
    d = sci[sl]
    e = err[sl] if err is not None else np.ones_like(d)
    q = dq[sl] if dq is not None else np.zeros(d.shape, np.int16)

    conv = float(hdr.get("PIXAR_SR", np.nan)) * 1e15          # MJy/sr -> nJy
    if not np.isfinite(conv) or conv <= 0:
        conv = 1.0
    yy, xx = np.mgrid[0:d.shape[0], 0:d.shape[1]]
    rr = np.hypot(xx - half, yy - half)
    clean = np.isfinite(d) & (q == 0)
    annm = (rr > r_ann[0]) & (rr < r_ann[1]) & clean
    bkg = float(np.nanmedian(d[annm])) if annm.sum() > 20 else 0.0
    var = e ** 2

    out = dict(dq_frac=np.nan, flux_njy=np.nan, err_njy=np.nan, npix=0,
               pa_v3=float(hdr.get("PA_V3", np.nan)),
               exptime=float(hdr.get("EXPTIME", np.nan)),
               detector=str(hdr.get("DETECTOR", "")),
               filter=str(hdr.get("FILTER", "")),
               pixar_sr=float(hdr.get("PIXAR_SR", np.nan)))
    apm = rr <= r_ap
    n_tot = int(apm.sum())
    n_good = int((apm & clean).sum())
    out["dq_frac"] = 1.0 - n_good / max(n_tot, 1)
    out["npix"] = n_good
    if n_good:
        f = float(np.nansum(d[apm & clean] - bkg))
        fe = float(np.sqrt(np.nansum(var[apm & clean])))
        out["flux_njy"] = f * conv
        out["err_njy"] = fe * conv

    qm = (rr > quad_r[0]) & (rr <= quad_r[1]) & clean
    for nm, mask in (
            ("N", qm & (yy < half)),
            ("S", qm & (yy > half)),
            ("E", qm & (xx < half)),
            ("W", qm & (xx > half))):
        out[f"q{nm}_njy"] = (float(np.nansum(d[mask] - bkg)) * conv) if mask.any() else np.nan
        out[f"q{nm}_err"] = (float(np.sqrt(np.nansum(var[mask]))) * conv) if mask.any() else np.nan
    return out


def dither_audit(ra, dec, filt, expstart, tag, window_days=6.0, max_dq=0.05,
                 r_ap=3.0, r_ann=(16.0, 26.0), log=print, keep_files=False,
                 visit=None):
    """Audit every level-2 dither of one epoch; average only the clean ones.

    Returns ``(per_dither_df, summary_dict)``.  ``summary`` contains the
    DQ-vetoed mean flux, its error, the number of clean dithers and the
    per-dither PA_V3 values (raw headers, never the north-up mosaics).
    """
    ex = epoch_exposures(ra, dec, filt, expstart, window_days=window_days)
    # the DJA association id carries the visit prefix (jw01837008001); using it
    # keeps neighbouring visits that fall inside the same +/-window out
    if ex.empty:
        log(f"[qa] {tag} {filt} @ {expstart:.1f}: no MAST exposures")
        return pd.DataFrame(), dict(tag=tag, filt=filt, expstart=expstart, n_dither=0,
                                    n_clean=0, flux_njy=np.nan, err_njy=np.nan,
                                    pa_v3=np.nan, max_dq=np.nan)
    rows = []
    for r in ex.itertuples():
        prods = cal_products(r.obsid)
        if not prods:
            continue
        for p in prods:
            if visit and not p["filename"].lower().startswith(str(visit).lower()[:13]):
                continue
            dest = os.path.join(CAL_CACHE, f"{p['filename']}")
            try:
                download_mast(p["dataURI"], dest)
            except Exception as exc:
                log(f"[qa]   download failed {p['filename']}: {exc}")
                continue
            m = measure_cal(dest, ra, dec, r_ap=r_ap, r_ann=r_ann,
                            delete=not keep_files)
            if m is None:
                continue
            m.update(obsid=r.obsid, filename=p["filename"], target=r.target)
            rows.append(m)
    if not rows:
        return pd.DataFrame(), dict(tag=tag, filt=filt, expstart=expstart, n_dither=0,
                                    n_clean=0, flux_njy=np.nan, err_njy=np.nan,
                                    pa_v3=np.nan, max_dq=np.nan)
    df = pd.DataFrame(rows)
    df["clean"] = df["dq_frac"] < max_dq
    df = df.sort_values(["obsid", "filename"]).reset_index(drop=True)
    good = df[df["clean"]]
    w = 1.0 / np.maximum(good["err_njy"].to_numpy(), 1e-9) ** 2
    flux = (float(np.sum(good.flux_njy.to_numpy() * w) / np.sum(w)) if len(good) else np.nan)
    err = (float(np.sqrt(1.0 / np.sum(w))) if len(good) else np.nan)
    summ = dict(tag=tag, filt=filt, expstart=expstart,
                n_dither=int(len(df)), n_clean=int(len(good)),
                flux_njy=flux, err_njy=err,
                flux_median_njy=float(good.flux_njy.median()) if len(good) else np.nan,
                dither_scatter_njy=float(good.flux_njy.std(ddof=1)) if len(good) > 1 else 0.0,
                pa_v3=float(np.nanmedian(df.pa_v3)) if df.pa_v3.notna().any() else np.nan,
                max_dq=float(df.dq_frac.max()),
                worst_dither=str(df.loc[df.dq_frac.idxmax(), "filename"]))
    log(f"[qa] {tag} {filt} {expstart:.1f}: {summ['n_clean']}/{summ['n_dither']} clean "
        f"dithers, {flux:.2f} +/- {err:.2f} nJy, max DQ_frac {summ['max_dq']:.2f}, "
        f"PA_V3 {summ['pa_v3']:.1f}")
    return df, summ


# --------------------------------------------------------------------------- #
# quadrant / bright-star redistribution test
# --------------------------------------------------------------------------- #

def quadrant_split(diff, x, y, r_in=3.0, r_out=6.0, var=None, unit=10.0,
                   disjoint=True):
    """N/E/S/W sums of a difference image around (x, y), in nJy.

    FITS image convention: +y is north, +x is west (DJA mosaics are north up,
    east left), so ``E`` is the ``dx < 0`` side.

    With ``disjoint=True`` (the default) each pixel belongs to exactly one
    45-degree wedge centred on N, E, S or W, so a compact source lights exactly
    one quadrant and a wing/dipole lights the quadrant facing the star.  With
    ``disjoint=False`` the four half-planes are returned instead (they overlap
    by construction; that is the convention used in the Session-10 `z0194`
    report, kept for comparison).
    """
    yy, xx = np.mgrid[0:diff.shape[0], 0:diff.shape[1]]
    dx = xx - x
    dy = yy - y
    rr = np.hypot(dx, dy)
    ring = (rr > r_in) & (rr <= r_out) & np.isfinite(diff)
    if disjoint:
        wedge = dict(N=(dy > np.abs(dx)), S=(-dy > np.abs(dx)),
                     E=(-dx > np.abs(dy)), W=(dx > np.abs(dy)))
    else:
        wedge = dict(N=(dy > 0), S=(dy < 0), E=(dx < 0), W=(dx > 0))
    if var is None:
        sig = img.mad_sigma(diff[ring]) if ring.any() else np.nan
    out = {}
    for nm, w in wedge.items():
        mask = ring & w
        s = float(np.nansum(diff[mask])) * unit
        if var is not None:
            e = float(np.sqrt(np.nansum(np.asarray(var)[mask]))) * unit
        elif np.isfinite(sig):
            e = float(sig * np.sqrt(mask.sum())) * unit
        else:
            e = np.nan
        out[nm] = s
        out[f"{nm}_err"] = e
        out[f"{nm}_npix"] = int(mask.sum())
    return out


def brightest_neighbour(image, x, y, sep_min_px=4.0, sep_max_px=60.0, n=1):
    """Brightest source near (x, y) outside ``sep_min_px``.

    Returns a list of dicts with pixel separation, position angle (deg east of
    north) and peak value.  Used to decide which quadrant a PSF wing lives in.
    """
    from photutils.detection import DAOStarFinder
    sig = img.mad_sigma(image[np.isfinite(image)])
    if not np.isfinite(sig) or sig <= 0:
        return []
    try:
        tbl = DAOStarFinder(fwhm=2.0, threshold=8.0 * sig)(np.nan_to_num(image))
    except Exception:
        return []
    if tbl is None:
        return []
    xcol = "x_centroid" if "x_centroid" in tbl.colnames else "xcentroid"
    ycol = "y_centroid" if "y_centroid" in tbl.colnames else "ycentroid"
    rows = []
    for r in tbl:
        dx = float(r[xcol]) - x
        dy = float(r[ycol]) - y
        sep = np.hypot(dx, dy)
        if not (sep_min_px <= sep <= sep_max_px):
            continue
        pa = (np.degrees(np.arctan2(-dx, dy))) % 360.0   # east of north
        rows.append(dict(sep_px=sep, pa_deg=float(pa), peak=float(r["peak"]),
                         flux=float(r["flux"])))
    rows.sort(key=lambda r: -r["peak"])
    return rows[:n]


def quadrant_of_pa(pa_deg):
    """Quadrant name for a position angle measured east of north."""
    pa = pa_deg % 360.0
    if pa < 45.0 or pa >= 315.0:
        return "N"
    if pa < 135.0:
        return "E"
    if pa < 225.0:
        return "S"
    return "W"


def redistribution_test(quad, star_pa_deg=None, sigma=4.0):
    """Decide whether a quadrant pattern is a redistribution toward a star.

    A real off-nuclear transient lights up the quadrant it sits in, independent
    of any bright star.  A PSF/wing/dipole change always brightens the quadrant
    pointing at the nearest bright star while the opposite ones go negative.
    """
    names = [n for n in QUAD_NAMES if np.isfinite(quad.get(n, np.nan))]
    if len(names) < 4:
        return dict(verdict="INCOMPLETE", star_quadrant=None, pos_quadrants="",
                    neg_quadrants="")
    vals = {n: quad[n] for n in names}
    errs = {n: quad.get(f"{n}_err", np.nan) for n in names}
    pos = [n for n in names if np.isfinite(errs[n]) and vals[n] > sigma * errs[n]]
    neg = [n for n in names if np.isfinite(errs[n]) and vals[n] < -sigma * errs[n]]
    star_q = quadrant_of_pa(star_pa_deg) if star_pa_deg is not None else None
    verdict = "NO_EXCESS"
    if pos:
        if len(pos) == 1 and star_q is not None and pos[0] == star_q:
            verdict = "REDISTRIBUTION_TOWARD_STAR"
        elif len(pos) == 1:
            verdict = "SINGLE_QUADRANT_AWAY_FROM_STAR"
        else:
            verdict = "MULTI_QUADRANT"
    return dict(verdict=verdict, star_quadrant=star_q,
                pos_quadrants=",".join(pos), neg_quadrants=",".join(neg))
