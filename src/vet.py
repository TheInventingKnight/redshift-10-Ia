"""Phase 4 vetting tools that work at any sky position, with no assumption
about the candidate: multi-band deep photometry, Lyman-break dropout test,
photo-z posterior, and archival epoch history.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja, img  # noqa: E402

NIJY = 10.0


def multiband_cutouts(ra, dec, filters=("F090W", "F115W", "F200W", "F277W", "F356W", "F444W"),
                      size_arcsec=4.0):
    """Deep combined-stack cutouts in several bands (DJA thumb service)."""
    fl = ",".join(f.lower() + "-clear" for f in filters)
    r = dja._get(config.DJA_API + "/thumb",
                 params={"coords": f"{ra},{dec}", "filters": fl, "output": "fits",
                         "size": size_arcsec}, timeout=240)
    path = os.path.join(config.CACHE, f"thumb_{ra:.4f}{dec:+.4f}.fits")
    with open(path, "wb") as fh:
        fh.write(r.content)
    from astropy.io import fits
    out = {}
    with fits.open(path) as hdul:
        for hdu in hdul:
            name = hdu.header.get("EXTNAME", "")
            if hdu.data is None or not name:
                continue
            out[name.split("-")[0]] = dict(data=np.asarray(hdu.data, float),
                                           exptime=float(hdu.header.get("EXPTIME", np.nan)))
    os.remove(path)
    return out


def measure_sed(cut, r_ap=4.0, r_ann=(8.0, 14.0)):
    """Aperture photometry + local-noise error in every available band."""
    rows = []
    for band, c in cut.items():
        d = c["data"]
        ny, nx = d.shape
        cy, cx = (ny - 1) / 2.0, (nx - 1) / 2.0
        yy, xx = np.mgrid[0:ny, 0:nx]
        rr = np.hypot(xx - cx, yy - cy)
        ap = rr <= r_ap
        an = (rr >= r_ann[0]) & (rr <= r_ann[1])
        f = float(np.sum(d[ap]) - np.median(d[an]) * ap.sum())
        # local noise from the annulus (empirical, robust)
        sig = 1.4826 * np.median(np.abs(d[an] - np.median(d[an])))
        err = float(sig * np.sqrt(ap.sum()))
        rows.append(dict(band=band, flux_njy=f * NIJY, err_njy=err * NIJY,
                         snr=(f / err if err > 0 else np.nan),
                         mag=float(img.njy_to_ab(f * NIJY)),
                         exptime=c["exptime"]))
    return pd.DataFrame(rows)


EWAVE_UM = {"F070W": 0.704, "F090W": 0.902, "F115W": 1.154, "F150W": 1.501,
            "F200W": 1.990, "F277W": 2.786, "F356W": 3.563, "F410M": 4.092,
            "F444W": 4.421}


def dropout_test(sed, z=None):
    """Lyman-break dropout statistics.

    If a redshift is supplied, "blue" means every band whose pivot wavelength
    falls below 1216 A * (1+z) -- i.e. below the Lyman break -- and the test
    reports the strongest blueward significance, the 5-sigma blueward limit, and
    the first redward detection.  Without z, a fixed blueward band list is used.
    """
    s = sed.set_index("band")
    out = {}
    if z is not None:
        lam_break = 0.1216 * (1.0 + z)
        blue = [b for b in s.index if EWAVE_UM.get(b.replace("-CLEAR", ""), 9) < lam_break]
        red = [b for b in s.index if EWAVE_UM.get(b.replace("-CLEAR", ""), 0) >= lam_break]
        out["lyman_break_um"] = float(lam_break)
    else:
        blue = [b for b in ("F070W", "F090W", "F115W", "F150W") if b in s.index]
        red = [b for b in ("F277W", "F356W", "F444W") if b in s.index]
    out["blue_bands"] = ",".join(b.replace("-CLEAR", "") for b in blue)
    out["red_bands"] = ",".join(b.replace("-CLEAR", "") for b in red)
    if not blue or not red:
        return out
    # strongest blue non-detection and the reddest significant detection
    blue_lim = min((5 * s.loc[b, "err_njy"] for b in blue))
    red_det = [b for b in red if s.loc[b, "snr"] > 5]
    out["blue_5sigma_limit_njy"] = float(blue_lim)
    out["blue_max_snr"] = float(max(s.loc[b, "snr"] for b in blue))
    out["red_detected_bands"] = ",".join(red_det) if red_det else ""
    if red_det:
        b0 = red_det[0]
        out["red_band_flux_njy"] = float(s.loc[b0, "flux_njy"])
        out["dropout_significance"] = float(
            s.loc[b0, "flux_njy"] / np.hypot(s.loc[b0, "err_njy"], blue_lim))
        out["dropout_ratio"] = float(s.loc[b0, "flux_njy"] / max(blue_lim, 1e-9))
    return out


def photoz_grid(sed, zgrid=np.arange(2.0, 15.1, 0.5), templates=None):
    """Flat-prior photo-z from broadband fluxes (dust-free and dusty templates).

    This is a deliberately simple template grid (power-law SEDs with a Lyman
    break and optional dust), used only as an *independent* check on the
    dropout test; NIRSpec z_spec supersedes it whenever available.
    """
    from src import models
    s = sed[np.isfinite(sed.flux_njy) & (sed.err_njy > 0)]
    if len(s) < 3:
        return pd.DataFrame(columns=["z", "pz"])
    obs = s.flux_njy.to_numpy(float)
    err = s.err_njy.to_numpy(float)
    bands = [b.replace("-CLEAR", "") for b in s.band]
    import sncosmo
    rows = []
    for z in zgrid:
        best = np.inf
        for beta in (-1.0, 0.0, 1.0, 2.0, 3.0):       # f_lambda ~ lambda^beta
            for av in (0.0, 0.5, 1.5):
                pred = []
                for b in bands:
                    bp = sncosmo.get_bandpass(b.lower())
                    w = np.asarray(bp.wave, float)
                    t = np.asarray(bp(w), float)
                    rest = w / (1.0 + z)
                    f = (rest / 3000.0) ** beta
                    f = f * models.dust_transmission(rest, av)
                    f = f * models.igm_transmission(w, z)
                    num = np.trapezoid(f * t * w, w)
                    den = np.trapezoid(t * w, w)
                    pred.append(num / den if den > 0 else 0.0)
                pred = np.array(pred)
                if not np.any(pred > 0):
                    continue
                a = np.sum(pred * obs / err ** 2) / np.sum(pred ** 2 / err ** 2)
                chi2 = float(np.sum(((obs - a * pred) / err) ** 2))
                best = min(best, chi2)
        rows.append(dict(z=float(z), chi2=best))
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    p = np.exp(-0.5 * (df.chi2 - df.chi2.min()))
    df["pz"] = p / p.sum()
    return df


def archival_epochs(ra, dec, arcmin=0.02):
    """Every public exposure (JWST + HST) touching a position, with times."""
    ex = dja.exposures(ra, dec, arcmin=arcmin)
    if ex.empty:
        return ex
    cols = [c for c in ["file", "filter", "instrume", "exptime", "expstart", "dataset"]
            if c in ex.columns]
    ex = ex[cols].copy()
    ex["expstart"] = pd.to_numeric(ex["expstart"], errors="coerce")
    return ex.sort_values("expstart")
