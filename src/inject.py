"""Injection / recovery helper: end-to-end detectability of SNe Ia at high z.

A redshifted SALT3 (or any sncosmo) light curve is injected into a real science
stamp, the full PSF-matched difference pipeline is re-run, and the recovered
matched-filter S/N is recorded.  This measures -- on real noise and real
subtraction residuals -- what a z ~ 10 SN Ia would look like in these data.
"""
import os
import sys

import numpy as np
import sncosmo

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import arena, hosts, img  # noqa: E402


def model_flux_njy(model_name, z, time, band="F444W", x1=0.0, c=0.0):
    """Model flux density (nJy) at rest-frame peak for a unit-amplitude model."""
    m = arena.M.make_model(model_name, z)
    if "x0" in m.param_names:
        m.set(x0=1.0, x1=x1, c=c)
    elif "amplitude" in m.param_names:
        m.set(amplitude=1.0)
    return max(arena.M.band_flux_njy(m, arena.SNC[band], time, z=z), 0.0)


def inject_psf(image, psf, x, y, flux_units):
    """Add a PSF-shaped point source of total flux `flux_units` at (x, y)."""
    out = image.copy()
    h, w = psf.shape
    hy, hx = h // 2, w // 2
    ny, nx = image.shape
    xi, yi = int(round(x)), int(round(y))
    y0, y1 = yi - hy, yi + hy + 1
    x0, x1 = xi - hx, xi + hx + 1
    if y0 < 0 or x0 < 0 or y1 > ny or x1 > nx:
        return out, None
    out[y0:y1, x0:x1] += flux_units * psf
    return out, (xi, yi)


def mag_to_units(mag_ab, unit_njy=10.0):
    """AB mag -> mosaic pixel-unit flux."""
    return float(img.ab_to_njy(mag_ab) / unit_njy)


def salt3_standard_model(z, mB=-19.3, x1=0.0, c=0.0):
    """SALT3 model normalised so that the rest-frame B peak magnitude is mB.

    The normalisation uses a z=0 evaluation of the same x0, so it is a pure
    standard-candle assumption (M_B = -19.3 +/- 0.3) and nothing else.
    """
    import sncosmo
    x0_ref = 1e-5
    m0 = sncosmo.Model(source=sncosmo.get_source("salt3"))
    m0.set(z=0.0, x0=x0_ref, x1=x1, c=c)
    mB_ref = float(m0.bandmag("bessellb", "ab", 0.0))
    x0 = x0_ref * 10 ** (-0.4 * (mB - mB_ref))
    m = arena.M.make_model("Ia-salt3", z)
    m.set(x0=x0, x1=x1, c=c)
    return m


def distmod(z):
    """Distance modulus for a flat LCDM (H0=70, Om=0.3); geometry only."""
    from astropy.cosmology import FlatLambdaCDM
    return FlatLambdaCDM(H0=70, Om0=0.3).distmod(z).value


def salt3_peak_flux_njy(z, band="F444W", mB=-19.3):
    """Apparent peak flux density (nJy) of a standard-candle SN Ia at redshift z.

    sncosmo model fluxes are the flux a source would have at 10 pc, so the
    distance modulus is applied explicitly here.
    """
    m = salt3_standard_model(z, mB=mB)
    f10pc = max(arena.M.band_flux_njy(m, arena.SNC[band], 0.0, z=z), 0.0)
    return f10pc * 10 ** (-0.4 * distmod(z))


def salt3_peak_mag(z, band="F444W", mB=-19.3):
    """Apparent peak AB magnitude of a standard-candle SN Ia at redshift z."""
    f = salt3_peak_flux_njy(z, band=band, mB=mB)
    return float(img.njy_to_ab(f)) if f > 0 else np.inf
