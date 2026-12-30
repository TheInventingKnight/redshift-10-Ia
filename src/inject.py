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
    """Peak-normalised model flux (nJy) from a unit-x0 sncosmo model."""
    m = arena.M.make_model(model_name, z)
    if "x0" in m.param_names:
        m.set(x0=1.0, x1=x1, c=c)
    elif "amplitude" in m.param_names:
        m.set(amplitude=1.0)
    m.set(t0=0.0)
    try:
        f = float(m.bandflux(arena.SNC[band], time, zp=3631.0, zpsys="ab"))
    except Exception:
        return 0.0
    return 1e9 * max(f, 0.0)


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
