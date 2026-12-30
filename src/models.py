"""Supernova spectral models, IGM absorption, and class-comparison machinery.

Design notes
------------
* No cosmological rate or delay-time prior enters anywhere.  Models are compared
  purely by how well they reproduce the measured difference photometry.
* IGM absorption uses the empirical Ly-alpha forest effective opacity
  tau_eff(z) = 0.0023 (1+z)^3.5 with the Madau (1995) wavelength dependence
  (lambda/lambda_Lya)^3.46, plus Lyman-continuum absorption blueward of 912 A
  rest.  At z ~ 10 this makes F090W/F115W (< 1.34 um observed) essentially
  opaque, which is exactly the dropout signature the search relies on.
* Observed-frame time dilation is handled by sncosmo through the model
  redshift: rest-frame model times are stretched by exactly (1+z).
"""
import numpy as np
import sncosmo

LYA_REST = 1215.67
LYC_REST = 911.75


def igm_transmission(wave_obs_angstrom, z):
    """Mean IGM transmission blueward of Ly-alpha (empirical Madau-like law)."""
    wave_rest = np.asarray(wave_obs_angstrom, dtype=float) / (1.0 + z)
    tau_eff = 0.0023 * (1.0 + z) ** 3.5
    x = np.clip(wave_rest / LYA_REST, 0.0, 1.0)
    tau_forest = np.where(wave_rest < LYA_REST, tau_eff * x ** 3.46, 0.0)
    tau_lyc = np.where(wave_rest < LYC_REST,
                       30.0 * (np.clip(wave_rest / LYC_REST, 1e-3, 1.0)) ** 3.0, 0.0)
    return np.exp(-(tau_forest + tau_lyc))


class IGM(sncosmo.PropagationEffect):
    """sncosmo propagation effect: IGM absorption, tied to the model redshift."""

    _param_names = ["z"]
    param_names_latex = ["z"]
    _minwave = 500.0
    _maxwave = 3.0e5

    def __init__(self, name=None):
        self.name = name
        self._parameters = np.array([0.0])

    def propagate(self, wave, flux, phase):
        return wave, flux * igm_transmission(wave, self._parameters[0])


def dust_transmission(wave_rest_angstrom, av, kind="ccm89"):
    """Host/MW dust transmission curve evaluated at rest-frame wavelength."""
    wave = np.asarray(wave_rest_angstrom, dtype=float)
    if av <= 0:
        return np.ones_like(wave)
    cls = {"ccm89": sncosmo.CCM89Dust, "f99": sncosmo.F99Dust,
           "od94": sncosmo.OD94Dust}[kind]
    dust = cls()
    dust.set(ebv=av / 3.1)
    out = dust.propagate(wave, np.ones_like(wave), 0.0)
    t = out[1] if isinstance(out, tuple) else out
    return np.asarray(t, dtype=float)


# --------------------------------------------------------------------------- #
# Model library
# --------------------------------------------------------------------------- #

SN_MODELS = {
    "Ia-salt3":    "salt3",
    "Ia-nugent":   "nugent-sn1a",
    "IIP-nugent":  "nugent-sn2p",
    "IIL-nugent":  "nugent-sn2l",
    "IIb-snana":   "snana-2004gq",
    "Ib-nugent":   "nugent-sn1b",
    "Ic-nugent":   "nugent-sn1bc",
    "IcBL-1998bw": "s11-2005hl",
}

CLASS_FAMILY = {
    "Ia-salt3": "Ia", "Ia-nugent": "Ia",
    "IIP-nugent": "II", "IIL-nugent": "II", "IIb-snana": "II",
    "Ib-nugent": "Ib/c", "Ic-nugent": "Ib/c", "IcBL-1998bw": "Ib/c",
    "SLSN-I": "SLSN", "SLSN-II": "SLSN",
    "PISN": "exotic", "TDE": "exotic", "GRB-AG": "exotic", "AGN-DRW": "AGN",
}

# typical absolute magnitudes, used only to *report* implied luminosities
M_PEAK_TYPICAL = {"Ia-salt3": -19.3, "IIP-nugent": -16.5, "IIL-nugent": -17.0,
                  "Ib-nugent": -17.5, "Ic-nugent": -17.5, "IcBL-1998bw": -19.0,
                  "SLSN-I": -21.5, "PISN": -22.0, "TDE": -20.0}


def make_model(model_name, z, av=0.0, mw_ebv=0.0):
    """Bare sncosmo source model at redshift z.

    Dust and IGM are applied explicitly in :func:`band_flux_njy` so that every
    attenuation term is visible and testable, and so that bands that fall
    outside a model's rest-frame range return zero flux rather than raising.
    """
    m = sncosmo.Model(source=sncosmo.get_source(SN_MODELS[model_name]))
    m.set(z=float(z))
    if av > 0 and "Av" in m.param_names:
        m.set(Av=av)
    return m


def band_flux_njy(model, band, time, z=None, av=0.0, mw_ebv=0.0, dwave=5.0,
                  igm=True):
    """Model flux density (nJy) in one JWST band at observed time `time`.

    Integrates  F_lambda(lambda_obs) * T_dust(rest) * T_IGM(obs) * T_MW(obs)
    with the bandpass response, and returns 0 outside the model's rest-frame
    coverage (i.e. an honest dropout).
    """
    bp = sncosmo.get_bandpass(band if not band.isupper() else band.lower())
    z = float(model.get("z") if z is None else z)
    wmin, wmax = float(bp.wave[0]), float(bp.wave[-1])
    wave = np.arange(wmin, wmax + dwave, dwave)
    rest = wave / (1.0 + z)
    src = model.source
    ok = (rest >= src.minwave()) & (rest <= src.maxwave())
    if ok.sum() < 3:
        return 0.0
    wave, rest = wave[ok], rest[ok]
    f = np.asarray(model._flux(float(time), wave), dtype=float).reshape(-1)
    if f.size != wave.size:
        return 0.0
    f = np.nan_to_num(f)
    if av > 0:
        f = f * dust_transmission(rest, av)
    if mw_ebv > 0:
        f = f * dust_transmission(wave, mw_ebv)
    if igm:
        f = f * igm_transmission(wave, z)
    trans = np.asarray(bp(wave), dtype=float)
    den = np.trapezoid(trans * wave, wave)
    if den <= 0:
        return 0.0
    f_lam = np.trapezoid(f * trans * wave, wave) / den           # erg/s/cm2/A
    lam_mean = np.trapezoid(trans * wave * wave, wave) / den     # Angstrom
    f_nu_cgs = f_lam * lam_mean ** 2 / 2.998e18
    return float(1e9 * f_nu_cgs / 1e-23)                     # nJy


# --------------------------------------------------------------------------- #
# Analytic non-SN alternatives
# --------------------------------------------------------------------------- #

def _bb_shape(wave_rest_angstrom, T):
    from astropy import units as u
    from astropy.modeling.models import BlackBody
    bb = BlackBody(temperature=T * u.K)
    f = np.nan_to_num(np.asarray(bb(wave_rest_angstrom * u.AA).value, dtype=float))
    return f / np.nanmax(f)


def tde_flux(wave_obs, t_obs_days, t0, amp, z, T_K=2.0e4, rise_days=30.0,
             decay_index=1.67):
    """Blackbody TDE: Gaussian rise then t^-5/3 decay in the rest frame."""
    dt_rest = (np.asarray(t_obs_days, float) - t0) / (1.0 + z)
    shape = np.where(dt_rest < 0, np.exp(-(dt_rest / rise_days) ** 2),
                     1.0 / (1.0 + np.clip(dt_rest, 0, None) / rise_days) ** decay_index)
    return amp * shape * _bb_shape(np.asarray(wave_obs, float) / (1.0 + z), T_K)


def pisn_flux(wave_obs, t_obs_days, t0, amp, z, T_K=1.5e4, width_days=120.0):
    """Pair-instability SN: hot blackbody on a broad rest-frame plateau."""
    dt_rest = (np.asarray(t_obs_days, float) - t0) / (1.0 + z)
    shape = (1.0 / (1.0 + np.exp(-(dt_rest + 30.0) / 20.0))
             / (1.0 + np.exp((dt_rest - width_days) / 25.0)))
    return amp * shape * _bb_shape(np.asarray(wave_obs, float) / (1.0 + z), T_K)


def grb_afterglow_flux(wave_obs, t_obs_days, t0, amp, z, alpha=1.1, beta=1.0):
    """Synchrotron afterglow: F_nu ~ (t-t0)^-alpha nu^-beta."""
    dt_rest = np.clip((np.asarray(t_obs_days, float) - t0) / (1.0 + z), 1e-3, None)
    return amp * dt_rest ** (-alpha) * (np.asarray(wave_obs, float) / 1e4) ** (-beta)


def drw_loglike(t, y, err, tau, sigma, mu):
    """Damped random walk (Kelly et al. 2009) log-likelihood."""
    t, y, err = np.asarray(t, float), np.asarray(y, float), np.asarray(err, float)
    n = len(t)
    cov = sigma ** 2 * np.exp(-np.abs(t[:, None] - t[None, :]) / tau)
    cov += np.diag(err ** 2)
    sign, logdet = np.linalg.slogdet(cov)
    if sign <= 0 or not np.isfinite(logdet):
        return -np.inf
    r = y - mu
    try:
        return -0.5 * (r @ np.linalg.solve(cov, r) + logdet + n * np.log(2 * np.pi))
    except np.linalg.LinAlgError:
        return -np.inf


def best_drw_loglike(t, y, err, grid_tau=(10, 50, 200, 600, 1500, 4000), grid_sigma=None):
    """Maximise the DRW likelihood over a tau/sigma grid (flat priors)."""
    y = np.asarray(y, float)
    mu = float(np.median(y))
    scatter = max(float(np.nanstd(y)), float(np.nanmedian(err)), 1e-3)
    if grid_sigma is None:
        grid_sigma = np.array([0.05, 0.2, 0.5, 1.0, 2.0]) * scatter
    best = -np.inf
    for tau in grid_tau:
        for sg in grid_sigma:
            best = max(best, drw_loglike(t, y, err, tau, sg, mu))
    return best


def constant_loglike(y, err):
    """Log-likelihood of a constant (no transient) model."""
    y, err = np.asarray(y, float), np.asarray(err, float)
    w = 1.0 / err ** 2
    mu = np.sum(y * w) / np.sum(w)
    return -0.5 * np.sum(((y - mu) / err) ** 2 + np.log(2 * np.pi * err ** 2))


def bic(chi2, n_data, n_params):
    """Bayesian information criterion (works elementwise on arrays/Series)."""
    import numpy as _np
    chi2 = _np.asarray(chi2, dtype=float)
    n = _np.maximum(_np.asarray(n_data, dtype=float), 2.0)
    k = _np.asarray(n_params, dtype=float)
    out = chi2 + k * _np.log(n)
    return float(out) if out.ndim == 0 else out


def delta_bic(chi2_a, chi2_b, n_data, npar_a, npar_b):
    """BIC_b - BIC_a (negative => model a preferred)."""
    return bic(chi2_b, n_data, npar_b) - bic(chi2_a, n_data, npar_a)
