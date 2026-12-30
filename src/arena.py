"""Model-comparison arena: pure data-likelihood ranking of physical scenarios.

Every candidate light curve is fitted with every model class over a redshift
grid, with the amplitude solved analytically (linear in flux).  The redshift
prior is *flat*: the reported P(z) is exp(-chi2/2) normalised over the grid,
i.e. no cosmological rate or delay-time weighting of any kind.
"""
import numpy as np
import sncosmo

from . import models as M

SNC = {"F070W": "f070w", "F090W": "f090w", "F115W": "f115w", "F150W": "f150w",
       "F200W": "f200w", "F277W": "f277w", "F356W": "f356w", "F410M": "f410m",
       "F444W": "f444w", "F560W": "f560w", "F770W": "f770w", "F1000W": "f1000w",
       "F1280W": "f1280w", "F1500W": "f1500w", "F1800W": "f1800w", "F2100W": "f2100w"}

_EWAVE_UM = {"F070W": 0.704, "F090W": 0.902, "F115W": 1.154, "F150W": 1.501,
             "F200W": 1.990, "F277W": 2.786, "F356W": 3.563, "F410M": 4.092,
             "F444W": 4.421, "F560W": 5.6, "F770W": 7.7, "F1000W": 10.0,
             "F1280W": 12.8, "F1500W": 15.0, "F1800W": 18.0, "F2100W": 21.0}


def _band_weights(band_name, z_obs=True):
    """Bandpass response on a wavelength grid (for analytic model photometry)."""
    bp = sncosmo.get_bandpass(SNC[band_name])
    w = np.asarray(bp.wave, float)
    t = np.asarray(bp.transmit, float)
    return w, t


def synth_flux_ratio(shape_fn, band_name, z):
    """Band-averaged f_nu of an analytic shape, including IGM at redshift z.

    ``shape_fn(wave_obs_angstrom)`` returns an unnormalised f_nu.
    Returns the band-averaged f_nu in arbitrary units.
    """
    w, t = _band_weights(band_name)
    f = shape_fn(w) * M.igm_transmission(w, z)
    num = np.trapz(f * t * w, w)
    den = np.trapz(t * w, w)
    return float(num / den) if den > 0 else 0.0


# --------------------------------------------------------------------------- #
# sncosmo-based predictions (unit amplitude)
# --------------------------------------------------------------------------- #

def _snc_unit_flux(model_name, z, t0, times, bands, av=0.0):
    """Predicted nJy for unit amplitude of an sncosmo model."""
    m = M.make_model(model_name, z, av=av)
    if "x0" in m.param_names:
        m.set(x0=1.0)
    elif "amplitude" in m.param_names:
        m.set(amplitude=1.0)
    m.set(t0=float(t0))
    out = np.zeros(len(bands), dtype=float)
    for b in sorted(set(bands)):
        idx = [i for i, bb in enumerate(bands) if bb == b]
        tt = np.asarray(times, float)[idx]
        try:
            f = np.asarray(m.bandflux(SNC[b], tt, zp=3631.0, zpsys="ab"), dtype=float)
            out[idx] = 1e9 * np.nan_to_num(f, nan=0.0, posinf=0.0, neginf=0.0)
        except Exception:
            out[idx] = 0.0
    return out


def _analytic_unit_flux(kind, z, t0, times, bands, **kw):
    """Predicted nJy for unit amplitude of an analytic exotic model."""
    out = np.zeros(len(bands), dtype=float)
    for i, (b, t) in enumerate(zip(bands, times)):
        ew = _EWAVE_UM.get(b.replace("-", ""), None)
        if ew is None:
            continue
        wave = ew * 1e4  # observed pivot wavelength in Angstrom
        if kind == "TDE":
            s = M.tde_flux(wave, t, t0, 1.0, z, **kw)
        elif kind == "PISN":
            s = M.pisn_flux(wave, t, t0, 1.0, z, **kw)
        elif kind == "GRB-AG":
            s = M.grb_afterglow_flux(wave, t, t0, 1.0, z, **kw)
        else:
            raise KeyError(kind)
        out[i] = synth_flux_ratio(lambda w: M._bb_shape(w, 1e4) * 0, b, z) * 0 + float(s)
    return out


# --------------------------------------------------------------------------- #
# Linear amplitude fit and chi2
# --------------------------------------------------------------------------- #

def fit_amplitude(pred, flux, err):
    """Weighted least-squares amplitude with its error."""
    ok = np.isfinite(pred) & np.isfinite(flux) & np.isfinite(err) & (err > 0)
    if ok.sum() < 2 or not np.any(pred[ok] != 0):
        return np.nan, np.nan, np.inf, int(ok.sum())
    w = 1.0 / err[ok] ** 2
    p, y = pred[ok], flux[ok]
    denom = np.sum(w * p * p)
    if denom <= 0:
        return np.nan, np.nan, np.inf, int(ok.sum())
    a = np.sum(w * p * y) / denom
    a_err = 1.0 / np.sqrt(denom)
    chi2 = float(np.sum(w * (y - a * p) ** 2))
    return float(a), float(a_err), chi2, int(ok.sum())


def _t0_grid(times, z, span_days=None, step_days=45.0):
    t = np.asarray(times, float)
    span = span_days if span_days is not None else max(400.0, (t.max() - t.min()) + 600.0)
    return np.arange(t.min() - span / 2, t.max() + span / 2 + step_days, step_days)


def evaluate_model(model_name, z, times, bands, flux, err, av_grid=(0.0, 0.5, 1.0),
                   t0_step=45.0, refine=True):
    """Best-fit amplitude/t0 (and dust, on a grid) for one model at one z."""
    best = dict(chi2=np.inf, amp=np.nan, amp_err=np.nan, t0=np.nan, av=np.nan, n=0)
    for av in (av_grid if model_name.startswith("Ia") else (0.0,)):
        try:
            p0 = _snc_unit_flux(model_name, z, 0.0, times, bands, av=av)
        except Exception:
            return best
        if not np.any(p0 != 0):
            continue
        for t0 in _t0_grid(times, z, step_days=t0_step):
            pred = _snc_unit_flux(model_name, z, t0, times, bands, av=av)
            a, ae, chi2, n = fit_amplitude(pred, flux, err)
            if chi2 < best["chi2"]:
                best = dict(chi2=chi2, amp=a, amp_err=ae, t0=float(t0), av=float(av), n=n)
        if refine and np.isfinite(best["t0"]):
            for t0 in np.arange(best["t0"] - t0_step, best["t0"] + t0_step, t0_step / 5.0):
                pred = _snc_unit_flux(model_name, z, t0, times, bands, av=av)
                a, ae, chi2, n = fit_amplitude(pred, flux, err)
                if chi2 < best["chi2"]:
                    best = dict(chi2=chi2, amp=a, amp_err=ae, t0=float(t0), av=float(av), n=n)
    return best


def evaluate_analytic(kind, z, times, bands, flux, err, t0_step=45.0, **kw):
    best = dict(chi2=np.inf, amp=np.nan, amp_err=np.nan, t0=np.nan, av=np.nan, n=0)
    p0 = _analytic_unit_flux(kind, z, 0.0, times, bands, **kw)
    if not np.any(p0 != 0):
        return best
    for t0 in _t0_grid(times, z, step_days=t0_step):
        pred = _analytic_unit_flux(kind, z, t0, times, bands, **kw)
        a, ae, chi2, n = fit_amplitude(pred, flux, err)
        if chi2 < best["chi2"]:
            best = dict(chi2=chi2, amp=a, amp_err=ae, t0=float(t0), av=0.0, n=n)
    if np.isfinite(best["t0"]):
        for t0 in np.arange(best["t0"] - t0_step, best["t0"] + t0_step, t0_step / 5.0):
            pred = _analytic_unit_flux(kind, z, t0, times, bands, **kw)
            a, ae, chi2, n = fit_amplitude(pred, flux, err)
            if chi2 < best["chi2"]:
                best = dict(chi2=chi2, amp=a, amp_err=ae, t0=float(t0), av=0.0, n=n)
    return best


def run_arena(times, bands, flux, err, zgrid=(3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 14),
              snc_models=None, analytic=None, t0_step=45.0, log=None):
    """Full model x redshift leaderboard for one candidate light curve."""
    snc_models = snc_models or ["Ia-salt3", "Ia-nugent", "IIP-nugent", "IIL-nugent",
                                "Ib-nugent", "Ic-nugent", "IcBL-1998bw"]
    analytic = analytic if analytic is not None else [("SLSN-I", dict(kind="PISN", T_K=1.2e4, width_days=80.0)),
                                                     ("PISN", dict(kind="PISN", T_K=2.0e4, width_days=140.0)),
                                                     ("TDE", dict(kind="TDE", T_K=2.5e4)),
                                                     ("GRB-AG", dict(kind="GRB-AG", alpha=1.0, beta=1.0))]
    rows = []
    for name in snc_models:
        for z in zgrid:
            b = evaluate_model(name, z, times, bands, flux, err, t0_step=t0_step)
            if not np.isfinite(b["chi2"]):
                continue
            npar = 4 if name.startswith("Ia") else 3
            rows.append(dict(model=name, family=M.CLASS_FAMILY.get(name, "?"), z=float(z),
                             chi2=b["chi2"], amp=b["amp"], amp_err=b["amp_err"],
                             t0=b["t0"], av=b["av"], n=b["n"], npar=npar))
    for name, spec in analytic:
        spec = dict(spec)
        kind = spec.pop("kind")
        for z in zgrid:
            b = evaluate_analytic(kind, z, times, bands, flux, err, t0_step=t0_step, **spec)
            if not np.isfinite(b["chi2"]):
                continue
            rows.append(dict(model=name, family=M.CLASS_FAMILY.get(name, "exotic"),
                             z=float(z), chi2=b["chi2"], amp=b["amp"], amp_err=b["amp_err"],
                             t0=b["t0"], av=0.0, n=b["n"], npar=3))
    out = np.array(rows, dtype=object) if not rows else None
    import pandas as pd
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["bic"] = M.bic(df["chi2"], df["n"], df["npar"])
    df["snr_amp"] = df["amp"] / df["amp_err"]
    df = df.sort_values("chi2").reset_index(drop=True)
    df["dchi2"] = df["chi2"] - df["chi2"].iloc[0]
    df["dbic"] = df["bic"] - df["bic"].iloc[0]
    return df


def p_of_z(arena_df, model="Ia-salt3"):
    """Flat-prior posterior P(z) from the best chi2 at each z for one model."""
    import pandas as pd
    sub = arena_df[arena_df.model == model]
    if sub.empty:
        return pd.DataFrame(columns=["z", "chi2", "pz"])
    best = sub.loc[sub.groupby("z")["chi2"].idxmin()].sort_values("z")
    chi2 = best["chi2"].to_numpy()
    pz = np.exp(-0.5 * (chi2 - chi2.min()))
    pz /= pz.sum()
    return pd.DataFrame({"z": best["z"].to_numpy(), "chi2": chi2, "pz": pz,
                         "amp": best["amp"].to_numpy()})


def absolute_magnitude(amp_njy, z, model="Ia-salt3"):
    """Implied M_B (rest-frame B at peak) and luminosity distance modulus.

    Uses the fitted amplitude relative to the unit-amplitude model, i.e. the
    observed peak rest-frame B magnitude minus the model's own absolute
    magnitude at that amplitude -- a pure data -> physics conversion with no
    rate prior.
    """
    from astropy.cosmology import FlatLambdaCDM
    cosmo = FlatLambdaCDM(H0=70, Om0=0.3)
    mu = cosmo.distmod(z).value if z > 0 else np.nan
    if not np.isfinite(amp_njy) or amp_njy <= 0:
        return np.nan, mu
    m = M.make_model(model, z) if model in M.SN_MODELS else None
    if m is None:
        return np.nan, mu
    # rest-frame B bandpass
    try:
        bp = sncosmo.get_bandpass("bessellb")
        m.set(x0=1.0, t0=0.0, x1=0.0, c=0.0)
        f = float(m.bandflux(bp, 0.0, zp=3631.0, zpsys="ab"))
        m_gb = -2.5 * np.log10(max(f, 1e-300) / 3631.0)
        m_obs_b = -2.5 * np.log10(amp_njy / 3631e9) + m_gb
        return m_obs_b - mu, mu
    except Exception:
        return np.nan, mu
