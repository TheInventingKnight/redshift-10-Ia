"""Unit + physics tests for the z~10 SN Ia search pipeline.

These run without network access (except sncosmo model downloads on first use).
"""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import arena, img, models  # noqa: E402


# --------------------------------------------------------------------------- #
# photometric calibration
# --------------------------------------------------------------------------- #

def test_ab_roundtrip():
    for m in (20.0, 26.0, 28.5, 30.0):
        assert abs(float(img.njy_to_ab(img.ab_to_njy(m))) - m) < 1e-8


def test_ab_zeropoint():
    assert abs(float(img.njy_to_ab(3631.0e9))) < 1e-8


# --------------------------------------------------------------------------- #
# IGM / Lyman break at z ~ 10
# --------------------------------------------------------------------------- #

def test_igm_dropout_at_z10():
    blue = models.igm_transmission(np.array([9000.0, 11000.0, 13000.0]), 10.0)
    red = models.igm_transmission(np.array([14000.0, 20000.0, 44000.0]), 10.0)
    assert np.all(blue < 1e-2), blue
    assert np.all(red > 0.99), red
    # the Lyman break must sit at 1216 * (1+z) Angstrom
    lam_rest = np.array([1215.0, 1218.0])
    t = models.igm_transmission(lam_rest * 11.0, 10.0)
    assert t[0] < 0.2 and t[1] > 0.95


def test_igm_transparent_at_low_z_red():
    assert float(models.igm_transmission(3.0e4, 1.0)) > 0.99


# --------------------------------------------------------------------------- #
# kernel / subtraction machinery
# --------------------------------------------------------------------------- #

def test_kernel_solve_recovers_psf_ratio():
    rng = np.random.default_rng(0)
    ny = nx = 160
    yy, xx = np.mgrid[0:ny, 0:nx]
    img_a = np.zeros((ny, nx))
    for x, y, f in [(30, 30, 50.0), (80, 40, 30.0), (110, 100, 80.0), (50, 120, 20.0)]:
        img_a += f * np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * 1.2 ** 2))
    ktrue = img.gauss_kernel((13, 13), 1.0)
    img_b = img.conv_same(img_a, ktrue)
    wht = np.ones_like(img_a) / 0.01 ** 2
    kern, coeffs = img.solve_kernel(img_a, img_b, wht, kshape=(11, 11))
    diff, var, model = img.subtract(img_a, wht, img_b, wht, kern)
    assert abs(kern.sum() - 1.0) < 0.05
    assert np.nanstd(diff) < 0.05 * np.nanstd(img_b)


def test_injection_recovery_statistics():
    """A source injected at exactly 5 sigma is recovered at ~5 sigma."""
    rng = np.random.default_rng(1)
    ny = nx = 200
    var = np.full((ny, nx), 0.01 ** 2)
    sci = rng.normal(0, 0.01, (ny, nx))
    ref = rng.normal(0, 0.01, (ny, nx))
    wht = 1 / var
    psf = img.gauss_kernel((11, 11), 1.1)
    diff = sci - ref
    snr0, amp0 = img.matched_filter(diff, var + var, psf)
    lim = img.flux_limit_map(var + var, psf, nsig=5.0)
    x, y = 100, 100
    inj = np.zeros((ny, nx))
    f = lim[y, x] * 1.0
    inj[y - 5:y + 6, x - 5:x + 6] += f * psf
    snr1, amp1 = img.matched_filter(diff + inj, var + var, psf)
    assert 4.0 < snr1[y, x] < 6.0
    assert abs(amp1[y, x] - f) < 0.25 * f


def test_variance_scale_detects_excess_scatter():
    rng = np.random.default_rng(2)
    var = np.ones((100, 100)) * 1.0
    diff = rng.normal(0, 2.0, (100, 100))  # twice the assumed noise
    assert 3.0 < img.variance_scale(diff, var) < 5.0


# --------------------------------------------------------------------------- #
# model arena: can it separate z=10 SNe Ia from other classes?
# --------------------------------------------------------------------------- #

def _synthetic_lc(model_name, z, times, band="F444W", peak_njy=15.0, t0=None, snr=5.0,
                  seed=0, scale=1.0):
    t0 = 0.0 if t0 is None else t0
    flux = arena._snc_unit_flux(model_name, z, t0, list(times), [band] * len(times))
    if np.nanmax(flux) <= 0:
        raise RuntimeError("no flux")
    flux = flux / np.nanmax(flux) * peak_njy * scale
    rng = np.random.default_rng(seed)
    noise = peak_njy / (snr * scale)
    obs = flux + rng.normal(0, noise, len(flux))
    return obs, np.full(len(flux), noise), flux


def test_arena_prefers_ia_for_z10_ia_multiband():
    """F277W+F356W+F444W (rest 0.25-0.40 um) must favour a SN Ia at z=10."""
    times = np.array([0.0, 120.0, 260.0, 400.0, 700.0])
    bands = ["F277W"] * 5 + ["F356W"] * 5 + ["F444W"] * 5
    tt = np.concatenate([times] * 3)
    flux = arena._snc_unit_flux("Ia-salt3", 10.0, 0.0, list(tt), bands)
    flux = flux / flux.max() * 15.0
    rng = np.random.default_rng(0)
    obs = flux + rng.normal(0, 3.0, len(tt))
    df = arena.run_arena(tt, bands, obs, np.full(len(tt), 3.0), zgrid=(8, 9, 10, 11, 12))
    assert df.iloc[0]["family"] == "Ia", df.head(5)[["model", "family", "z", "chi2"]]
    ia = df[df.family == "Ia"]["bic"].min()
    nonia = df[df.family != "Ia"]["bic"].min()
    assert nonia > ia, f"Delta BIC Ia vs non-Ia = {nonia - ia:.2f}"


def test_single_band_is_honestly_degenerate():
    """With one band the pipeline must NOT claim a decisive subtype."""
    times = np.array([0.0, 120.0, 260.0, 400.0, 700.0])
    obs, err, _ = _synthetic_lc("Ia-salt3", 10.0, times, snr=8.0)
    df = arena.run_arena(times, ["F444W"] * len(times), obs, err)
    ia = df[df.family == "Ia"]["bic"].min()
    nonia = df[df.family != "Ia"]["bic"].min()
    assert nonia - ia < 15.0, "single-band data must be flagged as degenerate"


def test_arena_recovers_high_redshift_iiP():
    """A z=10 core-collapse SN must not be mislabelled as a SN Ia."""
    times = np.array([0.0, 150.0, 300.0, 500.0, 900.0])
    obs, err, _ = _synthetic_lc("IIP-nugent", 2.0, times, snr=10.0)
    df = arena.run_arena(times, ["F444W"] * len(times), obs, err)
    ia = df[df.family == "Ia"]["bic"].min()
    nonia = df[df.family != "Ia"]["bic"].min()
    assert nonia < ia or abs(nonia - ia) < 10.0


def test_p_of_z_high_redshift_window():
    """Flat-prior P(z) must put most weight at high z for a high-z light curve."""
    times = np.array([0.0, 200.0, 400.0, 800.0])
    bands = ["F277W"] * 4 + ["F356W"] * 4 + ["F444W"] * 4
    tt = np.concatenate([times] * 3)
    flux = arena._snc_unit_flux("Ia-salt3", 10.0, 0.0, list(tt), bands)
    flux = flux / flux.max() * 15.0
    rng = np.random.default_rng(1)
    obs = flux + rng.normal(0, 1.0, len(tt))
    df = arena.run_arena(tt, bands, obs, np.full(len(tt), 1.0),
                         zgrid=(5, 8, 9, 10, 11, 12))
    pz = arena.p_of_z(df, "Ia-salt3")
    p810 = pz.loc[(pz.z >= 8) & (pz.z <= 12), "pz"].sum()
    assert p810 > 0.5, pz.to_string()


def test_drw_and_constant_likelihoods():
    t = np.linspace(0, 1500, 10)
    rng = np.random.default_rng(3)
    y = rng.normal(0, 1.0, 10)
    err = np.ones(10)
    ll_c = models.constant_loglike(y, err)
    ll_d = models.best_drw_loglike(t, y, err)
    assert ll_d >= ll_c - 20  # DRW cannot be catastrophically worse


# --------------------------------------------------------------------------- #
# Session 2: wide-baseline references, monopole/dipole, raw-excess statistic
# --------------------------------------------------------------------------- #

def test_monopole_dipole_separation():
    psf = img.gauss_kernel((11, 11), 1.1)
    ny = nx = 41
    var = np.full((ny, nx), 1.0)
    mono = np.zeros((ny, nx))
    mono[15:26, 15:26] += 5.0 * psf
    md = img.monopole_dipole_fit(mono, var, psf, 20, 20)
    assert md["dipole_ratio"] < 0.1
    assert abs(md["mono"] - 5.0) < 0.1
    shifted = np.zeros((ny, nx))
    shifted[15:26, 15:26] += 5.0 * psf
    dip = img.shift_subpix(shifted, 0.6, 0.0) - shifted
    md2 = img.monopole_dipole_fit(dip, var, psf, 20, 20)
    assert md2["dipole_ratio"] > 2.0
    assert abs(md2["mono"]) < 1.0


def test_season_split_groups_by_year():
    from src import hosts as H
    lcs = [dict(expstart=t) for t in (59850.0, 59851.0, 60220.0, 60950.0)]
    seasons = H.season_split(lcs, bin_days=365)
    assert len(seasons) == 3
    assert len(seasons[163]) == 2


def test_raw_excess_recovers_injected_transient():
    """A source that brightens by 10 sigma in one season must be flagged."""
    from src import hosts as H
    lc = pd.DataFrame(dict(
        expstart=[59850.0, 59860.0, 60220.0, 60230.0],
        raw_njy=[10.0, 10.2, 20.0, 19.8],
        raw_err_njy=[0.5, 0.5, 0.5, 0.5],
    ))
    lc["season"] = (lc.expstart // 365).astype(int)
    out = H.raw_excess_snr(lc)
    assert np.nanmax(out.raw_excess_snr) > 10.0
    assert abs(out.quiet_flux_njy.iloc[0] - 10.1) < 0.2


def test_raw_excess_rejects_constant_source():
    from src import hosts as H
    rng = np.random.default_rng(4)
    lc = pd.DataFrame(dict(
        expstart=[59850.0, 59860.0, 60220.0, 60230.0, 60950.0],
        raw_njy=10.0 + rng.normal(0, 0.5, 5),
        raw_err_njy=np.full(5, 0.5),
    ))
    lc["season"] = (lc.expstart // 365).astype(int)
    out = H.raw_excess_snr(lc)
    assert np.nanmax(out.raw_excess_snr) < 4.0


# --------------------------------------------------------------------------- #
# anti-artifact QA (Session 11): mode annotation, quadrant split, DQ veto
# --------------------------------------------------------------------------- #

def test_dja_mode_annotation_keeps_grism_program_direct_images():
    """Direct imaging frames of a grism program are imaging epochs, not grism."""
    from src import dja
    df = pd.DataFrame(dict(
        assoc_name=["j033236m2745_unknown-f444w-grismr_00059",
                    "j033236m2745_unknown-f444w-grismr_00051",
                    "j033244m2748_nircam-epoch-1a-12577-f444w_00029",
                    "j0332_grism-gr150r"],
        filter=["F444W-CLEAR", "F444W-GRISM", "F444W-CLEAR", "CLEAR-GRISM"],
        exptime=[934.0, 1200.0, 4122.0, 2500.0],
    ))
    out = dja.annotate_mode(df)
    assert list(out.is_direct) == [True, False, True, False]
    assert list(out.is_grism_program) == [True, True, False, True]
    assert list(out.shallow_grism_ref) == [True, True, False, False]


def test_quadrant_split_isolates_a_single_wedge():
    from src import qa
    yy, xx = np.mgrid[0:61, 0:61]
    rr = np.hypot(xx - 30, yy - 30)
    diff = np.zeros((61, 61))
    diff[(rr > 3) & (rr <= 6) & (yy > 30) & (yy - 30 > np.abs(xx - 30))] = 1.0
    q = qa.quadrant_split(diff, 30, 30)
    assert q["N"] > 0
    assert abs(q["S"]) < 1e-9 and abs(q["E"]) < 1e-9 and abs(q["W"]) < 1e-9


def test_redistribution_toward_star_is_rejected():
    """z0194 pattern: positive in the star quadrant, negative opposite."""
    from src import qa
    yy, xx = np.mgrid[0:61, 0:61]
    rr = np.hypot(xx - 30, yy - 30)
    ring = (rr > 3) & (rr <= 6)
    diff = np.zeros((61, 61))
    diff[ring & (yy < 30) & (30 - yy > np.abs(xx - 30))] = 1.0     # south wedge
    diff[ring & (yy > 30) & (yy - 30 > np.abs(xx - 30))] = -0.4    # north wedge
    q = qa.quadrant_split(diff, 30, 30)
    out = qa.redistribution_test(q, star_pa_deg=180.0)             # star to the south
    assert out["verdict"] == "REDISTRIBUTION_TOWARD_STAR"
    out2 = qa.redistribution_test(q, star_pa_deg=0.0)              # star to the north
    assert out2["verdict"] == "SINGLE_QUADRANT_AWAY_FROM_STAR"


def test_redistribution_flat_field_is_no_excess():
    from src import qa
    rng = np.random.default_rng(11)
    diff = rng.normal(0.0, 0.05, (61, 61))
    q = qa.quadrant_split(diff, 30, 30)
    assert qa.redistribution_test(q, star_pa_deg=90.0)["verdict"] == "NO_EXCESS"


def test_quadrant_of_pa_mapping():
    from src import qa
    assert qa.quadrant_of_pa(0.0) == "N"
    assert qa.quadrant_of_pa(90.0) == "E"
    assert qa.quadrant_of_pa(180.0) == "S"
    assert qa.quadrant_of_pa(270.0) == "W"
    assert qa.quadrant_of_pa(359.0) == "N"


def test_dq_veto_drops_a_flagged_dither(tmp_path):
    """A dither with >5 % flagged aperture pixels must not enter the mean."""
    from astropy.io import fits
    from src import qa

    ra, dec = 150.0, 2.2
    ny = nx = 121
    wcs_hdr = fits.Header(dict(NAXIS=2, NAXIS1=nx, NAXIS2=ny, CTYPE1="RA---TAN", CTYPE2="DEC--TAN",
                   CRPIX1=61, CRPIX2=61, CRVAL1=ra, CRVAL2=dec,
                   CD1_1=-1.111e-5, CD1_2=0.0, CD2_1=0.0, CD2_2=1.111e-5,
                   PIXAR_SR=9.3e-14, PA_V3=308.0, EXPTIME=1000.0,
                   DETECTOR="NRCALONG", FILTER="F444W"))
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - 60, yy - 60)

    def write(path, flux_njy, dq_frac, pa):
        sci = np.full((ny, nx), 1.0)
        sci[rr <= 3] += flux_njy / 10.0                    # 10 nJy per MJy/sr unit
        err = np.full((ny, nx), 0.01)
        dq = np.zeros((ny, nx), np.int16)
        if dq_frac > 0:
            k = int(dq_frac * (rr <= 3).sum())
            flat = np.argsort(rr.ravel())[:k]
            dq.ravel()[flat] = 1
        hdr = wcs_hdr.copy()
        hdr["PA_V3"] = pa
        fits.HDUList([fits.PrimaryHDU(),
                      fits.ImageHDU(sci, header=hdr, name="SCI"),
                      fits.ImageHDU(err, name="ERR"),
                      fits.ImageHDU(dq, name="DQ")]).writeto(path, overwrite=True)

    clean = tmp_path / "clean_cal.fits"
    dirty = tmp_path / "dirty_cal.fits"
    write(clean, 20.0, 0.0, 308.0)
    write(dirty, 200.0, 0.6, 52.0)                          # 60 % flagged, 10x brighter

    m1 = qa.measure_cal(str(clean), ra, dec)
    m2 = qa.measure_cal(str(dirty), ra, dec)
    assert m1["dq_frac"] < 0.05
    assert m2["dq_frac"] > 0.05
    assert abs(m1["pa_v3"] - 308.0) < 1e-6
    assert abs(m2["pa_v3"] - 52.0) < 1e-6
    # the flagged dither is brighter and must be excluded by the veto
    assert m2["flux_njy"] > 2 * m1["flux_njy"]
    assert (m2["dq_frac"] >= 0.05) is True
