"""Track 1: host-first forced difference photometry at spectroscopically
confirmed high-redshift galaxies.

For a field we download every public per-epoch DJA mosaic *once*, cut out a
small stamp around every high-z host in that field, then build a deep reference
stack and PSF-match-subtract each epoch from it.  A z~10 SN Ia would appear as a
point source at the host position that is present for hundreds of observed
days -- exactly the observed-frame signature we are testing for.
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from astropy.io import fits

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja, img  # noqa: E402

NIJY = 10.0  # mosaic pixel unit = 10 nJy


def build_host_catalog(path=None, zmin=3.0, zgrade_min=2, out="logs/hosts_zspec.csv"):
    """Unique NIRSpec (DJA/msaexp) hosts with a reliable spec-z."""
    path = path or os.path.join(config.CACHE, "nirspec_merged_v4.4.csv.gz")
    if not os.path.exists(path) and os.path.exists(out):
        # the DJA merged catalogue is not re-downloadable anonymously from every
        # host; the committed catalogue carries every column used below
        d = pd.read_csv(out, low_memory=False)
        d = d[(d.z_best >= zmin) & (d.zgrade >= zgrade_min)]
        print(f"[hosts] reusing committed catalogue {out} ({len(d)} hosts z>={zmin})")
        return d.reset_index(drop=True)
    d = pd.read_csv(path, low_memory=False,
                    usecols=["ra", "dec", "z_best", "z_phot", "grade", "zgrade",
                             "effexptm", "grating", "filter", "dataset", "srcid",
                             "phot_f090w_tot_1", "phot_f115w_tot_1", "phot_f150w_tot_1",
                             "phot_f200w_tot_1", "phot_f277w_tot_1", "phot_f356w_tot_1",
                             "phot_f444w_tot_1", "phot_Av", "phot_mass"])
    d = d[(d.z_best >= zmin) & (d.zgrade >= zgrade_min) & np.isfinite(d.ra) & np.isfinite(d.dec)]
    d = d.sort_values(["zgrade", "effexptm"], ascending=False)
    # cluster duplicate NIRSpec entries of the same object with a 0.35" tolerance
    from scipy.spatial import cKDTree
    keep = np.ones(len(d), dtype=bool)
    tree = cKDTree(np.column_stack([d.ra.to_numpy() * np.cos(np.radians(d.dec.to_numpy())),
                                    d.dec.to_numpy()]))
    scale = np.radians(1.0)  # rad per "deg"
    xy = np.column_stack([d.ra.to_numpy() * np.cos(np.radians(d.dec.to_numpy())),
                          d.dec.to_numpy()])
    for i in range(len(d)):
        if not keep[i]:
            continue
        nb = tree.query_ball_point(xy[i], r=0.35 / 3600.0)
        for j in nb:
            if j > i:
                keep[j] = False
    d = d[keep].reset_index(drop=True)
    d["host_id"] = [f"z{i:04d}_{ra:.4f}{dec:+.4f}" for i, (ra, dec) in
                    enumerate(zip(d.ra, d.dec))]
    d["zbin"] = pd.cut(d.z_best, [3, 5, 6, 8, 9, 10, 12, 20],
                       labels=["3-5", "5-6", "6-8", "8-9", "9-10", "10-12", ">12"])
    os.makedirs("logs", exist_ok=True)
    d.to_csv(out, index=False)
    print(f"[hosts] {len(d)} unique spec-z hosts with z>={zmin} grade>={zgrade_min} -> {out}")
    print(d["zbin"].value_counts().sort_index().to_string())
    return d


def group_hosts(hosts, ra_ref, dec_ref, radius_arcmin=1.0):
    """Hosts within a radius of a field centre."""
    d = np.hypot((hosts.ra - ra_ref) * np.cos(np.radians(dec_ref)), hosts.dec - dec_ref)
    return hosts[d <= radius_arcmin / 60.0]


def run_field_cutouts(field, ra, dec, hosts, filt, size_arcsec=8.0, round_epoch=30,
                      min_exptime=150.0, max_epochs=None, log=print, box_arcmin=0.1):
    """Per-host epoch discovery, then one download per epoch -> all host cutouts.

    Returns a per-host epoch table (host_id, assoc_name, expstart, exptime, file)
    restricted to the epochs actually cached.
    """
    from astropy.wcs import WCS
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    # 1) epoch discovery per host, union of associations
    need = {}       # assoc_name -> dict(file, expstart, exptime, hosts=set())
    per_host = []
    for _, h in hosts.iterrows():
        try:
            ep = dja.get_epochs(h.ra, h.dec, filters=[filt], box_arcmin=box_arcmin,
                                round_epoch=round_epoch, min_exptime=min_exptime,
                                verbose=False)
        except Exception as exc:
            log(f"  !! epoch query failed for {h.host_id}: {exc}")
            continue
        if ep.empty:
            continue
        for _, e in ep.iterrows():
            rec = need.setdefault(e["assoc_name"], dict(file=e["file"], expstart=float(e["expstart"]),
                                                        exptime=float(e["exptime"]), hosts=set()))
            rec["hosts"].add(h.host_id)
            per_host.append(dict(host_id=h.host_id, assoc_name=e["assoc_name"],
                                 expstart=float(e["expstart"]), exptime=float(e["exptime"]),
                                 file=e["file"], filter=filt, field=field))
    if not need:
        log(f"[{field}/{filt}] no epochs")
        return pd.DataFrame()

    names = sorted(need, key=lambda k: need[k]["expstart"])
    if max_epochs:
        # keep the deepest epochs, then restore time order
        names = sorted(sorted(names, key=lambda k: -need[k]["exptime"])[:max_epochs],
                       key=lambda k: need[k]["expstart"])
    t = np.array([need[k]["expstart"] for k in names])
    log(f"[{field}/{filt}] {len(names)} epochs x {len(hosts)} hosts "
        f"(baseline {t.max()-t.min():.0f} d)")

    host_by_id = {r.host_id: r for _, r in hosts.iterrows()}
    t0 = time.time()
    for k, aname in enumerate(names):
        url = need[aname]["file"]
        # skip the (expensive) download if every host stamp is already cached
        _row = dict(assoc_name=aname, file=url, exptime=need[aname]["exptime"],
                    expstart=need[aname]["expstart"], filter=filt)
        if all(os.path.exists(dja.cutout_key(_row, host_by_id[hid].ra, host_by_id[hid].dec,
                                            size_arcsec))
               for hid in need[aname]["hosts"] if hid in host_by_id):
            continue
        sci_path = os.path.join(config.MOSAIC, os.path.basename(url))
        wht_path = os.path.join(config.MOSAIC, os.path.basename(url).replace("_sci.fits.gz", "_wht.fits.gz"))
        try:
            dja.download(url, sci_path)
            try:
                dja.download(url.replace("_sci.fits.gz", "_wht.fits.gz"), wht_path)
            except Exception:
                pass
        except Exception as exc:
            log(f"  !! download fail {aname}: {exc}")
            continue
        sci, hdr = dja._read_fits_any(sci_path)
        wht = (dja._read_fits_any(wht_path)[0] if os.path.exists(wht_path)
               else np.where(np.isfinite(sci), 1.0, 0.0).astype(np.float32))
        wcs = WCS(hdr, naxis=2)
        row = dict(assoc_name=aname, file=url, exptime=need[aname]["exptime"],
                   expstart=need[aname]["expstart"], filter=filt)
        for hid in need[aname]["hosts"]:
            h = host_by_id[hid]
            key = dja.cutout_key(row, h.ra, h.dec, size_arcsec)
            if os.path.exists(key):
                continue
            pos = SkyCoord(h.ra * u.deg, h.dec * u.deg)
            try:
                cs = Cutout2D(sci, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                              fill_value=np.nan)
                cw = Cutout2D(wht, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                              fill_value=0.0)
            except Exception:
                continue  # host outside this epoch's footprint
            ny_, nx_ = cw.data.shape
            cy0, cy1 = int(ny_ * 0.3), int(ny_ * 0.7)
            cx0, cx1 = int(nx_ * 0.3), int(nx_ * 0.7)
            if np.nanmean(cw.data[cy0:cy1, cx0:cx1] > 0) < 0.95:
                continue  # core of the stamp not covered by this epoch
            os.makedirs(config.CUTOUT, exist_ok=True)
            np.savez_compressed(key, sci=cs.data.astype(np.float32),
                                wht=cw.data.astype(np.float32),
                                wcs=cs.wcs.to_header_string(),
                                exptime=float(need[aname]["exptime"]),
                                expstart=float(need[aname]["expstart"]), assoc=str(aname),
                                host_id=str(hid))
        for f in (sci_path, wht_path):
            try:
                os.remove(f)
            except OSError:
                pass
        del sci, wht
        if k % 5 == 0:
            log(f"   epoch {k+1}/{len(names)} @ {need[aname]['expstart']:.0f} "
                f"({time.time()-t0:.0f}s)")
    dja.prune_cache()
    # 2) keep only epochs whose cutouts actually exist for each host
    rows = []
    for r in per_host:
        h = host_by_id.get(r["host_id"])
        if h is None:
            continue
        if os.path.exists(dja.cutout_key(r, h.ra, h.dec, size_arcsec)):
            rows.append(r)
    out = pd.DataFrame(rows)
    if not out.empty:
        out = out.sort_values(["host_id", "expstart"]).reset_index(drop=True)
    return out


def load_cutouts(field, hosts, filt, epoch_table, size_arcsec=8.0):
    """Return {host_id: [cutout dicts sorted in time]} from the cached stamps."""
    host_by_id = {r.host_id: r for _, r in hosts.iterrows()}
    out = {}
    if epoch_table is None or len(epoch_table) == 0:
        return out
    for hid, grp in epoch_table.groupby("host_id"):
        h = host_by_id.get(hid)
        if h is None:
            continue
        lc = []
        for _, e in grp.sort_values("expstart").iterrows():
            key = dja.cutout_key(e, h.ra, h.dec, size_arcsec)
            if not os.path.exists(key):
                continue
            z = np.load(key, allow_pickle=False)
            lc.append(dict(sci=z["sci"].astype(np.float32), wht=z["wht"].astype(np.float32),
                           exptime=float(z["exptime"]), expstart=float(z["expstart"]),
                           assoc=str(z["assoc"]),
                           wcs=z["wcs"].item() if z["wcs"].shape == () else str(z["wcs"])))
        if len(lc) >= 2:
            out[hid] = lc
    return out


def make_reference(lcs):
    """Inverse-variance weighted stack of all epochs (sigma-clipped)."""
    stack = np.array([l["sci"] for l in lcs], dtype=np.float32)
    wts = np.array([l["wht"] for l in lcs], dtype=np.float32)
    good = np.isfinite(stack) & (wts > 0)
    stack = np.where(good, stack, np.nan)
    with np.errstate(invalid="ignore"):
        med = np.nanmedian(stack, axis=0)
        mad = 1.4826 * np.nanmedian(np.abs(stack - med), axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    mad = np.where(np.isfinite(mad), mad, 0.0)
    clip = np.abs(np.nan_to_num(stack - med)) < np.maximum(5.0 * mad, 1e-3)
    w = np.where(clip & good, wts, 0.0)
    num = np.nansum(np.where(w > 0, np.nan_to_num(stack), 0.0) * w, axis=0)
    den = w.sum(axis=0)
    ref = np.where(den > 0, num / np.maximum(den, 1e-30), np.nan).astype(np.float32)
    ref_wht = den.astype(np.float32)
    return ref, ref_wht


def subtract_epoch(ref, ref_wht, sci, wht, ksize=15, psf_fwhm_px=2.0,
                   bright_pct=99.0, log=None):
    """PSF-match `ref` to `sci` and return diff, var, kernel, psf."""
    yy, xx = img.find_stars(ref, ref_wht, n=50, fwhm_px=psf_fwhm_px)
    psf = img.build_psf(ref, ref_wht, yy, half=5)
    kernel, coeffs = img.solve_kernel(ref, sci, wht, kshape=(ksize, ksize))
    diff, var, model = img.subtract(ref, ref_wht, sci, wht, kernel)
    return diff, var, kernel, psf


def measure_at(diff, var, psf, x, y, search_px=2, monopole=True):
    """Matched-filter amplitude/snr in a small box around (x, y)."""
    snr, amp = img.matched_filter(diff, var, psf)
    ny, nx = snr.shape
    x0, x1 = max(0, int(x) - search_px), min(nx, int(x) + search_px + 1)
    y0, y1 = max(0, int(y) - search_px), min(ny, int(y) + search_px + 1)
    if x1 <= x0 or y1 <= y0:
        return np.nan, np.nan, np.nan, np.nan
    sub = snr[y0:y1, x0:x1]
    if not np.isfinite(sub).any():
        return np.nan, np.nan, np.nan, np.nan
    j = np.unravel_index(np.nanargmax(np.abs(sub)), sub.shape)
    snr_best = float(sub[j])
    amp_best = float(amp[y0 + j[0], x0 + j[1]])
    # aperture-based cross-check (background subtracted on the difference)
    fa, fe = img.aperture_flux(diff, var, x, y, r_ap=2.5, r_ann=(6.0, 11.0))
    if not monopole:
        return snr_best, amp_best, fa, fe
    md = img.monopole_dipole_fit(diff, var, psf, x, y)
    return snr_best, amp_best, fa, fe, md


def season_split(lcs, bin_days=365):
    """Group epochs into seasons (calendar-year bins by default)."""
    seasons = {}
    for l in lcs:
        seasons.setdefault(int(l["expstart"] // bin_days), []).append(l)
    return seasons


def host_lightcurve(lcs, cx=None, cy=None, psf_fwhm_px=2.0, loo=True,
                    loo_mode="season", bin_days=365):
    """Per-epoch difference light curve for one host.

    With ``loo=True`` the reference stack for epoch k excludes epoch k, so a
    genuine transient is never partially subtracted against itself.
    Both the PSF-matched difference amplitude and an independent raw aperture
    measurement of the host are returned, together with the empirically
    measured variance inflation of the difference image.
    """
    ny, nx = lcs[0]["sci"].shape
    x = cx if cx is not None else (nx - 1) / 2.0
    y = cy if cy is not None else (ny - 1) / 2.0
    rows = []
    ref_full, refw_full = make_reference(lcs)
    seasons = season_split(lcs, bin_days)
    for k, l in enumerate(lcs):
        season = int(l["expstart"] // bin_days)
        ref_epochs = None
        if loo and len(lcs) > 2:
            if loo_mode == "season":
                others = [ll for ss, lst in seasons.items() if ss != season for ll in lst]
                if len(others) < 2:      # single-season data: fall back to epoch LOO
                    others = [ll for j, ll in enumerate(lcs) if j != k]
            else:
                others = [ll for j, ll in enumerate(lcs) if j != k]
            ref, ref_wht = make_reference(others)
            ref_epochs = np.array([ll["expstart"] for ll in others], float)
        else:
            ref, ref_wht = ref_full, refw_full
            ref_epochs = np.array([ll["expstart"] for ll in lcs], float)
        try:
            diff, var, kernel, psf = subtract_epoch(ref, ref_wht, l["sci"], l["wht"])
        except Exception as exc:
            rows.append(dict(expstart=l["expstart"], exptime=l["exptime"], assoc=l["assoc"],
                             snr=np.nan, amp=np.nan, ap_flux=np.nan, ap_err=np.nan,
                             err=str(exc)))
            continue
        scale = img.variance_scale(diff, var)
        # peak of the raw (non-subtracted) host is used for the aperture centre
        s, a, fa, fe, md = measure_at(diff, var * scale, psf, x, y)
        # independent raw photometry of the host in this epoch
        raw_var = 1.0 / np.where(l["wht"] > 0, l["wht"], np.inf)
        rf, rfe = img.aperture_flux(l["sci"], raw_var, x, y, r_ap=3.0, r_ann=(8.0, 14.0))
        ref_dt = (np.abs(ref_epochs - l["expstart"]).min() if ref_epochs is not None
                  and len(ref_epochs) else np.nan)
        rows.append(dict(expstart=l["expstart"], exptime=l["exptime"], assoc=l["assoc"],
                         snr=s, amp=a, ap_flux=fa, ap_err=fe, var_scale=scale,
                         raw_flux=rf, raw_err=rfe, season=season,
                         ref_min_dt_days=float(ref_dt),
                         mono_snr=md["mono_snr"], dipole_ratio=md["dipole_ratio"],
                         err=""))
    lc = pd.DataFrame(rows).sort_values("expstart")
    for col in ["snr", "amp", "ap_flux", "ap_err", "raw_flux", "raw_err", "var_scale",
                "mono_snr", "dipole_ratio", "ref_min_dt_days"]:
        lc[col] = pd.to_numeric(lc[col], errors="coerce")
    lc["amp_njy"] = lc["amp"] * NIJY
    lc["ap_njy"] = lc["ap_flux"] * NIJY
    lc["ap_err_njy"] = lc["ap_err"] * NIJY
    lc["raw_njy"] = lc["raw_flux"] * NIJY
    lc["raw_err_njy"] = lc["raw_err"] * NIJY
    lc["mag"] = img.njy_to_ab(lc["amp_njy"])
    lc["mag_raw"] = img.njy_to_ab(lc["raw_njy"])
    return lc, ref_full, refw_full


def lc_stats(lc):
    """Summary statistics of one host light curve (systematics-aware)."""
    ok = lc[np.isfinite(lc["snr"])]
    out = dict(n_epochs=int(len(ok)))
    if len(ok) == 0:
        return out
    snr = ok["snr"].to_numpy(float)
    amp = ok["amp_njy"].to_numpy(float)
    err = np.abs(amp / np.where(snr != 0, snr, np.nan))
    out["max_abs_snr"] = float(np.nanmax(np.abs(snr)))
    out["max_pos_snr"] = float(np.nanmax(snr))
    out["n_epochs_snr5"] = int(np.nansum(snr > 5))
    out["n_epochs_snr3"] = int(np.nansum(snr > 3))
    out["chi2_red"] = float(np.nansum(snr ** 2) / max(len(snr) - 1, 1))
    out["weighted_mean_njy"] = float(np.nansum(amp / err ** 2) / np.nansum(1 / err ** 2))
    # raw-photometry variability: independent of any subtraction systematic
    r = ok["raw_njy"].to_numpy(float)
    re_ = ok["raw_err_njy"].to_numpy(float)
    good = np.isfinite(r) & np.isfinite(re_) & (re_ > 0)
    if good.sum() >= 2:
        w = 1 / re_[good] ** 2
        mu = np.sum(r[good] * w) / np.sum(w)
        out["raw_chi2_red"] = float(np.sum(((r[good] - mu) / re_[good]) ** 2) / (good.sum() - 1))
        out["raw_rms_njy"] = float(np.std(r[good]))
        out["raw_med_njy"] = float(np.median(r[good]))
        out["raw_med_err_njy"] = float(np.median(re_[good]))
        out["raw_mag"] = float(img.njy_to_ab(np.median(r[good])))
    return out


def raw_excess_snr(lc, bin_days=365):
    """Per-epoch significance of a flux *excess* over the quiescent level.

    This is the primary transient discriminator and is independent of any
    image-subtraction systematic.  The quiescent level is the *faintest season*
    (a transient can only add light, so the faintest season is the cleanest
    estimate of the host flux).  The excess significance uses the epoch error
    combined with the scatter of the quiescent season.

    Validated blind on published JWST supernovae
    (``validation/positive_controls_summary.csv``):
      AT2023adsy  z=2.903 Ia   -> ~17 sigma
      AT2023adsv  z=3.610 IIP  -> ~8 sigma  (dipole-dominated in the difference
                                             image because the host is bright)
      AT2023adya  z=5.274      -> ~15 sigma (reproduces the published dimming)
    """
    if "raw_njy" not in lc:
        return lc
    lc = lc.copy()
    r = lc["raw_njy"].to_numpy(float)
    e = lc["raw_err_njy"].to_numpy(float)
    seasons = (lc["season"].to_numpy() if "season" in lc
               else (lc["expstart"] // bin_days).astype(int).to_numpy())
    ok = np.isfinite(r) & np.isfinite(e) & (e > 0)
    if ok.sum() < 2:
        lc["raw_excess_snr"] = np.nan
        return lc
    season_stats = {}
    for s_ in np.unique(seasons[ok]):
        m = ok & (seasons == s_)
        if m.sum() == 0:
            continue
        w = 1.0 / e[m] ** 2
        season_stats[s_] = dict(flux=float(np.sum(r[m] * w) / np.sum(w)),
                                err=float(np.median(e[m])),
                                scatter=float(np.std(r[m])) if m.sum() > 1 else 0.0,
                                n=int(m.sum()))
    if not season_stats:
        lc["raw_excess_snr"] = np.nan
        return lc
    quiet_key = min(season_stats, key=lambda k: season_stats[k]["flux"])
    q = season_stats[quiet_key]
    out = np.full(len(lc), np.nan)
    for i in range(len(lc)):
        if not ok[i]:
            continue
        sig = np.sqrt(e[i] ** 2 + q["err"] ** 2 + q["scatter"] ** 2)
        out[i] = (r[i] - q["flux"]) / sig
    lc["raw_excess_snr"] = out
    lc["quiet_flux_njy"] = q["flux"]
    lc["quiet_season"] = quiet_key
    return lc


def transient_statistics(lc):
    """Combined transient detection statistics for one host light curve."""
    lc = raw_excess_snr(lc)
    st = lc_stats(lc)
    ok = lc[np.isfinite(lc.get("raw_excess_snr", pd.Series(dtype=float)))]
    if len(ok):
        st["max_raw_excess_snr"] = float(np.nanmax(ok["raw_excess_snr"]))
        j = int(np.nanargmax(ok["raw_excess_snr"]))
        st["peak_expstart"] = float(ok["expstart"].iloc[j])
        st["peak_filter"] = str(ok["filter"].iloc[j]) if "filter" in ok else ""
        st["peak_amp_njy"] = float(ok["raw_njy"].iloc[j])
        st["mono_snr_at_peak"] = float(ok["mono_snr"].iloc[j]) if "mono_snr" in ok else np.nan
        st["dipole_ratio_at_peak"] = float(ok["dipole_ratio"].iloc[j]) if "dipole_ratio" in ok else np.nan
    st["detected"] = bool(
        st.get("max_raw_excess_snr", -np.inf) >= 5.0
        and (st.get("n_snr3", 0) >= 1))
    return st
