"""Blind full-frame difference search (Tracks 2/3/4).

Given a sky position, filter and region of interest, every public per-epoch DJA
mosaic covering that region is fetched, a common-grid stamp is extracted, a deep
reference stack is built and each epoch is PSF-match-subtracted from it.  Sources
are then detected on the matched-filter S/N maps and merged across epochs into
multi-epoch candidates.

No transient list, no prior, no redshift assumption enters: candidates are pure
pixel detections that later go through the subtype gauntlet.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja, hosts, img  # noqa: E402

NIJY = 10.0


def fetch_roi(ra, dec, filt, roi_arcsec=75.0, min_exptime=500.0, max_epochs=15,
              round_epoch=30, box_arcmin=3.0, log=print, tag="", epoch_bin_days=180):
    """Download epochs and return a list of common-grid ROI stamps.

    Epochs are grouped into `epoch_bin_days` bins and the deepest epoch in each
    bin is kept, so the resulting series spans the full multi-year baseline
    instead of a single week of deep exposures (which is what a transient search
    actually needs at (1+z) ~ 11).
    """
    ep = dja.get_epochs(ra, dec, filters=[filt], box_arcmin=box_arcmin,
                        round_epoch=round_epoch, min_exptime=min_exptime, verbose=False)
    if ep.empty:
        log(f"[blind] no epochs at ({ra},{dec}) {filt}")
        return [], pd.DataFrame()
    if epoch_bin_days and len(ep) > 1:
        ep = ep.copy()
        ep["bin"] = (ep["expstart"] // epoch_bin_days).astype(int)
        ep = (ep.sort_values("exptime", ascending=False)
                .drop_duplicates(subset=["bin"]))
    if max_epochs and len(ep) > max_epochs:
        ep = ep.sort_values("exptime", ascending=False).head(max_epochs)
    ep = ep.sort_values("expstart").reset_index(drop=True)
    log(f"[blind{tag}] {len(ep)} epochs, roi {roi_arcsec}\" {filt}")

    out = []
    for k, (_, e) in enumerate(ep.iterrows()):
        url = e["file"]
        sci_path = os.path.join(config.MOSAIC, os.path.basename(url))
        wht_path = sci_path.replace("_sci.fits.gz", "_wht.fits.gz")
        try:
            dja.download(url, sci_path)
            try:
                dja.download(url.replace("_sci.fits.gz", "_wht.fits.gz"), wht_path)
            except Exception:
                pass
        except Exception as exc:
            log(f"  !! {e['assoc_name']}: {exc}")
            continue
        sci, hdr = dja._read_fits_any(sci_path)
        wht = (dja._read_fits_any(wht_path)[0] if os.path.exists(wht_path)
               else np.where(np.isfinite(sci), 1.0, 0.0).astype(np.float32))
        from astropy.nddata import Cutout2D
        from astropy.coordinates import SkyCoord
        from astropy.wcs import WCS
        import astropy.units as u
        wcs = WCS(hdr, naxis=2)
        try:
            cs = Cutout2D(sci, SkyCoord(ra * u.deg, dec * u.deg), roi_arcsec * u.arcsec,
                          wcs=wcs, mode="partial", fill_value=np.nan)
            cw = Cutout2D(wht, SkyCoord(ra * u.deg, dec * u.deg), roi_arcsec * u.arcsec,
                          wcs=wcs, mode="partial", fill_value=0.0)
        except Exception:
            continue
        ny_, nx_ = cw.data.shape
        core = cw.data[int(ny_ * 0.25):int(ny_ * 0.75), int(nx_ * 0.25):int(nx_ * 0.75)]
        if np.nanmean(cw.data > 0) < 0.35 or np.nanmean(core > 0) < 0.8:
            continue
        cache = os.path.join(config.CUTOUT, "blind",
                             f"{str(e['assoc_name']).replace('/', '_')}_{ra:.4f}{dec:+.4f}_{roi_arcsec:.0f}.npz")
        os.makedirs(os.path.dirname(cache), exist_ok=True)
        np.savez_compressed(cache, sci=cs.data.astype(np.float32),
                            wht=cw.data.astype(np.float32),
                            expstart=float(e["expstart"]), exptime=float(e["exptime"]),
                            assoc=str(e["assoc_name"]))
        out.append(dict(assoc=str(e["assoc_name"]), expstart=float(e["expstart"]),
                        exptime=float(e["exptime"]), sci=cs.data.astype(np.float32),
                        wht=cw.data.astype(np.float32), wcs=cs.wcs))
        for f in (sci_path, wht_path):
            try:
                os.remove(f)
            except OSError:
                pass
        del sci, wht
        if k % 5 == 0:
            log(f"   epoch {k+1}/{len(ep)}")
    dja.prune_cache()
    return out, ep


def subtract_all(stamps, log=print):
    """Difference each epoch against a clipped stack of all epochs."""
    lcs = [dict(sci=s["sci"], wht=s["wht"], exptime=s["exptime"], expstart=s["expstart"],
                assoc=s["assoc"]) for s in stamps]
    ref, ref_wht = hosts.make_reference(lcs)
    results = []
    for k, l in enumerate(lcs):
        diff, var, kern, psf = hosts.subtract_epoch(ref, ref_wht, l["sci"], l["wht"])
        scale = img.variance_scale(diff, var)
        snr, amp = img.matched_filter(diff, var * scale, psf)
        results.append(dict(assoc=l["assoc"], expstart=l["expstart"], exptime=l["exptime"],
                            diff=diff, snr=snr, amp=amp, psf=psf, var_scale=scale))
        if k % 5 == 0:
            log(f"   subtracted {k+1}/{len(lcs)} (var scale {scale:.2f})")
    return results, ref, ref_wht


def detect_all(results, thresh=5.0, fwhm_px=2.0, edge=6):
    """Detections per epoch, then merged multi-epoch candidate table."""
    from scipy.spatial import cKDTree
    per_epoch = []
    for r in results:
        dets = img.detect_sources(r["snr"], r["amp"], thresh=thresh, fwhm_px=fwhm_px)
        ny, nx = r["snr"].shape
        for d in dets:
            if d["x"] < edge or d["y"] < edge or d["x"] > nx - edge or d["y"] > ny - edge:
                continue
            d.update(assoc=r["assoc"], expstart=r["expstart"], exptime=r["exptime"])
            per_epoch.append(d)
    if not per_epoch:
        return pd.DataFrame(), pd.DataFrame()
    pe = pd.DataFrame(per_epoch)
    xy = pe[["x", "y"]].to_numpy()
    tree = cKDTree(xy)
    groups, used = [], set()
    for i in range(len(xy)):
        if i in used:
            continue
        idx = [j for j in tree.query_ball_point(xy[i], r=2.0) if j not in used]
        for j in idx:
            used.add(j)
        groups.append(idx)
    rows = []
    for g in groups:
        sub = pe.iloc[g]
        # keep the highest-SNR detection per epoch in a group
        sub = sub.sort_values("snr", ascending=False).drop_duplicates(subset=["assoc"])
        rows.append(dict(
            x=float(np.mean(sub.x)), y=float(np.mean(sub.y)),
            n_epochs=len(sub), max_snr=float(sub.snr.max()),
            expstart_max=float(sub.expstart.max()), expstart_min=float(sub.expstart.min()),
            snr_list=";".join(f"{a:.1f}@{t:.0f}" for a, t in zip(sub.snr, sub.expstart)),
            exptime_sum=float(sub.exptime.sum()),
        ))
    cand = pd.DataFrame(rows).sort_values("max_snr", ascending=False).reset_index(drop=True)
    return cand, pe


def vet_candidates(cand, results, ref, ref_wht, sharp_min=0.3, sharp_max=1.2):
    """Per-candidate vetting on the individual difference images."""
    from photutils.detection import DAOStarFinder
    ref_std = img.mad_sigma(ref[np.isfinite(ref)])
    out = []
    for i, c in cand.iterrows():
        x, y = c.x, c.y
        rec = dict(c)
        # reference (stacked) flux at the position -> possible host / static star
        yy, xx = int(round(y)), int(round(x))
        r_ap = 3
        ny, nx = ref.shape
        y0, y1 = max(0, yy - r_ap), min(ny, yy + r_ap + 1)
        x0, x1 = max(0, xx - r_ap), min(nx, xx + r_ap + 1)
        rec["ref_peak_snr"] = float(np.nanmax(ref[y0:y1, x0:x1]) / ref_std) if ref_std > 0 else np.nan
        rec["on_bright_source"] = bool(rec["ref_peak_snr"] > 20.0)
        # sharpness on the highest-SNR epoch difference image
        k = int(np.argmax([r["snr"][yy, xx] if 0 <= yy < r["snr"].shape[0] else -99
                           for r in results]))
        r = results[k]
        d = r["diff"][y0:y1, x0:x1]
        if d.size == 0:
            continue
        rec["best_epoch"] = r["assoc"]
        rec["best_expstart"] = r["expstart"]
        rec["sharpness"] = _sharpness(r["diff"], x, y)
        negative = _negative_lobe(r["diff"], x, y)
        rec["neg_lobe_ratio"] = negative
        out.append(rec)
    return pd.DataFrame(out)


def _sharpness(diff, x, y, r=2):
    yy, xx = int(round(y)), int(round(x))
    ny, nx = diff.shape
    y0, y1 = max(0, yy - r), min(ny, yy + r + 1)
    x0, x1 = max(0, xx - r), min(nx, xx + r + 1)
    sub = np.nan_to_num(diff[y0:y1, x0:x1])
    if sub.size == 0:
        return np.nan
    peak = sub.max()
    return float(peak / max(np.abs(sub).sum(), 1e-12))


def _negative_lobe(diff, x, y, r_in=3.0, r_out=6.0):
    """Ratio of |negative| to positive flux in an annulus (dipole / CR indicator)."""
    yy, xx = np.mgrid[0:diff.shape[0], 0:diff.shape[1]]
    rr = np.hypot(xx - x, yy - y)
    inner = (rr <= r_in) & np.isfinite(diff)
    outer = (rr > r_in) & (rr <= r_out) & np.isfinite(diff)
    if inner.sum() == 0 or outer.sum() == 0:
        return np.nan
    pos = np.nansum(diff[inner][diff[inner] > 0])
    neg = np.abs(np.nansum(diff[inner][diff[inner] < 0]))
    return float(neg / max(pos, 1e-12))


# --------------------------------------------------------------------------- #
# Tiled full-mosaic blind search (wide-baseline, season-split references)
# --------------------------------------------------------------------------- #

def _cache_mosaics(ra, dec, filt, max_epochs=8, min_exptime=800.0,
                   epoch_bin_days=365, box_arcmin=3.0, log=print):
    """Download selected epoch mosaics once and cache them as .npy memmaps."""
    import json
    from astropy.wcs import WCS

    ep = dja.get_epochs(ra, dec, filters=[filt], box_arcmin=box_arcmin,
                        round_epoch=30, min_exptime=min_exptime, verbose=False)
    if ep.empty:
        return [], pd.DataFrame()
    if epoch_bin_days and len(ep) > 1:
        ep = ep.copy()
        ep["bin"] = (ep["expstart"] // epoch_bin_days).astype(int)
        ep = ep.sort_values("exptime", ascending=False).drop_duplicates(subset=["bin"])
    if max_epochs and len(ep) > max_epochs:
        ep = ep.sort_values("exptime", ascending=False).head(max_epochs)
    ep = ep.sort_values("expstart").reset_index(drop=True)

    cdir = os.path.join(config.CACHE, "mosaic_npy")
    os.makedirs(cdir, exist_ok=True)
    out = []
    for k, (_, e) in enumerate(ep.iterrows()):
        tag = str(e["assoc_name"]).replace("/", "_")
        sci_npy = os.path.join(cdir, tag + "_sci.npy")
        wht_npy = os.path.join(cdir, tag + "_wht.npy")
        hdr_json = os.path.join(cdir, tag + "_hdr.fits")
        if not (os.path.exists(sci_npy) and os.path.exists(wht_npy) and os.path.exists(hdr_json)):
            url = e["file"]
            sci_path = os.path.join(config.MOSAIC, os.path.basename(url))
            wht_path = sci_path.replace("_sci.fits.gz", "_wht.fits.gz")
            try:
                dja.download(url, sci_path)
                try:
                    dja.download(url.replace("_sci.fits.gz", "_wht.fits.gz"), wht_path)
                except Exception:
                    pass
            except Exception as exc:
                log(f"  !! download {tag}: {exc}")
                continue
            sci, hdr = dja._read_fits_any(sci_path)
            wht = (dja._read_fits_any(wht_path)[0] if os.path.exists(wht_path)
                   else np.where(np.isfinite(sci), 1.0, 0.0).astype(np.float32))
            np.save(sci_npy, sci)
            np.save(wht_npy, wht)
            from astropy.io import fits as _fits
            _fits.PrimaryHDU(header=hdr).writeto(hdr_json, overwrite=True)
            for f in (sci_path, wht_path):
                try:
                    os.remove(f)
                except OSError:
                    pass
            del sci, wht
            dja.prune_cache()
        from astropy.io import fits as _fits
        wcs = WCS(_fits.getheader(hdr_json), naxis=2)
        out.append(dict(assoc=tag, expstart=float(e["expstart"]), exptime=float(e["exptime"]),
                        sci_npy=sci_npy, wht_npy=wht_npy, wcs=wcs))
        log(f"   cached {k+1}/{len(ep)} {tag[:52]} {e['exptime']:.0f}s")
    return out, ep


def _footprint_union(epochs, ra, dec):
    """Union sky bounding box (deg) of all valid pixels, in a local frame."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    center = SkyCoord(ra * u.deg, dec * u.deg)
    lo0 = la0 = np.inf
    lo1 = la1 = -np.inf
    for e in epochs:
        wht = np.load(e["wht_npy"], mmap_mode="r")
        ny, nx = wht.shape
        sub = np.asarray(wht[::32, ::32])
        ys, xs = np.where(sub > 0)
        if len(ys) < 10:
            continue
        ys = ys * 32
        xs = xs * 32
        w = e["wcs"].pixel_to_world(np.array([xs.min(), xs.max(), xs.min(), xs.max()], float),
                                    np.array([ys.min(), ys.min(), ys.max(), ys.max()], float))
        d = w.transform_to(center.skyoffset_frame())
        lo0 = min(lo0, np.min(d.lon.deg)); lo1 = max(lo1, np.max(d.lon.deg))
        la0 = min(la0, np.min(d.lat.deg)); la1 = max(la1, np.max(d.lat.deg))
    if not np.isfinite(lo0):
        return None
    return lo0, lo1, la0, la1, center


def tiled_blind(name, ra, dec, filt, tile_arcsec=25.0, max_epochs=8,
                min_exptime=800.0, epoch_bin_days=365, season_bin_days=365,
                thresh=5.0, min_dt_days=60.0, max_tiles=None, log=print,
                max_epochs_per_tile=8):
    """Wide-baseline blind difference search over the full mosaic footprint.

    Every tile is differenced using only the epochs that actually cover it, with
    the reference stack built from *other seasons* so that a transient lasting
    ~(1+z) x weeks is never subtracted against itself.
    """
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.nddata import Cutout2D

    epochs, ep = _cache_mosaics(ra, dec, filt, max_epochs=max_epochs,
                                min_exptime=min_exptime,
                                epoch_bin_days=epoch_bin_days, log=log)
    if len(epochs) < 2:
        log("[tiled] not enough epochs")
        return pd.DataFrame(), pd.DataFrame()
    fp = _footprint_union(epochs, ra, dec)
    if fp is None:
        return pd.DataFrame(), pd.DataFrame()
    lo0, lo1, la0, la1, center = fp
    nx = max(int((lo1 - lo0) * 3600 / tile_arcsec), 1)
    ny = max(int((la1 - la0) * 3600 / tile_arcsec), 1)
    tiles = []
    for iy in range(ny):
        for ix in range(nx):
            c = SkyCoord(lon=(lo0 + (ix + 0.5) * tile_arcsec / 3600) * u.deg,
                         lat=(la0 + (iy + 0.5) * tile_arcsec / 3600) * u.deg,
                         frame=center.skyoffset_frame()).transform_to("icrs")
            tiles.append((c.ra.deg, c.dec.deg))
    log(f"[tiled {name}] {len(epochs)} epochs, {len(tiles)} tiles of {tile_arcsec:.0f}\" "
        f"covering {(lo1-lo0)*60:.1f} x {(la1-la0)*60:.1f} arcmin")

    # pre-select tiles that at least two epochs actually cover, and rank them by
    # the number of covering epochs (so --max-tiles keeps the best tiles)
    usable = []
    for it, (tra, tdec) in enumerate(tiles):
        pos = SkyCoord(tra * u.deg, tdec * u.deg)
        cov = []
        for e in epochs:
            wht = np.load(e["wht_npy"], mmap_mode="r")
            try:
                px, py = e["wcs"].world_to_pixel(pos)
            except Exception:
                continue
            if not (0 <= px < wht.shape[1] and 0 <= py < wht.shape[0]):
                continue
            if float(np.nanmax(np.asarray(wht[max(0, int(py) - 2):int(py) + 3,
                                            max(0, int(px) - 2):int(px) + 3]))) > 0:
                cov.append(e)
        if len(cov) >= 2:
            t = np.array([c["expstart"] for c in cov])
            if t.max() - t.min() >= min_dt_days:
                usable.append((len(cov), it, tra, tdec))
    usable.sort(reverse=True)
    if max_tiles:
        usable = usable[:max_tiles]
    log(f"[tiled {name}] {len(usable)} usable tiles "
        f"({usable[0][0] if usable else 0} epochs at best)")

    det_rows = []
    for ncov, it, tra, tdec in usable:
        pos = SkyCoord(tra * u.deg, tdec * u.deg)
        stamps = []
        for e in epochs:
            wht = np.load(e["wht_npy"], mmap_mode="r")
            try:
                px, py = e["wcs"].world_to_pixel(pos)
            except Exception:
                continue
            if not (0 <= px < wht.shape[1] and 0 <= py < wht.shape[0]):
                continue
            if float(np.nanmax(np.asarray(wht[max(0, int(py) - 2):int(py) + 3,
                                            max(0, int(px) - 2):int(px) + 3]))) <= 0:
                continue
            sci = np.load(e["sci_npy"], mmap_mode="r")
            try:
                cs = Cutout2D(np.asarray(sci), pos, tile_arcsec * u.arcsec, wcs=e["wcs"],
                              mode="partial", fill_value=np.nan)
                cw = Cutout2D(np.asarray(wht), pos, tile_arcsec * u.arcsec, wcs=e["wcs"],
                              mode="partial", fill_value=0.0)
            except Exception:
                continue
            if np.nanmean(cw.data > 0) < 0.5:
                continue
            stamps.append(dict(assoc=e["assoc"], expstart=e["expstart"], exptime=e["exptime"],
                               sci=cs.data.astype(np.float32), wht=cw.data.astype(np.float32)))
        if len(stamps) < 2:
            continue
        if max_epochs_per_tile and len(stamps) > max_epochs_per_tile:
            # keep an even sampling of the baseline
            idx = np.linspace(0, len(stamps) - 1, max_epochs_per_tile).round().astype(int)
            stamps = [stamps[i] for i in sorted(set(idx))]
        seasons = sorted(set(int(s["expstart"] // season_bin_days) for s in stamps))
        for s in stamps:
            season = int(s["expstart"] // season_bin_days)
            if len(seasons) > 1:
                others = [o for o in stamps if int(o["expstart"] // season_bin_days) != season]
            else:
                others = [o for o in stamps if o["assoc"] != s["assoc"]]
            if len(others) < 1:
                continue
            ref2, refw2 = hosts.make_reference(
                [dict(sci=o["sci"], wht=o["wht"], exptime=o["exptime"],
                      expstart=o["expstart"], assoc=o["assoc"]) for o in others])
            try:
                diff, var, kern, psf = hosts.subtract_epoch(ref2, refw2, s["sci"], s["wht"])
            except Exception:
                continue
            scale = img.variance_scale(diff, var)
            snr, amp = img.matched_filter(diff, var * scale, psf)
            dets = img.detect_sources(snr, amp, thresh=thresh)
            nyx = snr.shape
            ref_std = img.mad_sigma(ref2[np.isfinite(ref2)])
            for d in dets:
                if not (8 < d["x"] < nyx[1] - 8 and 8 < d["y"] < nyx[0] - 8):
                    continue
                md = img.monopole_dipole_fit(diff, var * scale, psf, d["x"], d["y"])
                yy, xx = int(round(d["y"])), int(round(d["x"]))
                ref_peak = float(np.nanmax(ref2[max(0, yy - 3):yy + 4, max(0, xx - 3):xx + 4]))
                # local empirical noise: robust against unmodelled source residuals
                loc = diff[max(0, yy - 12):yy + 13, max(0, xx - 12):xx + 13]
                local_sigma = img.mad_sigma(loc)
                local_snr = (d["flux"] / local_sigma) if local_sigma > 0 else np.nan
                det_rows.append(dict(
                    tile=it, x=d["x"], y=d["y"], snr=d["snr"], amp_njy=d["flux"] * 10.0,
                    local_sigma=float(local_sigma), local_snr=float(local_snr),
                    assoc=s["assoc"], expstart=s["expstart"], exptime=s["exptime"],
                    season=season, mono_snr=md["mono_snr"], dipole_ratio=md["dipole_ratio"],
                    ref_peak_snr=(ref_peak / ref_std if ref_std > 0 else np.nan)))
    if not det_rows:
        log("[tiled] no detections")
        return pd.DataFrame(), pd.DataFrame()
    det = pd.DataFrame(det_rows)
    from scipy.spatial import cKDTree
    merged = []
    for tile, g in det.groupby("tile"):
        xy = g[["x", "y"]].to_numpy()
        tree = cKDTree(xy)
        used = set()
        for i in range(len(xy)):
            if i in used:
                continue
            idx = [j for j in tree.query_ball_point(xy[i], r=2.5) if j not in used]
            for j in idx:
                used.add(j)
            sub = g.iloc[idx].sort_values("snr", ascending=False).drop_duplicates(subset=["assoc"])
            merged.append(dict(tile=tile, x=float(sub.x.mean()), y=float(sub.y.mean()),
                               n_epochs=int(len(sub)), max_snr=float(sub.snr.max()),
                               max_local_snr=float(np.nanmax(sub.local_snr))
                               if "local_snr" in sub else np.nan,
                               max_mono_snr=float(np.nanmax(sub.mono_snr)),
                               min_dipole_ratio=float(np.nanmin(sub.dipole_ratio)),
                               ref_peak_snr=float(np.nanmedian(sub.ref_peak_snr)),
                               expstart_min=float(sub.expstart.min()),
                               expstart_max=float(sub.expstart.max()),
                               amp_max_njy=float(sub.amp_njy.max()),
                               snr_list=";".join(f"{r.snr:.1f}@{r.expstart:.0f}"
                                                 for r in sub.itertuples())))
    cand = pd.DataFrame(merged)
    pix = 0.04  # arcsec/px on the DJA grid
    half = tile_arcsec / pix / 2.0
    ras, decs = [], []
    for r in cand.itertuples():
        tra, tdec = tiles[int(r.tile)]
        c = SkyCoord(tra * u.deg, tdec * u.deg)
        w = c.spherical_offsets_by(-(r.x - half) * pix * u.arcsec,
                                   (r.y - half) * pix * u.arcsec)
        ras.append(w.ra.deg)
        decs.append(w.dec.deg)
    cand["ra"] = ras
    cand["dec"] = decs
    cand["field"] = name
    cand["filter"] = filt
    log(f"[tiled {name}] {len(det)} epoch detections -> {len(cand)} merged candidates")
    return cand, det
