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
