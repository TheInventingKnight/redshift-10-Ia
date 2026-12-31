"""MIRI imaging multi-epoch differencing (DJA does not process MIRI at all).

Level-3 ``_i2d`` products are downloaded from MAST, cut out around a target
position on the native 0.11"/pix grid, and differenced with the same
PSF-matching engine used for NIRCam (with a broader kernel basis appropriate to
the MIRI PSF).
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, dja, hosts, img  # noqa: E402

MIRI_CACHE = os.path.join(config.CACHE, "miri")


def query_epochs(target_name=None, ra=None, dec=None, filt="F770W", arcmin=None,
                 calib_level=3, radius_deg=0.15):
    """Public MIRI imaging observations for a sky position or a target name.

    A sky-position query is preferred whenever ``ra``/``dec`` are given: field
    names ("UDS-1-2", "NEXUS-Center") are not MAST target names, so a
    name-only query silently returns nothing.
    """
    from astroquery.mast import Observations
    kw = dict(obs_collection="JWST", instrument_name="MIRI/IMAGE",
              dataRights="PUBLIC", calib_level=calib_level)
    if ra is not None and dec is not None:
        kw["coordinates"] = f"{ra} {dec}"
        kw["radius"] = f"{arcmin or radius_deg} deg"
    elif target_name:
        kw["target_name"] = target_name
    o = Observations.query_criteria(**kw)
    if len(o) == 0:
        return pd.DataFrame()
    d = o.to_pandas()
    d = d[d["filters"].astype(str).str.contains(filt.replace("-CLEAR", ""), na=False)]
    if d.empty:
        return d
    d = d.sort_values("t_min").reset_index(drop=True)
    return d[["obsid", "obs_id", "target_name", "t_min", "t_max", "t_exptime",
              "s_ra", "s_dec", "filters", "proposal_id"]]


def product_urls(obsid, filt, max_mb=1800.0, log=print):
    """Preferred level-3 i2d products for one observation."""
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    if len(o) == 0:
        return []
    pl = Observations.get_product_list(o)
    if len(pl) == 0:
        return []
    out = []
    for row in pl:
        fn = str(row["productFilename"])
        if not fn.endswith("_i2d.fits"):
            continue
        # NOTE: per-exposure MIRI _i2d filenames carry no filter string; the
        # observation metadata already guarantees the filter, so do not require
        # it in the filename (that check silently dropped whole epochs).
        _ = filt
        if float(row["size"]) / 1e6 > max_mb:
            continue
        out.append(dict(filename=fn, size_mb=float(row["size"]) / 1e6,
                        dataURI=str(row["dataURI"])))
    # prefer the combined per-observation mosaic over per-exposure cutouts
    out.sort(key=lambda r: ("-o" not in r["filename"], -r["size_mb"]))
    return out


def download(url_or_uri, dest):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    if url_or_uri.startswith("mast:"):
        url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + url_or_uri
        return dja.download(url, dest)
    return dja.download(url_or_uri, dest)


def read_i2d_cutout(path, ra, dec, size_arcsec=30.0):
    """SCI/ERR cutout on the native MIRI grid, with weight = 1/ERR^2."""
    from astropy.io import fits
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS
    import astropy.units as u
    # memmap keeps a 1.7 GB combined mosaic out of RAM: Cutout2D only touches
    # the slice it needs
    with fits.open(path, memmap=True) as h:
        sci = None
        err = None
        hdr = None
        for hdu in h:
            nm = (hdu.header.get("EXTNAME") or "").upper()
            if nm == "SCI" and hdu.data is not None:
                sci = np.asarray(hdu.data, dtype=np.float32)
                hdr = hdu.header.copy()
            elif nm in ("ERR", "ERROR") and hdu.data is not None:
                err = np.asarray(hdu.data, dtype=np.float32)
        if sci is None:
            sci = np.asarray(h[0].data, dtype=np.float32)
            hdr = h[0].header.copy()
    if hdr is None:
        return None
    wcs = WCS(hdr, naxis=2)
    pos = SkyCoord(ra * u.deg, dec * u.deg)
    try:
        cs = Cutout2D(sci, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                      fill_value=np.nan)
    except Exception:
        return None
    if err is not None:
        try:
            ce = Cutout2D(err, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                          fill_value=np.nan)
            wht = 1.0 / np.maximum(ce.data, 1e-6) ** 2
        except Exception:
            wht = np.where(np.isfinite(cs.data), 1.0, 0.0).astype(np.float32)
    else:
        wht = np.where(np.isfinite(cs.data), 1.0, 0.0).astype(np.float32)
    wht = np.where(np.isfinite(cs.data), wht, 0.0).astype(np.float32)
    return dict(sci=np.asarray(cs.data, np.float32), wht=wht,
                pixscale=float(np.abs(hdr.get("CD1_1", 0.0)) * 3600))


def miri_lightcurve(target_name, ra, dec, filt="F770W", size_arcsec=25.0,
                    max_epochs=6, log=print):
    """Download all MIRI epochs for a target and run the difference pipeline."""
    ep = query_epochs(target_name=target_name, ra=ra, dec=dec, filt=filt)
    if ep.empty:
        log(f"[miri {target_name}/{filt}] no public epochs")
        return pd.DataFrame()
    if max_epochs and len(ep) > max_epochs:
        ep = ep.sort_values("t_exptime", ascending=False).head(max_epochs).sort_values("t_min")
    stamps = []
    for k, r in ep.reset_index(drop=True).iterrows():
        prods = product_urls(r["obsid"], filt, max_mb=1800.0, log=log)
        cut, best = None, None
        for cand in prods[:45]:
            dest = os.path.join(MIRI_CACHE, cand["filename"])
            try:
                download(cand["dataURI"], dest)
            except Exception as exc:
                log(f"  !! {cand['filename']}: {exc}")
                continue
            c = read_i2d_cutout(dest, ra, dec, size_arcsec=size_arcsec)
            try:
                os.remove(dest)
            except OSError:
                pass
            if c is not None and np.nanmean(c["wht"] > 0) >= 0.5:
                cut, best = c, cand
                break
        if cut is None:
            log(f"  skip obsid {r['obsid']} (no covering product)")
            continue
        stamps.append(dict(assoc=best["filename"], expstart=float(r["t_min"]),
                           exptime=float(r["t_exptime"]), sci=cut["sci"],
                           wht=cut["wht"], pixscale=cut["pixscale"]))
        log(f"  loaded {best['filename']} {r['t_min']:.0f} ({best['size_mb']:.0f} MB)")
    if len(stamps) < 2:
        log(f"[miri {target_name}/{filt}] <2 usable epochs")
        return pd.DataFrame()
    ref, ref_wht = hosts.make_reference(
        [dict(sci=s["sci"], wht=s["wht"], exptime=s["exptime"],
              expstart=s["expstart"], assoc=s["assoc"]) for s in stamps])
    rows = []
    ny, nx = ref.shape
    x, y = (nx - 1) / 2.0, (ny - 1) / 2.0
    for s in stamps:
        try:
            diff, var, kern, psf = hosts.subtract_epoch(
                ref, ref_wht, s["sci"], s["wht"], ksize=21,
                psf_fwhm_px=3.0)
        except Exception as exc:
            log(f"  !! subtract {s['assoc']}: {exc}")
            continue
        scale = img.variance_scale(diff, var)
        snr, amp = img.matched_filter(diff, var * scale, psf)
        md = img.monopole_dipole_fit(diff, var * scale, psf, x, y)
        lim = img.flux_limit_map(var * scale, psf, 5.0)
        rows.append(dict(target=target_name, filter=filt, expstart=s["expstart"],
                         exptime=s["exptime"], assoc=s["assoc"],
                         snr=float(snr[int(y), int(x)]), amp_njy=float(amp[int(y), int(x)] * 10),
                         mono_snr=md["mono_snr"], dipole_ratio=md["dipole_ratio"],
                         var_scale=scale,
                         lim5_njy=float(np.nanmedian(lim) * 10),
                         lim5_mag=float(img.njy_to_ab(np.nanmedian(lim) * 10))))
    return pd.DataFrame(rows)


def miri_blind(target_name, ra, dec, filt="F770W", size_arcsec=40.0,
               max_epochs=6, thresh=5.0, log=print):
    """Blind difference search inside a MIRI cutout; returns per-epoch detections."""
    ep = query_epochs(target_name=target_name, ra=ra, dec=dec, filt=filt)
    if ep.empty:
        log(f"[miri {target_name}/{filt}] no public epochs")
        return pd.DataFrame()
    if max_epochs and len(ep) > max_epochs:
        ep = ep.sort_values("t_exptime", ascending=False).head(max_epochs).sort_values("t_min")
    stamps = []
    for r in ep.reset_index(drop=True).itertuples():
        prods = product_urls(r.obsid, filt, max_mb=1800.0, log=lambda *a: None)
        cut, best = None, None
        for cand in prods[:45]:
            dest = os.path.join(MIRI_CACHE, cand["filename"])
            try:
                download(cand["dataURI"], dest)
            except Exception as exc:
                continue
            c = read_i2d_cutout(dest, ra, dec, size_arcsec=size_arcsec)
            try:
                os.remove(dest)
            except OSError:
                pass
            if c is not None and np.nanmean(c["wht"] > 0) >= 0.5:
                cut, best = c, cand
                break
        if cut is None:
            continue
        stamps.append(dict(assoc=best["filename"], expstart=float(r.t_min),
                           exptime=float(r.t_exptime), sci=cut["sci"], wht=cut["wht"]))
    if len(stamps) < 2:
        return pd.DataFrame()
    rows = []
    for i, s in enumerate(stamps):
        others = [o for j, o in enumerate(stamps) if j != i]
        ref, ref_wht = hosts.make_reference(
            [dict(sci=o["sci"], wht=o["wht"], exptime=o["exptime"],
                  expstart=o["expstart"], assoc=o["assoc"]) for o in others])
        try:
            diff, var, kern, psf = hosts.subtract_epoch(ref, ref_wht, s["sci"], s["wht"],
                                                        ksize=21, psf_fwhm_px=3.0)
        except Exception:
            continue
        scale = img.variance_scale(diff, var)
        snr, amp = img.matched_filter(diff, var * scale, psf)
        dets = img.detect_sources(snr, amp, thresh=thresh, fwhm_px=3.0)
        ny, nx = snr.shape
        for d in dets:
            if not (10 < d["x"] < nx - 10 and 10 < d["y"] < ny - 10):
                continue
            md = img.monopole_dipole_fit(diff, var * scale, psf, d["x"], d["y"], half=10)
            rows.append(dict(target=target_name, filter=filt, assoc=s["assoc"],
                             expstart=s["expstart"], x=d["x"], y=d["y"], snr=d["snr"],
                             amp_njy=d["flux"] * 10.0, mono_snr=md["mono_snr"],
                             dipole_ratio=md["dipole_ratio"], var_scale=scale))
    return pd.DataFrame(rows)
