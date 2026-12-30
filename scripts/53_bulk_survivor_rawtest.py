"""Bulk, vectorised season-split raw-photometry test for ALL blind survivors.

The blind tiled searches rank peaks by difference-image S/N, which is dominated
by subtraction residuals at bright foreground sources.  A genuine ~5-12 sigma
high-z transient can sit far down that ranking, so *every* filtered peak must be
tested with the raw-photometry excess statistic (the same statistic that
blindly recovered AT 2023adsy at 12.5 sigma, AT 2023adsv at 14.1 sigma and
AT 2023adya at 5.4 sigma).

For each epoch the mosaic is opened once and aperture photometry is evaluated at
*all* positions simultaneously with fancy indexing, so ~5 600 positions x ~56
epochs takes minutes rather than hours.

Output: one row per position with the maximum season-split raw excess
significance, the quiescent level, the peak flux and its epoch.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import blind, config, img  # noqa: E402

AP_R = 3.0
ANN = (6.0, 11.0)
HALF = 15


def epoch_table(ra, dec, filt, min_exptime=800.0, box_arcmin=3.0, log=print):
    """Cached mosaics for a field (downloads once, memmap afterwards)."""
    epochs, ep = blind._cache_mosaics(ra, dec, filt, max_epochs=0,
                                      min_exptime=min_exptime,
                                      epoch_bin_days=0, box_arcmin=box_arcmin,
                                      log=log)
    for e in epochs:
        e["sci"] = np.load(e["sci_npy"], mmap_mode="r")
        e["wht"] = np.load(e["wht_npy"], mmap_mode="r")
    return epochs


def _offsets():
    dy, dx = np.mgrid[-HALF:HALF + 1, -HALF:HALF + 1]
    rr = np.hypot(dx, dy)
    ap = rr <= AP_R
    an = (rr >= ANN[0]) & (rr <= ANN[1])
    return dy, dx, ap, an


def vectorised_photometry(epochs, ras, decs, chunk=400, log=print):
    """Aperture photometry at all positions in all epochs (N_epoch, N_pos)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    dy, dx, ap, an = _offsets()
    npos = len(ras)
    n_ep = len(epochs)
    flux = np.full((n_ep, npos), np.nan)
    eflux = np.full((n_ep, npos), np.nan)
    sc = SkyCoord(ras * u.deg, decs * u.deg)
    for k, e in enumerate(epochs):
        wht = e["wht"]
        ny, nx = wht.shape
        try:
            px, py = e["wcs"].world_to_pixel(sc)
        except Exception:
            continue
        px = np.asarray(px, float)
        py = np.asarray(py, float)
        inside = ((px > HALF) & (px < nx - HALF) & (py > HALF) & (py < ny - HALF))
        for start in range(0, npos, chunk):
            sl = slice(start, min(start + chunk, npos))
            m = inside[sl]
            if not np.any(m):
                continue
            iy = np.round(py[sl]).astype(int)
            ix = np.round(px[sl]).astype(int)
            yy = iy[:, None, None] + dy[None, :, :]
            xx = ix[:, None, None] + dx[None, :, :]
            np.clip(yy, 0, ny - 1, out=yy)
            np.clip(xx, 0, nx - 1, out=xx)
            s = np.asarray(e["sci"][yy, xx], dtype=float)
            w = np.asarray(wht[yy, xx], dtype=float)
            good = np.isfinite(s) & (w > 0) & m[:, None, None]
            s = np.where(good, s, 0.0)
            w = np.where(good, w, 0.0)
            n_ap = np.sum(ap[None, :, :] & good, axis=(1, 2))
            n_an = np.sum(an[None, :, :] & good, axis=(1, 2))
            ap_sum = np.sum(np.where(ap[None, :, :], s, 0.0), axis=(1, 2))
            an_vals = np.where(an[None, :, :], s, np.nan)
            with np.errstate(all="ignore"):
                bkg = np.nanmedian(an_vals, axis=(1, 2))
                sig = 1.4826 * np.nanmedian(np.abs(an_vals - bkg[:, None, None]),
                                            axis=(1, 2))
            f = ap_sum - np.nan_to_num(bkg) * n_ap
            var = np.where(ap[None, :, :], 1.0 / np.maximum(w, 1e-30), 0.0)
            var_ap = np.sum(var, axis=(1, 2))
            err = np.sqrt(np.maximum(var_ap, 1e-30) + (n_ap * np.nan_to_num(sig)) ** 2)
            ok = (n_ap > 10) & (n_an > 30) & np.isfinite(f) & np.isfinite(err) & (err > 0)
            flux[k, start:start + len(m)][m & ok] = f[m & ok] * 10.0
            eflux[k, start:start + len(m)][m & ok] = err[m & ok] * 10.0
        if k % 10 == 0:
            log(f"   epoch {k+1}/{n_ep} {str(e['assoc'])[:48]}")
    return flux, eflux


def season_excess(flux, eflux, expstarts, bin_days=365):
    """Faintest-season quiescent level and per-epoch excess significance."""
    seasons = np.array([int(t // bin_days) for t in expstarts])
    n_ep, npos = flux.shape
    out = dict(max_excess=np.full(npos, np.nan),
               quiet=np.full(npos, np.nan),
               peak=np.full(npos, np.nan),
               peak_epoch=np.full(npos, np.nan),
               n_epochs=np.zeros(npos, int))
    for j in range(npos):
        f = flux[:, j]
        e = eflux[:, j]
        ok = np.isfinite(f) & np.isfinite(e) & (e > 0)
        out["n_epochs"][j] = int(ok.sum())
        if ok.sum() < 2:
            continue
        season_stats = {}
        for s in np.unique(seasons[ok]):
            m = ok & (seasons == s)
            if not m.any():
                continue
            w = 1.0 / e[m] ** 2
            season_stats[s] = (float(np.sum(f[m] * w) / np.sum(w)),
                               float(np.median(e[m])),
                               float(np.std(f[m])) if m.sum() > 1 else 0.0)
        if not season_stats:
            continue
        qk = min(season_stats, key=lambda k: season_stats[k][0])
        qf, qe, qs = season_stats[qk]
        sig = np.sqrt(e ** 2 + qe ** 2 + qs ** 2)
        exc = np.where(ok, (f - qf) / sig, np.nan)
        jmax = int(np.nanargmax(exc))
        out["max_excess"][j] = float(exc[jmax])
        out["quiet"][j] = qf
        out["peak"][j] = float(f[jmax])
        out["peak_epoch"][j] = float(expstarts[jmax])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--field", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--survivors", required=True)
    ap.add_argument("--min-exptime", type=float, default=800.0)
    ap.add_argument("--box-arcmin", type=float, default=3.0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    surv = pd.read_csv(args.survivors)
    print(f"[{args.field}] {len(surv)} survivors to test")
    epochs = epoch_table(args.ra, args.dec, args.filter,
                         min_exptime=args.min_exptime,
                         box_arcmin=args.box_arcmin)
    print(f"[{args.field}] {len(epochs)} epochs cached")
    if len(epochs) < 2:
        print("not enough epochs")
        return
    flux, eflux = vectorised_photometry(epochs, surv.ra.to_numpy(), surv.dec.to_numpy())
    expstarts = np.array([e["expstart"] for e in epochs])
    st = season_excess(flux, eflux, expstarts)
    out = surv.copy()
    for k, v in st.items():
        out[k] = v
    out = out.sort_values("max_excess", ascending=False)
    out.to_csv(args.out, index=False)
    n45 = int((out.max_excess >= 4.5).sum())
    print(f"\n{len(out)} positions tested; {n45} with raw excess >= 4.5 sigma")
    cols = [c for c in ["ra", "dec", "max_excess", "quiet", "peak", "n_epochs",
                        "max_local_snr", "max_mono_snr", "min_dipole_ratio",
                        "ref_peak_snr", "peak_epoch"] if c in out.columns]
    print(out.head(15)[cols].to_string(index=False))


if __name__ == "__main__":
    main()
