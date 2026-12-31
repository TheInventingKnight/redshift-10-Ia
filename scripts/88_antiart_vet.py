"""Mandatory anti-artifact battery for any surviving candidate.

Implements the checklist that the `z0194` false positive forced on this project:

1. **Per-dither DQ audit** of every epoch from the raw level-2 ``_cal.fits``
   (``DQ_frac < 0.05``; a dither that fails is reported and never averaged).
2. **``PA_V3`` from the raw headers** (never from a north-up mosaic), so a roll
   change can be recognised.
3. **Season-split raw-photometry excess** recomputed from the DQ-clean dither
   means only.
4. **N/E/S/W quadrant split** of the difference image together with the
   direction of the nearest bright star: a positive excess confined to the
   quadrant facing the star, with the opposite quadrants negative, is a
   redistribution (PSF/wing/astrometry), not a new source.
5. **Star-masked +/-1.5 arcsec zoom difference PNG** for a visual check.

Example
  python3 scripts/88_antiart_vet.py --name CEERS-c1 --ra 214.842869 \
      --dec 52.776595 --field CEERS --filter F444W
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import blind, config, dja, hosts, img, qa, vet  # noqa: E402


def epoch_cutouts(ra, dec, filt, min_exptime=800.0, box_arcmin=1.0,
                  size_arcsec=25.0, max_epochs=0, log=print):
    """Common-grid cutouts of every epoch covering (ra, dec)."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.nddata import Cutout2D

    epochs, _ = blind._cache_mosaics(ra, dec, filt, max_epochs=max_epochs,
                                     min_exptime=min_exptime, epoch_bin_days=0,
                                     box_arcmin=box_arcmin, log=log)
    pos = SkyCoord(ra * u.deg, dec * u.deg)
    out = []
    for e in epochs:
        wht = np.load(e["wht_npy"], mmap_mode="r")
        try:
            px, py = e["wcs"].world_to_pixel(pos)
        except Exception:
            continue
        px, py = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
        if not (0 <= px < wht.shape[1] and 0 <= py < wht.shape[0]):
            continue
        if float(np.nanmax(np.asarray(wht[max(0, int(py) - 2):int(py) + 3,
                                        max(0, int(px) - 2):int(px) + 3]))) <= 0:
            continue
        sci = np.load(e["sci_npy"], mmap_mode="r")
        cs = Cutout2D(np.asarray(sci), pos, size_arcsec * u.arcsec, wcs=e["wcs"],
                      mode="partial", fill_value=np.nan)
        cw = Cutout2D(np.asarray(wht), pos, size_arcsec * u.arcsec, wcs=e["wcs"],
                      mode="partial", fill_value=0.0)
        if np.nanmean(cw.data > 0) < 0.5:
            continue
        out.append(dict(assoc=e["assoc"], expstart=e["expstart"],
                        exptime=e["exptime"], sci=cs.data.astype(np.float32),
                        wht=cw.data.astype(np.float32)))
    return out


def season_raw_excess(epoch_means, bin_days=365.0):
    """Faintest-season baseline and per-epoch excess from DQ-clean dither means."""
    if not epoch_means:
        return dict(max_excess=np.nan, quiet_njy=np.nan, peak_njy=np.nan,
                    peak_expstart=np.nan, n_epoch=0)
    t = np.array([m["expstart"] for m in epoch_means])
    f = np.array([m["flux_njy"] for m in epoch_means])
    e = np.array([m["err_njy"] for m in epoch_means])
    seasons = np.array([int(x // bin_days) for x in t])
    stats = {}
    for s in np.unique(seasons):
        m = seasons == s
        w = 1.0 / np.maximum(e[m], 1e-9) ** 2
        stats[s] = (float(np.sum(f[m] * w) / np.sum(w)), float(np.median(e[m])))
    qk = min(stats, key=lambda k: stats[k][0])
    qf, qe = stats[qk]
    exc = (f - qf) / np.sqrt(e ** 2 + qe ** 2)
    j = int(np.nanargmax(exc))
    return dict(max_excess=float(exc[j]), quiet_njy=float(qf),
                peak_njy=float(f[j]), peak_expstart=float(t[j]),
                n_epoch=int(len(t)))


def mosaic_quadrants(ra, dec, filt, min_exptime=800.0, log=print):
    """Season-split difference image at (ra, dec) and its quadrant pattern."""
    stamps = epoch_cutouts(ra, dec, filt, min_exptime=min_exptime, log=log)
    if len(stamps) < 2:
        return None, None, []
    seasons = sorted(set(int(s["expstart"] // 365) for s in stamps))
    best = None
    for s in stamps:
        season = int(s["expstart"] // 365)
        if len(seasons) > 1:
            others = [o for o in stamps if int(o["expstart"] // 365) != season]
        else:
            others = [o for o in stamps if o["assoc"] != s["assoc"]]
        if not others:
            continue
        ref, refw = hosts.make_reference(others)
        try:
            diff, var, _, psf = hosts.subtract_epoch(ref, refw, s["sci"], s["wht"])
        except Exception:
            continue
        scale = img.variance_scale(diff, var)
        snr, amp = img.matched_filter(diff, var * scale, psf)
        cy, cx = np.array(diff.shape) / 2.0
        y0, y1 = int(cy) - 6, int(cy) + 7
        x0, x1 = int(cx) - 6, int(cx) + 7
        peak = float(np.nanmax(np.abs(snr[y0:y1, x0:x1])))
        rec = dict(assoc=s["assoc"], expstart=s["expstart"], peak_snr=peak,
                   diff=diff, var=var * scale, ref=ref, sci=s["sci"],
                   x=cx, y=cy)
        if best is None or abs(peak) > abs(best["peak_snr"]):
            best = rec
    if best is None:
        return None, None, stamps
    quad = qa.quadrant_split(best["diff"], best["x"], best["y"], r_in=3.0, r_out=6.0)
    nb = qa.brightest_neighbour(best["ref"], best["x"], best["y"],
                               sep_min_px=6.0, sep_max_px=60.0)
    star_pa = nb[0]["pa_deg"] if nb else None
    verdict = qa.redistribution_test(quad, star_pa)
    best.update(quad=quad, star=nb[0] if nb else None, star_pa=star_pa,
                redistribution=verdict)
    return best, verdict, stamps


def zoom_png(best, out_png, half_px=38, title=""):
    """Star-masked +/-1.5 arcsec zoom of reference, science and difference."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    ref, diff, x, y = best["ref"], best["diff"], best["x"], best["y"]
    ny, nx = diff.shape
    xi, yi = int(round(x)), int(round(y))
    x0, x1 = max(0, xi - half_px), min(nx, xi + half_px)
    y0, y1 = max(0, yi - half_px), min(ny, yi + half_px)
    sub_ref = ref[y0:y1, x0:x1]
    sub_dif = diff[y0:y1, x0:x1]
    nb = best.get("star")
    mask_c = None
    if nb is not None:
        sep = nb["sep_px"]
        pa = np.radians(nb["pa_deg"])
        mask_c = (xi - sep * np.sin(pa) - x0, yi + sep * np.cos(pa) - y0)

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.4))
    for ax, data, ttl in zip(axes, [sub_ref, best["sci"][y0:y1, x0:x1], sub_dif],
                             ["reference stack", "epoch " + str(best["assoc"]),
                              "difference (masked)"]):
        med = np.nanmedian(data)
        sig = img.mad_sigma(data[np.isfinite(data)])
        lo, hi = med - 3 * sig, med + 8 * sig if ttl.startswith("reference") else med + 6 * sig
        ax.imshow(data, origin="lower", cmap="gray", vmin=lo, vmax=hi)
        if mask_c is not None:
            ax.add_patch(Circle(mask_c, 4.0, fill=False, ec="red", ls="--", lw=1.0))
        ax.add_patch(Circle((xi - x0, yi - y0), 6.0, fill=False, ec="cyan", lw=1.0))
        ax.set_title(ttl, fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
    q = best.get("quad")
    if q:
        txt = " ".join(f"{k}{q[k]:+.1f}" for k in ("N", "E", "S", "W"))
        axes[2].text(0.02, 0.98, txt, transform=axes[2].transAxes, color="yellow",
                     fontsize=8, va="top")
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    return out_png


def dropout_check(ra, dec, log=print):
    """Lyman-break test: a z ~ 10 source must be flat/absent in F090W/F115W."""
    try:
        cut = vet.multiband_cutouts(ra, dec)
        sed = vet.measure_sed(cut)
    except Exception as exc:
        log(f"[dropout] failed: {exc}")
        return {}
    out = dict()
    for b in sed.index if hasattr(sed, "index") else []:
        row = sed.loc[b]
        out[str(b)] = dict(flux_njy=float(row.flux_njy), err_njy=float(row.err_njy),
                           snr=float(row.snr), mag=float(row.mag))
    blue = [out[b]["snr"] for b in ("F090W", "F115W") if b in out]
    out["max_blue_snr"] = float(max(blue)) if blue else float("nan")
    out["dropout"] = bool(blue and max(blue) < 3.0)
    if not blue:
        label = "UNDETERMINED (no blue band coverage)"
    elif out["dropout"]:
        label = "LYMAN BREAK (consistent with high z)"
    else:
        label = "BLUE CONTINUUM (low z)"
    log(f"[dropout] max blue S/N {out['max_blue_snr']:.2f} -> {label}")
    return out


def final_verdict(raw_excess, quad_row, drop):
    """Combine the mandatory tests into one label."""
    if not (raw_excess.get("max_excess") or -9) >= 4.5:
        return "KILLED_NO_DQ_CLEAN_EXCESS"
    if quad_row.get("verdict") == "REDISTRIBUTION_TOWARD_STAR":
        return "KILLED_REDISTRIBUTION_TOWARD_STAR"
    if drop and drop.get("max_blue_snr", 0) > 5.0:
        return "LOWZ_VARIABLE_NOT_HIGHZ"
    return "SURVIVES_ANTIFAKE_BATTERY"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--field", default="")
    ap.add_argument("--filter", default="F444W")
    ap.add_argument("--min-exptime", type=float, default=800.0)
    ap.add_argument("--max-dq", type=float, default=0.05)
    ap.add_argument("--outdir", default="validation/antiart")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    print(f"=== {args.name} ({args.ra:.6f} {args.dec:+.6f}) {args.filter} ===")

    # 1+2: per-dither audit
    ep = dja.get_epochs(args.ra, args.dec, filters=[args.filter], box_arcmin=0.5,
                        min_exptime=args.min_exptime, verbose=False)
    dith_rows, means = [], []
    for r in ep.itertuples():
        df, summ = qa.dither_audit(args.ra, args.dec, args.filter, r.expstart,
                                   tag=args.name, max_dq=args.max_dq,
                                   visit=getattr(r, "visit", None))
        if len(df):
            df["epoch_expstart"] = r.expstart
            dith_rows.append(df)
        if summ.get("n_clean", 0) > 0:
            means.append(dict(expstart=r.expstart, flux_njy=summ["flux_njy"],
                              err_njy=summ["err_njy"],
                              n_clean=summ["n_clean"], pa_v3=summ["pa_v3"]))
    dith = pd.concat(dith_rows, ignore_index=True) if dith_rows else pd.DataFrame()
    if len(dith):
        dith.to_csv(os.path.join(args.outdir, f"{args.name}_dithers.csv"), index=False)
    excess = season_raw_excess(means)
    print(f"[raw] DQ-clean season-split excess {excess['max_excess']:.2f} sigma "
          f"({excess['quiet_njy']:.1f} -> {excess['peak_njy']:.1f} nJy, "
          f"{excess['n_epoch']} epochs)")

    # 4+5: quadrant + bright star + zoom
    best, verdict, stamps = mosaic_quadrants(args.ra, args.dec, args.filter,
                                             min_exptime=args.min_exptime)
    quad_row = {}
    if best is not None:
        png = os.path.join("plots", f"antiart_{args.name}_zoom.png")
        zoom_png(best, png, title=f"{args.name}  {args.filter}  "
                 f"epoch {best['assoc']}")
        print(f"[quad] {verdict}")
        print(f"[quad] N {best['quad']['N']:+.1f} E {best['quad']['E']:+.1f} "
              f"S {best['quad']['S']:+.1f} W {best['quad']['W']:+.1f} nJy; "
              f"star PA {best['star_pa']}")
        quad_row = dict(assoc=best["assoc"], expstart=best["expstart"],
                        peak_snr=best["peak_snr"], star_pa=best["star_pa"],
                        star_sep_px=best["star"]["sep_px"] if best["star"] else np.nan,
                        verdict=verdict["verdict"],
                        pos_quadrants=verdict["pos_quadrants"],
                        neg_quadrants=verdict["neg_quadrants"],
                        **{k: best["quad"][k] for k in ("N", "E", "S", "W")},
                        png=png)
    drop = dropout_check(args.ra, args.dec)
    verdict_final = final_verdict(excess, quad_row, drop)
    print(f"[verdict] {verdict_final}")
    out = dict(name=args.name, ra=args.ra, dec=args.dec, field=args.field,
               dropout=drop, final_verdict=verdict_final,
               filter=args.filter, n_epochs_mosaic=len(stamps),
               raw_excess=excess, quadrant=quad_row,
               max_dq_frac=float(dith.dq_frac.max()) if len(dith) else np.nan,
               n_dithers=int(len(dith)),
               pa_v3_range=[float(dith.pa_v3.min()), float(dith.pa_v3.max())]
               if len(dith) and dith.pa_v3.notna().any() else None)
    js = os.path.join(args.outdir, f"{args.name}.json")
    with open(js, "w") as fh:
        json.dump(out, fh, indent=2, default=float)
    print("wrote", js)
    if quad_row:
        pd.DataFrame([quad_row]).to_csv(
            os.path.join(args.outdir, f"{args.name}_quadrant.csv"), index=False)


if __name__ == "__main__":
    main()
