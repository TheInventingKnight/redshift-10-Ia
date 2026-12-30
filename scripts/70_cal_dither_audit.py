"""Per-dither forensic audit of a candidate in raw `_cal.fits` exposures.

Downloads the individual level-2 `_cal.fits` dithers of the epochs of interest
from MAST (streamed, one at a time, deleted after the cutout is taken), measures
the aperture flux at the candidate position in every dither, and reports the
per-dither fluxes for each epoch.  A real astrophysical brightening must appear
in *every* dither of the epoch; a cosmic ray, snowball, wisp or persistence
artifact appears in one.

Example
  python3 scripts/70_cal_dither_audit.py --name z0194 --ra 53.135694 --dec -27.838839 \
      --obsids 200061690 224118091 --label bright,quiet
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402

CAL_CACHE = os.path.join(config.CACHE, "cal")


def cal_products(obsid):
    from astroquery.mast import Observations
    o = Observations.query_criteria(obs_collection="JWST", obsid=int(obsid))
    if len(o) == 0:
        return []
    pl = Observations.get_product_list(o)
    out = []
    for r in pl:
        fn = str(r["productFilename"])
        if fn.endswith("_cal.fits"):
            out.append(dict(filename=fn, dataURI=str(r["dataURI"]),
                            size_mb=float(r["size"]) / 1e6,
                            t_min=float(o["t_min"][0]), filt=str(o["filters"][0]),
                            exptime=float(o["t_exptime"][0])))
    return sorted(out, key=lambda r: r["filename"])


def download_mast(uri, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 1024:
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    import requests
    url = "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri
    with requests.get(url, stream=True, timeout=900) as r:
        r.raise_for_status()
        tmp = dest + ".part"
        with open(tmp, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def measure_cal(path, ra, dec, size_arcsec=6.0, r_ap=3.0, r_ann=(8.0, 14.0)):
    from astropy.io import fits
    from astropy.nddata import Cutout2D
    from astropy.coordinates import SkyCoord
    from astropy.wcs import WCS
    import astropy.units as u
    with fits.open(path, memmap=False) as h:
        sci = np.asarray(h["SCI"].data, dtype=float)
        hdr = h["SCI"].header.copy()
        err = None
        if "ERR" in h:
            err = np.asarray(h["ERR"].data, dtype=float)
    wcs = WCS(hdr, naxis=2)
    pos = SkyCoord(ra * u.deg, dec * u.deg)
    try:
        cs = Cutout2D(sci, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                      fill_value=np.nan)
    except Exception:
        return None
    if np.nanmean(np.isfinite(cs.data)) < 0.9:
        return None
    d = cs.data
    ny, nx = d.shape
    if err is not None:
        try:
            ce = Cutout2D(err, pos, size_arcsec * u.arcsec, wcs=wcs, mode="partial",
                          fill_value=np.nan)
            var = ce.data ** 2
        except Exception:
            var = np.ones_like(d)
    else:
        var = np.ones_like(d)
    f, fe = img.aperture_flux(d, var, (nx - 1) / 2, (ny - 1) / 2,
                              r_ap=r_ap, r_ann=r_ann)
    # peak pixel and local shape diagnostics
    sub = d[ny // 2 - 4:ny // 2 + 5, nx // 2 - 4:nx // 2 + 5]
    return dict(flux=f, flux_err=fe, peak=float(np.nanmax(sub)),
                sharpness=float(np.nanmax(sub) / max(np.nansum(np.abs(sub)), 1e-30)),
                nanfrac=float(np.mean(~np.isfinite(d))), pixscale=float(
                    np.abs(hdr.get("CD1_1", 0.0)) * 3600),
                pixar_sr=float(hdr.get("PIXAR_SR", np.nan)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--ra", type=float, required=True)
    ap.add_argument("--dec", type=float, required=True)
    ap.add_argument("--obsids", required=True, help="comma separated")
    ap.add_argument("--label", default="", help="comma separated epoch labels")
    ap.add_argument("--size", type=float, default=6.0)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    obsids = [int(x) for x in args.obsids.split(",")]
    labels = args.label.split(",") if args.label else [str(o) for o in obsids]
    rows = []
    for obsid, lab in zip(obsids, labels):
        prods = cal_products(obsid)
        print(f"[{lab}] obsid {obsid}: {len(prods)} cal files "
              f"({sum(p['size_mb'] for p in prods):.0f} MB)")
        for p in prods:
            dest = os.path.join(CAL_CACHE, p["filename"])
            try:
                download_mast(p["dataURI"], dest)
            except Exception as exc:
                print(f"   !! {p['filename']}: {exc}")
                continue
            m = measure_cal(dest, args.ra, args.dec, size_arcsec=args.size)
            try:
                os.remove(dest)
            except OSError:
                pass
            if m is None:
                print(f"   {p['filename']}: no coverage")
                continue
            m.update(epoch=lab, obsid=obsid, file=p["filename"], filt=p["filt"],
                     exptime=p["exptime"], t_min=p["t_min"])
            rows.append(m)
            print(f"   {p['filename'][:44]} flux={m['flux']:+.4f} "
                  f"+/- {m['flux_err']:.4f} peak={m['peak']:.3f}")
    if not rows:
        print("no measurements")
        return
    df = pd.DataFrame(rows)
    out = args.out or f"validation/cal_audit_{args.name}.csv"
    df.to_csv(out, index=False)
    print(f"\nwrote {out}")
    g = df.groupby("epoch").agg(n=("flux", "size"), flux=("flux", "mean"),
                                scatter=("flux", "std"),
                                err=("flux_err", "median"),
                                peak=("peak", "mean"))
    print(g.to_string())
    if len(g) == 2:
        a, b = g.index[0], g.index[1]
        d = g.loc[a, "flux"] - g.loc[b, "flux"]
        s = np.hypot(g.loc[a, "err"] / np.sqrt(g.loc[a, "n"]),
                     g.loc[b, "err"] / np.sqrt(g.loc[b, "n"]))
        print(f"\n{a} - {b} = {d:+.4f} +/- {s:.4f}  ({d/s:.1f} sigma)")
        print(f"per-dither consistency: {a} scatter {g.loc[a,'scatter']:.4f}, "
              f"{b} scatter {g.loc[b,'scatter']:.4f}")


if __name__ == "__main__":
    main()
