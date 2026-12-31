"""SESSION 7, test 2 (decisive) — azimuthal profile of the star's halo at 2.75".

The 12-position ring used earlier included a point within 0.2" of z0194 itself.
Here the full azimuthal profile is measured in 24 steps of 15 deg at the same
2.75" radius from the bright star, in F356W for the quiet (2022-10), bright
(2023-11) and late (2025-10) epochs.  If z0194 sits on a spike/wing the profile
at its azimuth (PA 3.8 deg) will track the epochs' flux changes.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import importlib.util  # noqa: E402
spec = importlib.util.spec_from_file_location(
    "ref", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "81_z0194_referee_tests.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)

EPOCHS = {"2022-10": 224908640, "2023-11": 200061690, "2025-10": 353046270}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--star-ra", type=float, default=53.135630)
    ap.add_argument("--star-dec", type=float, default=-27.839600)
    ap.add_argument("--radius", type=float, default=2.75)
    ap.add_argument("--nmax", type=int, default=2)
    ap.add_argument("--out", default="logs/z0194_azimuthal.csv")
    args = ap.parse_args()
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    pas = np.arange(0, 360, 15.0)
    rows = []
    for ep, obsid in EPOCHS.items():
        for p in ref.get_cals(obsid, nmax=args.nmax):
            with fits.open(p, memmap=False) as h:
                sci = np.asarray(h["SCI"].data, float)
                hdr = h["SCI"].header.copy()
                err = np.asarray(h["ERR"].data, float) if "ERR" in h else None
                dq = np.asarray(h["DQ"].data) if "DQ" in h else None
            wcs = WCS(hdr, naxis=2)
            ny, nx = sci.shape
            good = np.isfinite(sci)
            q = dq if dq is not None else np.zeros(sci.shape, np.int16)
            e = err if err is not None else np.ones_like(sci)
            vals = {}
            for pa in pas:
                a = np.radians(pa)
                dra = args.radius * np.sin(a) / 3600.0 / np.cos(np.radians(args.dec))
                ddec = args.radius * np.cos(a) / 3600.0
                px, py = wcs.world_to_pixel(SkyCoord((args.star_ra + dra) * u.deg,
                                                     (args.star_dec + ddec) * u.deg))
                x, y = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
                if not (30 < x < nx - 30 and 30 < y < ny - 30):
                    continue
                f, fe = img.aperture_flux(np.where(good & (q == 0), sci, np.nan), e ** 2,
                                          x, y, r_ap=6.0, r_ann=(16.0, 26.0))
                vals[pa] = (f, fe)
            # target position (PA 3.8 deg, same radius) measured identically
            dra = (args.ra - args.star_ra)
            ddec = (args.dec - args.star_dec)
            px, py = wcs.world_to_pixel(SkyCoord(args.ra * u.deg, args.dec * u.deg))
            x, y = float(np.atleast_1d(px)[0]), float(np.atleast_1d(py)[0])
            tf, te = img.aperture_flux(np.where(good & (q == 0), sci, np.nan), e ** 2,
                                       x, y, r_ap=6.0, r_ann=(16.0, 26.0))
            for pa, (f, fe) in vals.items():
                rows.append(dict(epoch=ep, obsid=obsid, file=os.path.basename(p),
                                 pa=float(pa), flux=f, err=fe,
                                 pa_v3=float(hdr.get("PA_V3", np.nan)),
                                 det=str(hdr.get("DETECTOR", ""))))
            rows.append(dict(epoch=ep, obsid=obsid, file=os.path.basename(p),
                             pa=3.76, flux=tf, err=te, is_target=True,
                             pa_v3=float(hdr.get("PA_V3", np.nan)),
                             det=str(hdr.get("DETECTOR", ""))))
            os.remove(p)
    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)
    pd.set_option("display.width", 200)
    print(df.pivot_table(index="pa", columns="epoch", values="flux").round(3).to_string())
    print("\nper-epoch summary at r = 2.75\":")
    for ep, g in df.groupby("epoch"):
        tgt = g[g.get("is_target") == True] if "is_target" in g else g.iloc[:0]
        ring = g[g.get("is_target") != True] if "is_target" in g else g
        # exclude ring points within 0.5" of the target azimuth
        ring = ring[(np.abs(((ring.pa - 3.76 + 180) % 360) - 180) > 15)]
        print(f"  {ep}: ring median {ring.flux.median():+.3f}  std {ring.flux.std():.3f}  "
              f"n {len(ring)}   target {tgt.flux.mean() if len(tgt) else np.nan:+.3f}")
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
