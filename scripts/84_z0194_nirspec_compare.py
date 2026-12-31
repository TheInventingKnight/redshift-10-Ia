"""SESSION 9, test 1 — the spectroscopic lie-detector test on z0194.

The plan was to compare the PID 1286 PRISM (2023-12-11) with the deeper PID 6541
PRISM (2024-01-01/02, i.e. during the bright epoch).  This script first checks
whether the source is actually in each MSA, then extracts, measures and compares
what exists, and finally synthesises JWST photometry from the spectrum to test
whether the continuum at 2023-12-11 was already elevated.
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config  # noqa: E402

SPEC = os.path.join(config.CACHE, "spec")


def read_source(path, ra, dec, tol=1.5):
    from astropy.io import fits
    with fits.open(path) as h:
        for i, hdu in enumerate(h):
            if hdu.data is None or not hasattr(hdu.data, "names"):
                continue
            hh = hdu.header
            sra, sdec = hh.get("SRCRA"), hh.get("SRCDEC")
            if sra is None or sdec is None:
                continue
            sep = np.hypot((sra - ra) * np.cos(np.radians(dec)), sdec - dec) * 3600
            if sep < tol:
                d = hdu.data
                return pd.DataFrame(dict(
                    wave=np.asarray(d["WAVELENGTH"], float),
                    flux=np.asarray(d["FLUX"], float),
                    err=np.asarray(d["FLUX_ERROR"], float),
                    dq=np.asarray(d["DQ"]) if "DQ" in d.names else np.zeros(len(d)),
                    srcname=hh.get("SRCNAME"), srcid=hh.get("SOURCEID"),
                    slitid=hh.get("SLITID"), exptime=hh.get("EXPTIME", np.nan),
                    expstart=hh.get("EXPSTART", np.nan),
                    program=hh.get("PROGRAM", hh.get("PROGID", "")),
                ))
    return None


def line_flux(sp, lam0, half=0.02, cont_win=(0.06, 0.10)):
    """Gaussian-free narrow-line flux: sum (f - continuum) over +/- half (um)."""
    z = 8.221
    lam_obs = lam0 * (1 + z) / 1e4          # input in Angstrom rest -> um obs
    m = (sp.wave > lam_obs - half) & (sp.wave < lam_obs + half)
    blue = (sp.wave > lam_obs - cont_win[1]) & (sp.wave < lam_obs - cont_win[0])
    red = (sp.wave > lam_obs + cont_win[0]) & (sp.wave < lam_obs + cont_win[1])
    if m.sum() < 2:
        return np.nan, np.nan
    cont = np.nanmedian(np.r_[sp.flux[blue], sp.flux[red]])
    dw = np.nanmedian(np.diff(sp.wave))
    f = np.nansum(sp.flux[m] - cont) * dw
    e = np.sqrt(np.nansum(sp.err[m] ** 2)) * dw
    return f, e


def synth_phot(sp, band):
    import sncosmo
    bp = sncosmo.get_bandpass(band)
    w_um = sp.wave
    w_a = w_um * 1e4
    m = (w_a > bp.wave[0]) & (w_a < bp.wave[-1]) & np.isfinite(sp.flux)
    if m.sum() < 3:
        return np.nan, np.nan
    tr = bp(w_a[m])
    dw = np.nanmedian(np.diff(w_a[m]))
    num = np.nansum(sp.flux[m] * tr) * dw
    den = np.nansum(tr) * dw
    f = num / den if den > 0 else np.nan
    e = np.sqrt(np.nansum((sp.err[m] * tr) ** 2)) * dw / den if den > 0 else np.nan
    return f * 1e9, e * 1e9       # Jy -> nJy


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--outdir", default="candidates/z0194_z8.22_transient")
    args = ap.parse_args()

    # ---------- 1. is the source in each MSA? ----------
    print("=== MSA coverage of z0194 ===")
    cover = {}
    for pid in ("1286", "6541"):
        files = sorted(glob.glob(os.path.join(SPEC, f"jw0{pid}*x1d.fits")))
        if not files:
            files = sorted(glob.glob(os.path.join(SPEC, "*x1d.fits")))
        hit = []
        near = []
        for f in files:
            sp = read_source(f, args.ra, args.dec, tol=1.5)
            if sp is not None:
                hit.append(f)
                continue
            from astropy.io import fits as _f
            with _f.open(f) as h:
                seps = []
                for hdu in h:
                    if hdu.data is None or not hasattr(hdu.data, "names"):
                        continue
                    sra, sdec = hdu.header.get("SRCRA"), hdu.header.get("SRCDEC")
                    if sra is None:
                        continue
                    seps.append(np.hypot((sra - args.ra) * np.cos(np.radians(args.dec)),
                                         sdec - args.dec) * 3600)
                if seps:
                    near.append(min(seps))
        cover[pid] = dict(n_files=len(files), n_with_source=len(hit),
                          nearest_arcsec=float(min(near)) if near else np.nan)
        print(f"  PID {pid}: {len(files)} x1d files, source present in {len(hit)}; "
              f"nearest MSA source {cover[pid]['nearest_arcsec']:.2f}\"")
    pd.DataFrame(cover).T.to_csv(f"{args.outdir}/nirspec_msa_coverage.csv")

    # ---------- 2. stack the available spectrum ----------
    files = sorted(glob.glob(os.path.join(SPEC, "jw01286*x1d.fits")))
    specs = [read_source(f, args.ra, args.dec) for f in files]
    specs = [s for s in specs if s is not None]
    print(f"\nstacking {len(specs)} PID-1286 exposures of srcid 20190104 "
          f"({specs[0].expstart.iloc[0]:.1f} MJD if available)")
    grid = np.linspace(0.6, 5.3, 1200)
    F, E = [], []
    for s in specs:
        f = np.interp(grid, s.wave, s.flux, left=np.nan, right=np.nan)
        e = np.interp(grid, s.wave, s.err, left=np.nan, right=np.nan)
        F.append(f)
        E.append(e)
    F = np.array(F)
    E = np.array(E)
    with np.errstate(all="ignore"):
        w = 1.0 / E ** 2
        stack = np.nansum(F * w, axis=0) / np.nansum(w, axis=0)
        stack_err = np.sqrt(1.0 / np.nansum(w, axis=0))
    sp = pd.DataFrame(dict(wave=grid, flux=stack, err=stack_err))
    sp.to_csv(f"{args.outdir}/nirspec_1286_stacked_spectrum.csv", index=False)

    # ---------- 3. lines ----------
    print("\n=== narrow lines (rest-frame wavelengths, +/- 0.02 um observed) ===")
    lines = {"[O III] 5007": 5007.0, "[O III] 4959": 4959.0, "Hbeta": 4861.3,
             "Hgamma": 4340.5, "Hdelta": 4101.7, "[Ne V] 3426": 3426.0,
             "He II 4687": 4686.8, "Mg II 2800": 2798.0}
    rows = []
    for nm, lam in lines.items():
        f, e = line_flux(sp, lam)
        rows.append(dict(line=nm, lam_rest=lam, flux=f, err=e,
                         snr=(f / e if e and np.isfinite(e) and e > 0 else np.nan)))
        print(f"  {nm:14s} {f:+.3e} +/- {e:.3e}  ({f/e:.1f} sigma)")
    pd.DataFrame(rows).to_csv(f"{args.outdir}/nirspec_1286_lines.csv", index=False)

    # ---------- 4. synthetic photometry ----------
    print("\n=== synthetic photometry from the spectrum vs imaging ===")
    img = dict(F277W=(50.1, 86.9), F356W=(36.0, 75.0), F444W=(77.5, 84.1))
    rows = []
    for b in ("F277W", "F356W", "F444W"):
        f, e = synth_phot(sp, b.lower())
        q, br = img[b]
        rows.append(dict(band=b, spec_njy=f, spec_err=e, img_2022=q, img_2024=br))
        print(f"  {b}: spectrum {f:6.1f} +/- {e:5.1f} nJy | imaging 2022 {q:5.1f} | "
              f"2024-01 {br:5.1f}")
    pd.DataFrame(rows).to_csv(f"{args.outdir}/nirspec_synth_photometry.csv", index=False)


if __name__ == "__main__":
    main()
