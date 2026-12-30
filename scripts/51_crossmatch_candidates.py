"""Cross-match blind-search candidates against published JWST transients and
apply the monopole/source-proximity vetting used in Session 2.

Selection logic (validated on real SNe, see validation/positive_control_*.csv):

* A genuine transient must be a **monopole** (mono_snr high, dipole_ratio small)
  *or* sit on a source whose **raw photometry** changes (handled by the host
  pipeline).  On-source residuals are dipoles.
* A transient may sit on a faint host (ref_peak_snr modest) or be completely
  off-source; it must NOT sit inside the core of a bright static source
  (ref_peak_snr > 80) unless it is a clean monopole.
* Anything within 2" of a published JADES transient is reported as a *known*
  object (bonus positive control, never claimed as new).
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def crossmatch(cand, known, radius_arcsec=2.0):
    if cand.empty or known.empty:
        return cand.assign(known_name="", known_z=np.nan, known_sep_arcsec=np.nan)
    ra = cand["ra"].to_numpy(float)
    dec = cand["dec"].to_numpy(float)
    kra = known["ra"].to_numpy(float)
    kdec = known["dec"].to_numpy(float)
    names = known["name"].to_numpy()
    zs = known["z"].to_numpy(float)
    out_names, out_z, out_sep = [], [], []
    for i in range(len(ra)):
        dra = (kra - ra[i]) * np.cos(np.radians(dec[i])) * 3600.0
        ddec = (kdec - dec[i]) * 3600.0
        d = np.hypot(dra, ddec)
        j = int(np.argmin(d)) if len(d) else -1
        if j >= 0 and d[j] <= radius_arcsec:
            out_names.append(str(names[j]))
            out_z.append(float(zs[j]))
            out_sep.append(float(d[j]))
        else:
            out_names.append("")
            out_z.append(np.nan)
            out_sep.append(float(d[j]) if len(d) else np.nan)
    cand = cand.copy()
    cand["known_name"] = out_names
    cand["known_z"] = out_z
    cand["nearest_known_sep_arcsec"] = out_sep
    return cand


def vet(cand, mono_min=5.0, dipole_max=2.0, bright_core=80.0):
    c = cand.copy()
    clean_mono = (c["max_mono_snr"] >= mono_min) & (c["min_dipole_ratio"] <= dipole_max)
    faint_or_off = c["ref_peak_snr"] < bright_core
    c["is_monopole"] = clean_mono
    c["on_bright_core"] = ~faint_or_off
    c["survives"] = clean_mono & faint_or_off
    c["known"] = c["known_name"].astype(str).str.len() > 0
    return c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cand", nargs="+", required=True,
                    help="one or more logs/tiled_candidates_*.csv files")
    ap.add_argument("--known", default="logs/known_transients_jades.csv")
    ap.add_argument("--out", default="logs/tiled_vetted.csv")
    ap.add_argument("--radius", type=float, default=2.0)
    args = ap.parse_args()

    frames = []
    for f in args.cand:
        if not os.path.exists(f):
            print(f"missing {f}")
            continue
        d = pd.read_csv(f)
        d["source_file"] = os.path.basename(f)
        frames.append(d)
    if not frames:
        print("no candidates")
        return
    cand = pd.concat(frames, ignore_index=True)
    known = pd.read_csv(args.known) if os.path.exists(args.known) else pd.DataFrame(
        columns=["name", "ra", "dec", "z"])
    cand = crossmatch(cand, known, radius_arcsec=args.radius)
    cand = vet(cand)
    cand.to_csv(args.out, index=False)
    print(f"{len(cand)} candidates -> {int(cand.survives.sum())} survive the monopole+source filter")
    print(f"   {int(cand.known.sum())} match a published JADES transient within "
          f"{args.radius}\"")
    cols = [c for c in ["ra", "dec", "n_epochs", "max_snr", "max_mono_snr",
                        "min_dipole_ratio", "ref_peak_snr", "amp_max_njy",
                        "known_name", "known_z", "nearest_known_sep_arcsec", "survives"]
            if c in cand.columns]
    print("\nTop monopole survivors:")
    print(cand.sort_values("max_mono_snr", ascending=False)[cols].head(20).to_string(index=False))
    if cand.known.any():
        print("\nRecovered published transients (positive controls):")
        print(cand[cand.known][cols].to_string(index=False))


if __name__ == "__main__":
    main()
