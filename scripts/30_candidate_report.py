"""Phase 4/5: full subtype gauntlet + report for one host light curve.

Runs, in order:
  1. systematics gate      - raw (un-subtracted) host photometry variability
  2. multi-epoch coherence - how many epochs show a >3/5 sigma difference signal
  3. model arena           - sncosmo Ia / CCSN + analytic exotic + AGN-DRW,
                             flat redshift prior, amplitude solved analytically
  4. P(z)                  - flat-prior posterior from the Ia model
  5. implied M_B           - standard-candle consistency (lensing reported, not assumed)
  6. report                - candidates/<id>/REPORT.md + diagnostic PNGs
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import arena, img, models, plots  # noqa: E402


def load_lc(tag, host_id, filt=None):
    d = pd.read_csv(tag)
    d = d[d.host_id == host_id].copy()
    if filt:
        d = d[d["filter"] == filt]
    return d.sort_values("expstart").reset_index(drop=True)


def systematics_gate(lc):
    ok = lc[np.isfinite(lc["snr"])]
    raw = lc[np.isfinite(lc["raw_njy"]) & np.isfinite(lc["raw_err_njy"]) & (lc["raw_err_njy"] > 0)]
    out = dict(n_epochs=int(len(ok)),
               n_snr3=int(np.nansum(ok["snr"] > 3)),
               n_snr5=int(np.nansum(ok["snr"] > 5)),
               max_snr=float(np.nanmax(ok["snr"])) if len(ok) else np.nan,
               max_neg_snr=float(np.nanmin(ok["snr"])) if len(ok) else np.nan)
    if len(raw) >= 2:
        w = 1 / raw["raw_err_njy"].to_numpy(float) ** 2
        y = raw["raw_njy"].to_numpy(float)
        mu = np.sum(y * w) / np.sum(w)
        out["raw_chi2_red"] = float(np.sum(((y - mu) * np.sqrt(w)) ** 2) / (len(y) - 1))
        out["raw_rms_over_err"] = float(np.std(y) / np.median(raw["raw_err_njy"]))
        out["raw_med_njy"] = float(np.median(y))
        out["raw_mag"] = float(img.njy_to_ab(np.median(y)))
    return out


def run(lc, host_id, z_host=None, outdir=None, title=None):
    outdir = outdir or os.path.join("candidates", host_id)
    os.makedirs(outdir, exist_ok=True)
    gate = systematics_gate(lc)
    times = lc["expstart"].to_numpy(float)
    bands = [str(b) for b in lc["filter"]]
    flux = lc["amp_njy"].to_numpy(float)
    err = np.abs(flux / np.where(lc["snr"] != 0, lc["snr"], np.nan))
    good = np.isfinite(flux) & np.isfinite(err) & (err > 0)
    rows = []
    df = pd.DataFrame()
    pz = pd.DataFrame()
    if good.sum() >= 3:
        df = arena.run_arena(times[good], [bands[i] for i in np.where(good)[0]],
                             flux[good], err[good])
        if not df.empty:
            df.to_csv(os.path.join(outdir, "arena_leaderboard.csv"), index=False)
            pz = arena.p_of_z(df, "Ia-salt3")
            pz.to_csv(os.path.join(outdir, "p_of_z.csv"), index=False)

    # ---- label rules: strictly data driven, and conservative ----
    # (1) the difference signal must also be present in the raw host photometry
    #     (otherwise it is a PSF-subtraction residual),
    # (2) at least one physical model must actually describe the light curve
    #     (reduced chi2 < 3), otherwise the data are not a transient at all.
    label = "ARTIFACT"
    chi2_const = np.nan
    if good.sum() >= 3:
        w = 1.0 / err[good] ** 2
        mu = np.sum(flux[good] * w) / np.sum(w)
        chi2_const = float(np.sum(((flux[good] - mu) * np.sqrt(w)) ** 2))
    gate["chi2_constant"] = chi2_const
    real_signal = (gate.get("raw_chi2_red", 0) >= 2.5) and (gate.get("n_snr5", 0) >= 2)
    if not real_signal:
        label = "ARTIFACT"
    elif not df.empty:
        best = df.iloc[0]
        red_best = best.chi2 / max(best.n, 1)
        gate["chi2_red_best_model"] = float(red_best)
        if red_best > 3.0:
            label = "ARTIFACT"          # no physical model describes the data
        else:
            ia_bic = df[df.family == "Ia"]["bic"].min()
            non_ia = df[df.family != "Ia"]["bic"].min()
            if best.family == "Ia" and (non_ia - ia_bic) > 6:
                label = ("STRONG_Z10_SNIA_CANDIDATE" if 8 <= best.z <= 12
                         else "STRONG_HIGHZ_SNIA_CANDIDATE")
            elif best.family in ("AGN", "exotic"):
                label = "AGN_OR_TDE"
            else:
                label = "HIGHZ_NON_IA_TRANSIENT"
    gate["label"] = label

    # plots
    plots.lightcurve_plot(lc, out=os.path.join(outdir, "lightcurve.png"),
                          title=title or host_id)
    if not df.empty:
        plots.leaderboard_plot(df, out=os.path.join(outdir, "leaderboard.png"))
    if not pz.empty:
        plots.pz_plot(pz, out=os.path.join(outdir, "pz.png"))

    # report
    lines = [f"# {host_id}", ""]
    if title:
        lines += [title, ""]
    lines += [f"**Label: `{label}`**", ""]
    lines += ["## Systematics gate (raw, un-subtracted host photometry)", ""]
    for k, v in gate.items():
        lines.append(f"- `{k}` = {v}")
    lines += ["", "## Difference-photometry epochs", "",
              lc[["expstart", "exptime", "snr", "amp_njy", "raw_njy", "raw_err_njy",
                  "assoc"]].to_markdown(index=False), ""]
    if not df.empty:
        lines += ["## Model arena (flat redshift prior, amplitude analytic)", "",
                  df.head(12).to_markdown(index=False), ""]
    if not pz.empty:
        p = pz["pz"].to_numpy()
        p810 = float(p[(pz.z >= 8) & (pz.z <= 12)].sum())
        pgt3 = float(p[pz.z > 3].sum())
        plt4 = float(p[pz.z < 4].sum())
        lines += ["## Redshift posterior (flat prior)", "",
                  f"- P(8 <= z <= 12) = {p810:.3f}",
                  f"- P(z > 3)       = {pgt3:.3f}",
                  f"- P(z < 4)       = {plt4:.3f} (dusty/low-z impostor)", ""]
    lines += ["## Figures", "",
              "![lightcurve](lightcurve.png)"]
    if not df.empty:
        lines += ["", "![leaderboard](leaderboard.png)"]
    if not pz.empty:
        lines += ["", "![pz](pz.png)"]
    with open(os.path.join(outdir, "REPORT.md"), "w") as fh:
        fh.write("\n".join(lines))
    return gate, df, pz


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="logs/hostlc_GOODS-S_F444W.csv")
    ap.add_argument("--host", required=True)
    ap.add_argument("--title", default="")
    ap.add_argument("--outdir", default=None)
    args = ap.parse_args()
    lc = load_lc(args.tag, args.host)
    if lc.empty:
        print("host not found")
        return
    gate, df, pz = run(lc, args.host, outdir=args.outdir, title=args.title)
    print(gate)
    if not df.empty:
        print(df.head(8)[["model", "family", "z", "chi2", "bic", "dbic"]].to_string(index=False))


if __name__ == "__main__":
    main()
