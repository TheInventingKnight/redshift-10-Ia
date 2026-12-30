"""Diagnostic figures for candidates, validation and light curves."""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.visualization import ZScaleInterval, ImageNormalize  # noqa: E402


def zscale(ax, data, title="", cmap="viridis", percent=None):
    d = np.asarray(data, float)
    finite = np.isfinite(d)
    if finite.sum() < 10:
        ax.set_title(title)
        ax.axis("off")
        return
    v = d[finite]
    norm = ImageNormalize(vmin=np.percentile(v, 1) if percent is None else percent[0],
                          vmax=np.percentile(v, 99) if percent is None else percent[1])
    im = ax.imshow(d, origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_title(title, fontsize=8)
    ax.set_xticks([])
    ax.set_yticks([])
    return im


def epoch_montage(stamps_diffs, candidate=None, out="plots/montage.png", nshow=6):
    """Epoch science / difference montage around a position."""
    n = min(nshow, len(stamps_diffs))
    fig, axes = plt.subplots(2, n, figsize=(2.1 * n, 4.6))
    for i in range(n):
        s = stamps_diffs[i]
        zscale(axes[0, i], s["sci"], f"{s['expstart']:.0f}\n{s['exptime']:.0f}s")
        zscale(axes[1, i], s["diff"], "diff", cmap="RdBu_r", percent=(-1, 1))
        if candidate is not None:
            for ax in (axes[0, i], axes[1, i]):
                ax.plot([candidate["x"]], [candidate["y"]], "o", ms=8, mfc="none",
                        mec="lime" if i % 2 == 0 else "yellow", mew=1.2)
    fig.tight_layout()
    fig.savefig(out, dpi=130)
    plt.close(fig)
    return out


def lightcurve_plot(lc, model_curves=None, out="plots/lightcurve.png", title=""):
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax[0].errorbar(lc["expstart"], lc["amp_njy"], yerr=np.abs(lc["amp_njy"] / lc["snr"]),
                   fmt="o", ms=5, capsize=2, label="PSF-matched difference", zorder=4)
    if "raw_njy" in lc:
        ax[0].errorbar(lc["expstart"], lc["raw_njy"], yerr=lc["raw_err_njy"], fmt="s", ms=4,
                       mfc="none", capsize=2, label="raw host aperture", alpha=0.8)
    ax[0].axhline(0, c="k", lw=0.7)
    ax[0].set_xlabel("MJD")
    ax[0].set_ylabel("flux [nJy]")
    ax[0].legend(fontsize=7)
    ax[0].set_title(title, fontsize=9)
    if model_curves:
        for name, (t, f, style) in model_curves.items():
            ax[0].plot(t, f, style, lw=1.2, label=name)
        ax[0].legend(fontsize=6)
    ax[1].errorbar(lc["expstart"], lc["snr"], yerr=1.0, fmt="o", ms=5, capsize=2)
    ax[1].axhline(0, c="k", lw=0.7)
    ax[1].axhline(5, c="r", ls=":", lw=0.8)
    ax[1].axhline(-5, c="r", ls=":", lw=0.8)
    ax[1].set_xlabel("MJD")
    ax[1].set_ylabel("matched-filter S/N")
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    return out


def leaderboard_plot(df, out="plots/leaderboard.png", top=10):
    d = df.sort_values("bic").head(top)
    fig, ax = plt.subplots(figsize=(6.5, 0.32 * len(d) + 1.2))
    labels = [f"{r.model}  z={r.z:.1f}" for r in d.itertuples()]
    ax.barh(range(len(d)), d["dbic"], color=[
        "#2b8cbe" if f.startswith("Ia") else "#bdbdbd" for f in d["family"]])
    ax.set_yticks(range(len(d)))
    ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis()
    ax.set_xlabel(r"$\Delta$BIC (relative to best)")
    ax.set_title("model leaderboard (lower = better)", fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    return out


def sed_plot(flux_njy, err, bands, out="plots/sed.png", models=None, title=""):
    x = np.arange(len(bands))
    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    ax.errorbar(x, flux_njy, yerr=err, fmt="o", color="k", capsize=2, label="measured")
    for name, mf in (models or {}).items():
        ax.plot(x, mf, "-s", ms=3, lw=1.0, label=name)
    ax.axhline(0, c="gray", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(bands, rotation=45, fontsize=8)
    ax.set_ylabel("flux density [nJy]")
    ax.legend(fontsize=7)
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    return out


def pz_plot(pz_df, out="plots/pz.png", title="flat-prior P(z)"):
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    ax.step(pz_df["z"], pz_df["pz"], where="mid", color="C0")
    ax.fill_between(pz_df["z"], pz_df["pz"], step="mid", alpha=0.25, color="C0")
    ax.axvspan(8, 12, color="0.85", zorder=0, label="z = 8-12")
    ax.set_xlabel("redshift")
    ax.set_ylabel("P(z)")
    ax.legend(fontsize=7)
    ax.set_title(title, fontsize=9)
    fig.tight_layout()
    fig.savefig(out, dpi=140)
    plt.close(fig)
    return out
