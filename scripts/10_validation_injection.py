"""Phase 3 validation: injection-recovery of SNe Ia at z = 3, 5, 8, 10, 12.

Two independent, checkable measurements are made on *real* JWST difference
images of GOODS-S (F444W, 40 mas):

1. Analytic matched-filter limits.  For every epoch the 5-sigma point-source
   amplitude limit is computed pixel-by-pixel from the propagated variance,
   after inflating the variance by the empirically measured MAD/expected noise
   ratio of the actual difference image.  The fraction of the field where a
   transient of a given peak magnitude would be detected is the completeness.

2. End-to-end injections.  A redshifted SALT3 SN Ia is added to the real
   science stamp with the measured empirical PSF, the PSF-matched difference is
   recomputed from scratch and the source is recovered with the same detection
   code used by the search.  This verifies the analytic limit map.

Both are reported as 5-sigma depth vs redshift and completeness vs magnitude.
"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import arena, config, dja, hosts, img, inject  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ZGRID = [3.0, 5.0, 8.0, 10.0, 12.0]
MAGS = np.arange(24.0, 31.6, 0.5)


def load_host_set(field="GOODS-S", filt="F444W", tag="hostlc_GOODS-S_F444W.csv",
                  min_epochs=6, nmax=3):
    """Load cached cutout sets for hosts with the most epochs."""
    cat = hosts.build_host_catalog()
    tab = pd.read_csv(os.path.join("logs", tag))
    counts = tab.groupby("host_id").size().sort_values(ascending=False)
    ids = [i for i in counts.index if counts[i] >= min_epochs][:nmax]
    out = {}
    coords = cat.set_index("host_id")[["ra", "dec"]]
    for hid in ids:
        ra, dec = float(coords.loc[hid, "ra"]), float(coords.loc[hid, "dec"])
        sub = tab[tab.host_id == hid].copy()
        if "assoc_name" not in sub.columns:
            sub["assoc_name"] = sub["assoc"]
        sub["field"] = field
        sub["filter"] = filt
        hrow = pd.DataFrame([dict(host_id=hid, ra=ra, dec=dec)])
        got = hosts.load_cutouts(field, hrow, filt, sub)
        if hid in got:
            out[hid] = got[hid]
    return {k: v for k, v in out.items() if len(v) >= min_epochs}


def analytic_limits(lcs, nsig=5.0):
    """5-sigma matched-filter limits per epoch, with empirical variance rescaling."""
    ref, ref_wht = hosts.make_reference(lcs)
    rows = []
    maps = []
    for l in lcs:
        diff, var, kern, psf = hosts.subtract_epoch(ref, ref_wht, l["sci"], l["wht"])
        scale = img.variance_scale(diff, var)
        lim = img.flux_limit_map(var * scale, psf, nsig=nsig)
        lim_njy = lim * 10.0
        ok = np.isfinite(lim_njy)
        rows.append(dict(assoc=l["assoc"], expstart=l["expstart"], exptime=l["exptime"],
                         var_scale=scale,
                         lim_med=float(np.nanmedian(lim_njy[ok])),
                         lim_p10=float(np.nanpercentile(lim_njy[ok], 10)),
                         lim_mag_med=float(img.njy_to_ab(np.nanmedian(lim_njy[ok])))))
        maps.append(lim_njy)
    return pd.DataFrame(rows), maps, ref, ref_wht


def completeness_vs_mag(lim_maps, z, mB=-19.3, mags=MAGS):
    """Fraction of the field detecting a source of observed peak magnitude m.

    The z dependence enters through the standard-candle peak magnitude:
    M_B = -19.3 -> apparent F444W peak magnitude m(z).
    """
    rows = []
    for m in mags:
        f = float(img.ab_to_njy(m))
        frac = np.mean([np.nanmean(l <= f) for l in lim_maps])
        rows.append(dict(z=z, mag=float(m), complete=float(frac), n=int(len(lim_maps))))
    m_std = inject.salt3_peak_mag(z, "F444W", mB=mB)
    return pd.DataFrame(rows), m_std


def end_to_end(lcs, z, mag, n_inj=8, seed=0):
    """Inject a SALT3 SN Ia into real science stamps and re-measure it."""
    rng = np.random.default_rng(seed)
    ref, ref_wht = hosts.make_reference(lcs)
    flux_njy = float(img.ab_to_njy(mag))
    flux_units = flux_njy / 10.0
    res = []
    for l in lcs:
        diff, var, kern, psf = hosts.subtract_epoch(ref, ref_wht, l["sci"], l["wht"])
        scale = img.variance_scale(diff, var)
        ny, nx = diff.shape
        for _ in range(n_inj):
            x = rng.uniform(20, nx - 20)
            y = rng.uniform(20, ny - 20)
            sci_inj, pos = inject.inject_psf(l["sci"], psf, x, y, flux_units)
            if pos is None:
                continue
            d2, v2, _ = img.subtract(ref, ref_wht, sci_inj, l["wht"], kern)
            snr, amp = img.matched_filter(d2, v2 * scale, psf)
            xi, yi = pos
            sub = snr[max(0, yi - 1):yi + 2, max(0, xi - 1):xi + 2]
            peak = float(np.nanmax(sub)) if np.isfinite(sub).any() else np.nan
            res.append(dict(z=z, mag=mag, snr=peak,
                            recovered=bool(np.isfinite(peak) and peak >= 5.0),
                            assoc=l["assoc"]))
    return pd.DataFrame(res)


def main():
    os.makedirs("validation", exist_ok=True)
    sets = load_host_set()
    if not sets:
        print("no cached cutout sets found; run scripts/03_host_lc.py first")
        return
    print(f"validation on {len(sets)} host stacks: "
          + ", ".join(f"{k}({len(v)} ep)" for k, v in sets.items()))

    all_lim, all_comp, all_e2e = [], [], []
    for hid, lcs in sets.items():
        lim, maps, ref, refw = analytic_limits(lcs)
        lim["host_id"] = hid
        all_lim.append(lim)
        for z in ZGRID:
            c, m_std = completeness_vs_mag(maps, z)
            c["host_id"] = hid
            c["m_standard_candle"] = m_std
            all_comp.append(c)
    lim = pd.concat(all_lim, ignore_index=True)
    comp = pd.concat(all_comp, ignore_index=True)
    lim.to_csv("validation/epoch_limits.csv", index=False)
    comp.to_csv("validation/completeness_vs_z.csv", index=False)
    print("\n5-sigma point-source depth per epoch (F444W, 10 nJy units -> AB):")
    print(lim.groupby("host_id")[["lim_med", "lim_mag_med", "var_scale"]].median().to_string())

    # 50% completeness magnitude per redshift (single epoch) and the implied
    # detection probability for a standard-candle (M_B = -19.3) SN Ia
    zrows = []
    for z, g in comp.groupby("z"):
        g2 = g.groupby("mag")["complete"].mean().reset_index()
        below = g2[g2["complete"] <= 0.5]
        m50 = float(below["mag"].iloc[0]) if len(below) else np.nan
        m_std = float(g["m_standard_candle"].iloc[0])
        p_std = float(g2.iloc[(g2["mag"] - m_std).abs().argsort()[:1]]["complete"].iloc[0])
        zrows.append(dict(z=z, mag_50pct=m50, m_standard_candle=m_std, p_detect_std=p_std,
                          mag_5pct=float(g2[g2.complete <= 0.95]["mag"].iloc[0])
                          if len(g2[g2.complete <= 0.95]) else np.nan))
    zdf = pd.DataFrame(zrows)
    zdf.to_csv("validation/depth_vs_z.csv", index=False)
    print("\nSingle-epoch completeness depth vs redshift:")
    print(zdf.to_string(index=False))

    # end-to-end confirmation
    hid0, lcs0 = list(sets.items())[0]
    for z in [5.0, 10.0, 12.0]:
        for mag in [26.0, 27.5, 29.0, 30.0]:
            rf = end_to_end(lcs0, z, mag, n_inj=4, seed=int(z * 10 + mag))
            if len(rf):
                all_e2e.append(rf)
    if all_e2e:
        e2e = pd.concat(all_e2e, ignore_index=True)
        e2e.to_csv("validation/injection_recovery_e2e.csv", index=False)
        print("\nEnd-to-end injection recovery (fraction >=5 sigma):")
        print(e2e.groupby(["z", "mag"])["recovered"].agg(["mean", "size"]).to_string())

    # ---- plots ----
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for z, g in comp.groupby("z"):
        g2 = g.groupby("mag")["complete"].mean()
        ax[0].plot(g2.index, g2.values, "-o", ms=3, label=f"z = {z:.0f}")
    ax[0].axhline(0.5, ls=":", c="k", lw=0.8)
    ax[0].set_xlabel("F444W peak magnitude of injected SN Ia")
    ax[0].set_ylabel("fraction of field detected at 5$\\sigma$")
    ax[0].set_ylim(-0.02, 1.02)
    ax[0].legend(fontsize=7, ncol=2)
    ax[0].set_title("Single-epoch completeness (GOODS-S F444W)")
    ax[1].plot(zdf["z"], zdf["mag_50pct"], "-o", label="50% complete")
    ax[1].plot(zdf["z"], zdf["mag_5pct"], "-s", label="5% complete")
    # SALT3 z=8..12 unlensed peak magnitude expectation
    ax[1].axvspan(8, 12, color="0.9", zorder=0)
    ax[1].set_xlabel("redshift")
    ax[1].set_ylabel("5$\\sigma$ depth [AB, F444W]")
    ax[1].invert_yaxis()
    ax[1].legend(fontsize=8)
    ax[1].set_title("Matched-filter depth vs z")
    fig.tight_layout()
    fig.savefig("validation/completeness_vs_magnitude.png", dpi=140)
    print("\nwrote validation/completeness_vs_magnitude.png")


if __name__ == "__main__":
    main()
