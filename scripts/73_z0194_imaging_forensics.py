"""STEP 2 — z0194 imaging forensics: quiet/bright/difference images, centroid.

Builds 2022-quiet, 2023-bright and difference stacks in F277W, F356W and F444W
from the DJA per-epoch mosaics, writes zscale PNGs, and measures the centroid of
the *excess* relative to the host nucleus (an off-nuclear excess kills AGN/TDE;
a nuclear excess favours them).
"""
import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import hosts, img  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.visualization import ZScaleInterval  # noqa: E402


def gauss_centroid(d, x0, y0, r=4.0, iters=5):
    """Iterative Gaussian-weighted centroid inside radius r (pixels)."""
    ny, nx = d.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    x, y = float(x0), float(y0)
    for _ in range(iters):
        m = np.hypot(xx - x, yy - y) <= r
        w = np.where(m, np.nan_to_num(d, nan=0.0), 0.0)
        w = np.clip(w, 0, None)
        tot = w.sum()
        if tot <= 0:
            return np.nan, np.nan, np.nan
        x = float((w * xx).sum() / tot)
        y = float((w * yy).sum() / tot)
    return x, y, float(tot)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--filters", default="F277W,F356W,F444W")
    ap.add_argument("--outdir", default="candidates/z0194_z8.22_transient")
    ap.add_argument("--pix", type=float, default=0.04)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    host = pd.DataFrame([dict(host_id="z0194", ra=args.ra, dec=args.dec)])
    summary = {}
    for filt in [f.strip().upper() for f in args.filters.split(",")]:
        ep = hosts.run_field_cutouts("z0194", args.ra, args.dec, host, filt,
                                     size_arcsec=8.0, min_exptime=300)
        if ep is None or len(ep) == 0:
            print(f"[{filt}] no epochs")
            continue
        lcs = hosts.load_cutouts("z0194", host, filt, ep, size_arcsec=8.0)
        if "z0194" not in lcs:
            print(f"[{filt}] no cutouts")
            continue
        lc = lcs["z0194"]
        t = np.array([l["expstart"] for l in lc])
        quiet = [l for l in lc if t.min() - 1 <= l["expstart"] <= t.min() + 5]
        bright = [l for l in lc if 60305 <= l["expstart"] <= 60315]
        if not quiet or not bright:
            print(f"[{filt}] missing quiet/bright groups "
                  f"(quiet={len(quiet)}, bright={len(bright)})")
            continue
        def stack(group):
            num = np.zeros_like(group[0]["sci"], dtype=float)
            den = np.zeros_like(num)
            for g in group:
                w = np.clip(g["wht"], 0, None)
                num += np.nan_to_num(g["sci"]) * w
                den += w
            return np.where(den > 0, num / np.maximum(den, 1e-30), np.nan), den
        q, qw = stack(quiet)
        b, bw = stack(bright)
        diff = b - q
        ny, nx = q.shape
        cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
        # host centroid from the quiet image
        hx, hy, hflux = gauss_centroid(q, cx, cy, r=4.0)
        # excess centroid from the difference image
        ex, ey, eflux = gauss_centroid(diff, cx, cy, r=4.0)
        # noise of the difference image
        sig = img.mad_sigma(diff[np.isfinite(diff)])
        off_mas = float(np.hypot(ex - hx, ey - hy) * args.pix * 1000) if np.isfinite(ex) else np.nan
        summary[filt] = dict(n_quiet=len(quiet), n_bright=len(bright),
                             quiet_epochs=[float(x["expstart"]) for x in quiet],
                             bright_epochs=[float(x["expstart"]) for x in bright],
                             host_x=hx, host_y=hy, excess_x=ex, excess_y=ey,
                             offset_mas=off_mas, diff_rms=float(sig),
                             excess_flux=float(eflux), host_flux=float(hflux))
        # --- PNGs ---
        fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.4))
        for ax, (d, ttl) in zip(axes, [(q, f"{filt} quiet 2022"), (b, f"{filt} bright 2023-11"),
                                       (diff, f"{filt} bright - quiet")]):
            lo, hi = ZScaleInterval().get_limits(d[np.isfinite(d)])
            if d is diff:
                v = np.nanpercentile(np.abs(diff[np.isfinite(diff)]), 99)
                ax.imshow(d, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
            else:
                ax.imshow(d, origin="lower", cmap="viridis", vmin=lo, vmax=hi)
            ax.plot([hx], [hy], "+", color="w", ms=10, mew=1.0)
            if np.isfinite(ex) and d is diff:
                ax.plot([ex], [ey], "o", mfc="none", mec="lime", ms=11, mew=1.2)
            ax.set_title(ttl, fontsize=8)
            ax.set_xticks([]); ax.set_yticks([])
        fig.suptitle(f"z0194 (z_spec=8.22)  offset = {off_mas:.0f} mas", fontsize=9)
        fig.tight_layout()
        png = os.path.join(args.outdir, f"stamps_{filt}.png")
        fig.savefig(png, dpi=150)
        plt.close(fig)
        print(f"[{filt}] quiet {len(quiet)} ep, bright {len(bright)} ep, "
              f"host ({hx:.1f},{hy:.1f}) excess ({ex:.1f},{ey:.1f}) "
              f"offset {off_mas:.0f} mas, diff rms {sig:.4f} -> {png}")
    with open(os.path.join(args.outdir, "imaging_forensics.json"), "w") as fh:
        json.dump(summary, fh, indent=2, default=float)
    print("\nwrote", os.path.join(args.outdir, "imaging_forensics.json"))


if __name__ == "__main__":
    main()
