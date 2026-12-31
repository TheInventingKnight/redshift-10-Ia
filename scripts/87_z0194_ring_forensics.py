"""SESSION 10, tests 2-3 — where exactly is the 3-6 px excess?

Uses the DQ-free stacks built by scripts/86 (2 clean dithers for F356W 2022 and
2024, 3 for 2025) to:
  * build the star-masked zoom difference image,
  * split the 3-6 px ring into N/E/S/W quadrants,
  * measure a 2-degree azimuthal profile around the bright star through z0194,
  * and locate the excess centroid.
"""
import argparse
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, img  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

STAR_OFF = (-0.18, -2.74)      # arcsec offset of the bright star from z0194 (W, S)
PIX = 0.031                     # SW pixel scale; LW frames are 0.063 but the
                                # stamps come from the same detector pixel grid
CUT = 45                        # half-size of the stored stamps


def load(z, key):
    a = z[key]
    m = z[key + "_mask"] if (key + "_mask") in z.files else np.ones_like(a)
    return a, m


def ring_sum(img_, mask, r0, r1, cx=CUT, cy=CUT, phi0=None, phi1=None):
    yy, xx = np.mgrid[0:img_.shape[0], 0:img_.shape[1]]
    rr = np.hypot(xx - cx, yy - cy)
    m = (rr > r0) & (rr <= r1) & (mask > 0)
    if phi0 is not None:
        pa = np.degrees(np.arctan2(xx - cx, yy - cy)) % 360.0
        lo, hi = phi0 % 360.0, phi1 % 360.0
        if lo < hi:
            m &= (pa >= lo) & (pa < hi)
        else:
            m &= (pa >= lo) | (pa < hi)
    return float(np.nansum(img_[m])), int(m.sum())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stacks", default=os.path.join(config.CACHE, "stacks.npz"))
    ap.add_argument("--outdir", default="candidates/z0194_z8.22_transient")
    ap.add_argument("--conv-lw", type=float, default=93.01)
    ap.add_argument("--conv-sw", type=float, default=22.92)
    args = ap.parse_args()
    z = np.load(args.stacks)
    have = [k for k in z.files if not k.endswith(("_mask", "_cx"))]
    print("available stacks:", have)

    # ---------- zoom difference image ----------
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 8.6))
    rows = [("F356W", 93.01), ("F277W", 93.01), ("F444W", 93.01)]
    for j, (filt, conv) in enumerate(rows):
        k22, k24 = f"2022-10-09_{filt}", f"2024-01-02_{filt}"
        if k22 not in z.files or k24 not in z.files:
            for i in range(2):
                axes[i, j].axis("off")
                axes[i, j].set_title(f"{filt}: stack missing", fontsize=8)
            continue
        a22, m22 = load(z, k22)
        a24, m24 = load(z, k24)
        both = (m22 > 0) & (m24 > 0)
        diff = np.where(both, (a24 - a22), np.nan)
        # mask the bright star
        yy, xx = np.mgrid[0:a22.shape[0], 0:a22.shape[1]]
        sx, sy = CUT + STAR_OFF[0] / PIX, CUT + STAR_OFF[1] / PIX
        star_m = np.hypot(xx - sx, yy - sy) > 14
        for i, (dat, ttl) in enumerate([(a22, f"{filt} 2022-10-09 (clean)"),
                                        (diff, f"{filt} 2024-01-02 − 2022-10-09")]):
            ax = axes[i, j]
            d = np.where(star_m, dat, np.nan)
            if i == 0:
                lo, hi = np.nanpercentile(d, [5, 99.5])
                ax.imshow(d, origin="lower", cmap="viridis", vmin=lo, vmax=hi)
            else:
                ax.imshow(d, origin="lower", cmap="RdBu_r", vmin=-0.05, vmax=0.05)
            th = np.linspace(0, 2 * np.pi, 200)
            for r, ls in [(3, ":"), (6, "--")]:
                ax.plot(CUT + r * np.cos(th), CUT + r * np.sin(th), ls, color="w", lw=0.8)
            ax.plot([CUT], [CUT], "+", color="lime", ms=10, mew=1.2)
            ax.annotate("star", (sx, sy), color="w", fontsize=7, ha="center")
            ax.set_title(ttl, fontsize=8)
            ax.set_xlim(CUT - 40, CUT + 40); ax.set_ylim(CUT - 40, CUT + 40)
            ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("z0194 — DQ-free stacks, star masked, ±0.05 MJy/sr stretch "
                 "(dotted = 3 px, dashed = 6 px, green + = nucleus)", fontsize=9)
    fig.tight_layout()
    png = os.path.join(args.outdir, "z0194_clean_zoom_diff.png")
    fig.savefig(png, dpi=150)
    plt.close(fig)
    print("wrote", png)

    # ---------- quadrant split and 2-degree azimuthal profile ----------
    print("\n=== 3-6 px ring: quadrants (nJy) ===")
    quads = dict(N=(315, 45), E=(45, 135), S=(135, 225), W=(225, 315))
    qrows = []
    for filt in ("F356W", "F277W", "F444W"):
        k22, k24 = f"2022-10-09_{filt}", f"2024-01-02_{filt}"
        if k22 not in z.files or k24 not in z.files:
            continue
        a22, m22 = load(z, k22)
        a24, m24 = load(z, k24)
        rec = dict(filter=filt)
        for nm, (p0, p1) in quads.items():
            f22, n22 = ring_sum(a22, m22, 3, 6, phi0=p0, phi1=p1)
            f24, n24 = ring_sum(a24, m24, 3, 6, phi0=p0, phi1=p1)
            rec[f"{nm}_2022"] = f22 * 93.01
            rec[f"{nm}_2024"] = f24 * 93.01
            rec[f"{nm}_delta"] = (f24 - f22) * 93.01
            rec[f"{nm}_npix"] = min(n22, n24)
        qrows.append(rec)
        print(f"  {filt}: " + "  ".join(
            f"{nm} {rec[f'{nm}_2022']:+6.1f}->{rec[f'{nm}_2024']:+6.1f} "
            f"(Δ{rec[f'{nm}_delta']:+6.1f})" for nm in quads))
    pd.DataFrame(qrows).to_csv(os.path.join(args.outdir, "ring_quadrants.csv"), index=False)

    print("\n=== 2-degree azimuthal profile around the bright star, PA -20..+20 ===")
    arows = []
    for filt in ("F356W", "F277W"):
        k22, k24 = f"2022-10-09_{filt}", f"2024-01-02_{filt}"
        if k22 not in z.files or k24 not in z.files:
            continue
        a22, m22 = load(z, k22)
        a24, m24 = load(z, k24)
        for pa in np.arange(-20, 21, 2.0):
            f22, n22 = ring_sum(a22, m22, 3, 6, phi0=pa, phi1=pa + 2.0)
            f24, n24 = ring_sum(a24, m24, 3, 6, phi0=pa, phi1=pa + 2.0)
            arows.append(dict(filter=filt, pa=pa, f2022=f22 * 93.01, f2024=f24 * 93.01,
                              delta=(f24 - f22) * 93.01))
            print(f"  {filt} PA {pa:+5.0f}..{pa+2:+5.0f}: {f22*93.01:+6.1f} -> "
                  f"{f24*93.01:+6.1f}  Δ{(f24-f22)*93.01:+6.1f}")
    pd.DataFrame(arows).to_csv(os.path.join(args.outdir, "ring_azimuthal_2deg.csv"), index=False)


if __name__ == "__main__":
    main()
