"""SESSION 5, tests 2 and 4 — diffraction-spike geometry and PSF shape of z0194.

(2) wide-field 200x200 px stamps (quiet / bright / difference) with the JWST
    hexagonal-aperture spike rays drawn from the bright star 2" away, rotated by
    the epoch's roll angle PA_V3;
(4) curve of growth and 2D-Gaussian shape of the difference-image excess compared
    with the empirical field-star PSF, and the angle between the excess and the
    bright-star vector.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src import config, hosts, img  # noqa: E402
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from astropy.visualization import ZScaleInterval  # noqa: E402


def load_lcs(ra, dec, filt, size=8.0):
    host = pd.DataFrame([dict(host_id="z0194", ra=ra, dec=dec)])
    ep = hosts.run_field_cutouts("z0194", ra, dec, host, filt, size_arcsec=size,
                                 min_exptime=300)
    if ep is None or len(ep) == 0:
        return []
    lcs = hosts.load_cutouts("z0194", host, filt, ep, size_arcsec=size)
    return lcs.get("z0194", [])


def stack(group):
    num = np.zeros_like(group[0]["sci"], dtype=float)
    den = np.zeros_like(num)
    for g in group:
        w = np.clip(g["wht"], 0, None)
        num += np.nan_to_num(g["sci"]) * w
        den += w
    return np.where(den > 0, num / np.maximum(den, 1e-30), np.nan)


def gauss2d_fit(d, x0, y0, half=12):
    """Fit a 2D Gaussian + constant to the excess; return FWHM, ellipticity, PA."""
    from scipy.optimize import curve_fit
    ny, nx = d.shape
    xi, yi = int(round(x0)), int(round(y0))
    y0_, y1_ = max(0, yi - half), min(ny, yi + half + 1)
    x0_, x1_ = max(0, xi - half), min(nx, xi + half + 1)
    sub = np.nan_to_num(d[y0_:y1_, x0_:x1_])
    yy, xx = np.mgrid[0:sub.shape[0], 0:sub.shape[1]]
    def f(X, A, xc, yc, sx, sy, theta, c):
        x, y = X
        ct, st = np.cos(theta), np.sin(theta)
        xr = (x - xc) * ct + (y - yc) * st
        yr = -(x - xc) * st + (y - yc) * ct
        return A * np.exp(-(xr ** 2 / (2 * sx ** 2) + yr ** 2 / (2 * sy ** 2))) + c
    p0 = [np.nanmax(sub) - np.nanmedian(sub), sub.shape[1] / 2, sub.shape[0] / 2,
          1.5, 1.5, 0.0, np.nanmedian(sub)]
    try:
        popt, _ = curve_fit(f, np.vstack([xx.ravel(), yy.ravel()]), sub.ravel(),
                            p0=p0, maxfev=40000)
    except Exception:
        return None
    A, xc, yc, sx, sy, th, c = popt
    sx, sy = abs(sx), abs(sy)
    fwhm = 2.3548 * np.sqrt(sx * sy)
    ell = (max(sx, sy) - min(sx, sy)) / max(sx, sy)
    return dict(A=float(A), xc=float(xc + x0_), yc=float(yc + y0_),
                sx=float(sx), sy=float(sy), fwhm_px=float(fwhm), ell=float(ell),
                pa_deg=float(np.degrees(th)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ra", type=float, default=53.135694)
    ap.add_argument("--dec", type=float, default=-27.838839)
    ap.add_argument("--filter", default="F356W")
    ap.add_argument("--pav3", type=float, default=52.03)
    ap.add_argument("--outdir", default="candidates/z0194_z8.22_transient")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    lc = load_lcs(args.ra, args.dec, args.filter)
    if not lc:
        print("no cutouts")
        return
    t = np.array([l["expstart"] for l in lc])
    quiet = [l for l in lc if t.min() - 1 <= l["expstart"] <= t.min() + 5]
    bright = [l for l in lc if 60305 <= l["expstart"] <= 60315]
    q, b = stack(quiet), stack(bright)
    diff = b - q
    ny, nx = q.shape
    cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0

    # --- brightest star within 4" (100 px) of the host ---
    from scipy import ndimage as ndi
    work = np.nan_to_num(q)
    sub = work.copy()
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - cx, yy - cy)
    sub[rr < 6] = 0.0                     # mask the host itself
    sm = ndi.gaussian_filter(sub, 1.0)
    j = np.unravel_index(np.argmax(sm), sm.shape)
    star_x, star_y = float(j[1]), float(j[0])
    star_peak = float(np.nanmax(q[int(star_y) - 3:int(star_y) + 4,
                                  int(star_x) - 3:int(star_x) + 4]))
    sep_px = float(np.hypot(star_x - cx, star_y - cy))
    sep_arcsec = sep_px * 0.04
    # position angle of z0194 as seen from the star (east of north)
    dxx = (cx - star_x) * 0.04
    dyy = (cy - star_y) * 0.04
    pa_star_to_host = float(np.degrees(np.arctan2(dxx, dyy)) % 360.0)
    pa_host_to_star = float((pa_star_to_host + 180.0) % 360.0)

    print(f"bright star at pixel ({star_x:.1f},{star_y:.1f}), peak {star_peak:.2f} MJy/sr, "
          f"separation {sep_arcsec:.2f}\"")
    print(f"PA (N->E) from star to z0194 = {pa_star_to_host:.1f} deg; "
          f"host->star = {pa_host_to_star:.1f} deg; epoch PA_V3 = {args.pav3:.1f} deg")
    print(f"host->star minus PA_V3 = {pa_host_to_star - args.pav3:+.1f} deg "
          f"(mod 60: {np.mod(pa_host_to_star - args.pav3, 60.0):.1f} deg)")

    # --- wide stamps with spike rays ---
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.6))
    rays = [args.pav3 + k * 60.0 for k in range(6)] + [args.pav3 + 30.0, args.pav3 + 150.0]
    for ax, (d, ttl) in zip(axes, [(q, "quiet 2022-10-01"), (b, "bright 2023-11-26"),
                                   (diff, "bright - quiet")]):
        if d is diff:
            v = np.nanpercentile(np.abs(diff[np.isfinite(diff)]), 99.5)
            ax.imshow(d, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
        else:
            lo, hi = ZScaleInterval().get_limits(d[np.isfinite(d)])
            ax.imshow(d, origin="lower", cmap="viridis", vmin=lo, vmax=hi)
        L = 95
        for k, ang in enumerate(rays):
            a = np.radians(ang)
            # image y increases upward in display; PA is measured from north
            dx, dy = np.sin(a), np.cos(a)
            ax.plot([star_x, star_x + L * dx], [star_y, star_y + L * dy],
                    ls="-" if k < 6 else "--", lw=0.8,
                    color="cyan" if k < 6 else "orange", alpha=0.8)
        ax.plot([star_x], [star_y], "*", color="yellow", ms=13, mec="k", mew=0.5)
        ax.plot([cx], [cy], "+", color="w", ms=12, mew=1.2)
        ax.set_title(f"{args.filter} {ttl}", fontsize=9)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle(f"z0194 + bright star ({sep_arcsec:.2f}\" away) with JWST spike rays "
                 f"at PA_V3={args.pav3:.0f} deg (cyan: hex, orange dashed: struts)", fontsize=9)
    fig.tight_layout()
    png = os.path.join(args.outdir, "z0194_wide_spike_check.png")
    fig.savefig(png, dpi=150)
    plt.close(fig)
    print("wrote", png)

    # --- curve of growth and PSF shape ---
    ex = gauss2d_fit(diff, cx, cy)
    # field-star PSF from the quiet image
    st = gauss2d_fit(q, star_x, star_y, half=8)
    res = dict(sep_arcsec=sep_arcsec, star_peak=star_peak,
               pa_star_to_host=pa_star_to_host, pa_host_to_star=pa_host_to_star,
               pav3=args.pav3, excess_fit=ex, star_fit=st,
               star_minus_pav3_deg=float(pa_host_to_star - args.pav3))
    radii = np.arange(1, 16)
    yy, xx = np.mgrid[0:ny, 0:nx]
    def growth(d, x0, y0):
        rr = np.hypot(xx - x0, yy - y0)
        out = []
        for r in radii:
            m = rr <= r
            out.append(float(np.nansum(np.where(m, d, 0.0))))
        return np.array(out)
    g_host = growth(diff, cx, cy)
    g_ex = growth(diff, ex["xc"], ex["yc"]) if ex else np.full(len(radii), np.nan)
    g_star = growth(q, star_x, star_y)
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    ax[0].plot(radii, g_host, "o-", label="excess @ host nucleus")
    ax[0].plot(radii, g_ex, "s-", label="excess @ excess centroid")
    ax[0].plot(radii, g_star / max(g_star[-1], 1e-30) * max(g_host[-1], 1e-30),
               "k--", label="field star (scaled)")
    ax[0].set_xlabel("aperture radius [px]"); ax[0].set_ylabel("cumulative flux")
    ax[0].legend(fontsize=7); ax[0].set_title("curve of growth", fontsize=9)
    if ex:
        v = np.nanpercentile(np.abs(diff[np.isfinite(diff)]), 99.5)
        ax[1].imshow(diff, origin="lower", cmap="RdBu_r", vmin=-v, vmax=v)
        th = np.linspace(0, 2 * np.pi, 100)
        for s in (1, 2):
            ax[1].plot(ex["xc"] + s * ex["sx"] * np.cos(th), ex["yc"] + s * ex["sy"] * np.sin(th),
                       "lime", lw=1)
        ax[1].plot([ex["xc"]], [ex["yc"]], "o", mfc="none", mec="lime", ms=12)
        ax[1].set_xlim(ex["xc"] - 25, ex["xc"] + 25); ax[1].set_ylim(ex["yc"] - 25, ex["yc"] + 25)
        ax[1].set_title(f"excess FWHM {ex['fwhm_px']:.2f} px ({ex['fwhm_px']*40:.0f} mas), "
                        f"ell {ex['ell']:.2f}", fontsize=9)
        ax[1].set_xticks([]); ax[1].set_yticks([])
    fig.tight_layout()
    png2 = os.path.join(args.outdir, "z0194_psf_shape_check.png")
    fig.savefig(png2, dpi=150)
    plt.close(fig)
    print("wrote", png2)
    with open(os.path.join(args.outdir, "spike_geometry.json"), "w") as fh:
        json.dump(res, fh, indent=2, default=float)
    print(json.dumps(res, indent=2, default=float))


if __name__ == "__main__":
    main()
