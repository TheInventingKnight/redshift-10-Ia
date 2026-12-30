"""PSF-matched image subtraction, matched-filter detection and measurement.

Everything operates on the 40 mas DJA mosaic grid, in units of
10 nJy/pixel (header BUNIT ``10.0*nanoJansky``).

The subtraction kernel is an Alard-Lupton style linear decomposition of the
PSF-matching kernel onto Gaussian basis functions plus first derivatives; it is
solved by ridge-regularised least squares on high-S/N pixels.  Variance is
propagated analytically, so every difference pixel carries an honest sigma.
"""
import numpy as np
from numpy.fft import rfft2, irfft2, fftshift


# --------------------------------------------------------------------------- #
# Gaussian kernel machinery
# --------------------------------------------------------------------------- #

def gauss_kernel(shape, sigma, dx=0.0, dy=0.0, nsigma=4.0):
    """Normalised 2-D Gaussian kernel centred at (dy, dx) in kernel coords."""
    ny, nx = shape
    y = np.arange(ny) - (ny - 1) / 2.0 - dy
    x = np.arange(nx) - (nx - 1) / 2.0 - dx
    yy, xx = np.meshgrid(y, x, indexing="ij")
    g = np.exp(-(xx ** 2 + yy ** 2) / (2.0 * sigma ** 2))
    return g / g.sum()


def conv_same(img, ker):
    """Convolve image by kernel, returning the same shape (FFT based)."""
    ny, nx = img.shape
    ky, kx = ker.shape
    shp = (ny + ky - 1, nx + kx - 1)
    fy = int(2 ** np.ceil(np.log2(shp[0])))
    fx = int(2 ** np.ceil(np.log2(shp[1])))
    F = rfft2(img, (fy, fx)) * rfft2(ker, (fy, fx))
    full = irfft2(F, (fy, fx))[:shp[0], :shp[1]]
    oy, ox = ky // 2, kx // 2
    return full[oy:oy + ny, ox:ox + nx]


def build_basis(kshape, sigmas=(0.75, 1.0, 1.35, 1.8, 2.4, 3.2)):
    """Kernel basis: Gaussians with increasing width + x/y derivative terms."""
    basis = []
    for s in sigmas:
        basis.append(gauss_kernel(kshape, s))
        basis.append(gauss_kernel(kshape, s, dx=0.35) - gauss_kernel(kshape, s, dx=-0.35))
        basis.append(gauss_kernel(kshape, s, dy=0.35) - gauss_kernel(kshape, s, dy=-0.35))
    return np.array(basis, dtype=np.float64)


def solve_kernel(ref, sci, wht, kshape=(15, 15), sigmas=(0.75, 1.0, 1.35, 1.8, 2.4, 3.2),
                 thresh=3.0, ridge=1e-3, mask=None):
    """Least-squares PSF-matching kernel mapping `ref` onto `sci`.

    Only pixels significantly above the noise are used (they carry nearly all
    of the kernel information), which keeps the solve stable and fast.
    Returns (kernel, coeffs).
    """
    basis = build_basis(kshape, sigmas)
    w = np.sqrt(np.clip(wht, 0.0, None))
    if mask is not None:
        w = np.where(mask, 0.0, w)
    sig = 1.0 / np.maximum(w, 1e-12)
    # selection: bright-ish pixels plus their surroundings
    snr = sci * w
    sel = (np.abs(snr) > thresh) & (w > 0)
    if sel.sum() < 500:
        sel = sci > np.nanpercentile(sci[np.isfinite(sci)], 95)
        sel &= w > 0
    # grow selection by kernel half-size so the convolution integral is complete
    grow = kshape[0] // 2 + 1
    sel2 = np.zeros_like(sel)
    ys, xs = np.where(sel)
    ny, nx = sci.shape
    for dy in range(-grow, grow + 1):
        for dx in range(-grow, grow + 1):
            yy = np.clip(ys + dy, 0, ny - 1)
            xx = np.clip(xs + dx, 0, nx - 1)
            sel2[yy, xx] = True
    sel2 &= (w > 0)

    A = np.array([conv_same(np.nan_to_num(ref), b) for b in basis])  # (nb, ny, nx)
    www = (w ** 2)[sel2]
    b = (sci - 0.0)[sel2]
    M = np.array([a[sel2] for a in A]).T  # (npix, nb)
    # whitened normal equations + ridge
    Mw = M * np.sqrt(www)[:, None]
    bw = b * np.sqrt(www)
    lhs = Mw.T @ Mw + ridge * np.eye(M.shape[1]) * np.trace(Mw.T @ Mw) / M.shape[1]
    rhs = Mw.T @ bw
    coeffs = np.linalg.solve(lhs, rhs.astype(np.float64))
    kernel = np.tensordot(coeffs, basis, axes=(0, 0))
    return kernel, coeffs


def subtract(ref, ref_wht, sci, sci_wht, kernel):
    """PSF-matched difference image with propagated variance.

    Returns (diff, var, model) with ``model`` = ref (*) kernel.  Invalid
    (zero-weight) pixels are given ``var = -1`` so every downstream consumer
    drops them, and the reference variance is filled with its median before
    convolution to keep the FFT numerically well behaved.
    """
    s_ok = np.isfinite(sci_wht) & (sci_wht > 0)
    r_ok = np.isfinite(ref_wht) & (ref_wht > 0)
    v_s = 1.0 / np.where(s_ok, sci_wht, 1.0)
    v_r = 1.0 / np.where(r_ok, ref_wht, 1.0)
    med_s = float(np.median(v_s[s_ok])) if s_ok.any() else 1.0
    med_r = float(np.median(v_r[r_ok])) if r_ok.any() else 1.0
    vs = np.where(s_ok, v_s, med_s)
    vr = np.where(r_ok, v_r, med_r)
    model = conv_same(np.nan_to_num(ref), kernel)
    var_model = conv_same(vr, kernel ** 2)
    var = np.where(s_ok, vs + var_model, -1.0)
    diff = np.where(s_ok, sci - model, np.nan)
    return diff, var, model


# --------------------------------------------------------------------------- #
# Empirical PSF
# --------------------------------------------------------------------------- #

def find_stars(img, wht, n=60, fwhm_px=2.0, sat=None, edge=8):
    """Locate compact, isolated, high-S/N stars for PSF/kernel work."""
    from photutils.detection import DAOStarFinder
    from astropy.stats import sigma_clipped_stats
    data = np.nan_to_num(img)
    _, med, std = sigma_clipped_stats(data, sigma=3.0)
    w = np.sqrt(np.clip(wht, 0, None))
    daofind = DAOStarFinder(fwhm=fwhm_px, threshold=8.0 * std, sharpness_range=(0.3, 0.9),
                            roundness_range=(-0.8, 0.8))
    tbl = daofind(data - med)
    if tbl is None:
        return np.empty((0, 2)), np.empty(0)
    xy = np.column_stack([np.asarray(tbl["x_centroid"]), np.asarray(tbl["y_centroid"])])
    peak = np.asarray(tbl["peak"])
    ny, nx = img.shape
    ok = ((xy[:, 0] > edge) & (xy[:, 0] < nx - edge) & (xy[:, 1] > edge) & (xy[:, 1] < ny - edge))
    if sat is not None:
        ok &= peak < sat
    xy, peak = xy[ok], peak[ok]
    order = np.argsort(peak)[::-1]
    xy, peak = xy[order], peak[order]
    return xy[:n], peak[:n]


def build_psf(img, wht, xy, half=6, oversample=1):
    """Stack normalised star stamps into an empirical PSF."""
    if len(xy) == 0:
        sz = 2 * half + 1
        return gauss_kernel((sz, sz), 1.0)
    stamps, weights = [], []
    ny, nx = img.shape
    for x, y in xy:
        xi, yi = int(round(x)), int(round(y))
        if xi - half < 0 or yi - half < 0 or xi + half + 1 > nx or yi + half + 1 > ny:
            continue
        st = np.nan_to_num(img[yi - half:yi + half + 1, xi - half:xi + half + 1]).astype(float)
        ww = np.nan_to_num(wht[yi - half:yi + half + 1, xi - half:xi + half + 1])
        # sub-pixel centre-of-mass shift
        tot = st.sum()
        if tot <= 0:
            continue
        yy, xx = np.mgrid[0:st.shape[0], 0:st.shape[1]]
        cy = (st * yy).sum() / tot
        cx = (st * xx).sum() / tot
        st = shift_subpix(st, cx - half, cy - half)
        stamps.append(st / st.sum())
        weights.append(min(np.nanmax(ww), 1e4))
    if not stamps:
        sz = 2 * half + 1
        return gauss_kernel((sz, sz), 1.0)
    stamps = np.array(stamps)
    psf = np.tensordot(np.array(weights), stamps, axes=(0, 0)) / np.sum(weights)
    psf[psf < 0] = 0
    return psf / psf.sum()


def shift_subpix(arr, dx, dy):
    """Fourier shift of a small stamp."""
    ny, nx = arr.shape
    ky = np.fft.fftfreq(ny)[:, None]
    kx = np.fft.fftfreq(nx)[None, :]
    ph = np.exp(-2j * np.pi * (ky * dy + kx * dx))
    return np.real(np.fft.ifft2(np.fft.fft2(arr) * ph))


# --------------------------------------------------------------------------- #
# Detection & photometry on difference images
# --------------------------------------------------------------------------- #

def mad_sigma(x):
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def matched_filter(diff, var, psf):
    """PSF-matched filter: returns (snr map, amplitude map).

    amplitude = sum(diff/var * psf) / sum(psf^2/var)  [same units as diff]
    snr       = amplitude * sqrt(sum(psf^2/var))
    Pixels with non-positive/non-finite variance carry zero weight.
    """
    ok = np.isfinite(var) & (var > 0)
    ivar = np.where(ok, 1.0 / np.where(ok, var, 1.0), 0.0)
    num = conv_same(np.where(ok, np.nan_to_num(diff), 0.0) * ivar, psf)
    den = conv_same(ivar, psf ** 2)
    good = den > 0
    amp = np.where(good, num / np.where(good, den, 1.0), np.nan)
    snr = np.where(good, num / np.sqrt(np.where(good, den, 1.0)), np.nan)
    return snr, amp


def detect_sources(snr, flux, thresh=5.0, fwhm_px=2.0, npix_min=5):
    """Local-maximum detection on a SNR map (simple, no deblending)."""
    from scipy import ndimage as ndi
    good = np.isfinite(snr)
    work = np.where(good, snr, 0.0)
    # smooth with PSF-scale box to suppress single-pixel noise hits
    sm = ndi.gaussian_filter(work, fwhm_px / 2.355)
    maxf = ndi.maximum_filter(sm, size=int(max(3, 2 * fwhm_px)))
    peaks = (sm == maxf) & (sm >= thresh) & good
    lab, nl = ndi.label(peaks)
    out = []
    for i in range(1, nl + 1):
        yy, xx = np.where(lab == i)
        if yy.size == 0:
            continue
        j = np.argmax(sm[yy, xx])
        y, x = yy[j], xx[j]
        out.append({"x": float(x), "y": float(y), "snr": float(sm[y, x]), "flux": float(flux[y, x])})
    return out


def aperture_flux(img, var, x, y, r_ap=2.0, r_ann=(5.0, 9.0)):
    """Aperture sum with local-background subtraction and honest errors."""
    ny, nx = img.shape
    yy, xx = np.mgrid[0:ny, 0:nx]
    rr = np.hypot(xx - x, yy - y)
    ok = np.isfinite(img) & np.isfinite(var) & (var > 0)
    ap = (rr <= r_ap) & ok
    an = (rr >= r_ann[0]) & (rr <= r_ann[1]) & ok
    if ap.sum() < 3 or an.sum() < 5:
        return np.nan, np.nan
    n_ap, n_an = ap.sum(), an.sum()
    ap_sum = float(np.sum(img[ap]))
    bkg = float(np.median(img[an]))
    flux = ap_sum - bkg * n_ap
    sig_bkg = 1.4826 * np.median(np.abs(img[an] - bkg)) / np.sqrt(n_an)
    var_ap = float(np.sum(var[ap])) + (n_ap * sig_bkg) ** 2
    return flux, float(np.sqrt(max(var_ap, 1e-30)))


# AB zero point: 3631 Jy = 3.631e12 nJy = 3.631e9 * (10 nJy mosaic units)
AB_ZP_NJY = 3631.0e9


def njy_to_ab(f_njy):
    with np.errstate(invalid="ignore", divide="ignore"):
        return -2.5 * np.log10(np.asarray(f_njy, dtype=float) / AB_ZP_NJY)


def ab_to_njy(m):
    return AB_ZP_NJY * 10 ** (-0.4 * np.asarray(m, dtype=float))


def variance_scale(diff, var, sclip=5.0):
    """Empirical/Poissonian variance inflation factor from the difference image.

    PSF-matching residuals add scatter that the propagated variance does not
    know about, so every real search must rescale by the observed MAD.
    """
    ok = np.isfinite(diff) & np.isfinite(var) & (var > 0)
    if ok.sum() < 100:
        return 1.0
    mad = mad_sigma(diff[ok])
    poisson = float(np.median(np.sqrt(var[ok])))
    if not np.isfinite(mad) or poisson <= 0:
        return 1.0
    return float(max(1.0, (mad / poisson) ** 2))


def flux_limit_map(var, psf, nsig=5.0):
    """Matched-filter n-sigma amplitude limit at every pixel (same units as data)."""
    inv = np.where(np.isfinite(var) & (var > 0), var, 0.0)
    ok = inv > 0
    ivar = np.where(ok, 1.0 / np.where(ok, inv, 1.0), 0.0)
    den = conv_same(ivar, psf ** 2)
    out = np.full(den.shape, np.nan)
    good = den > 0
    out[good] = nsig / np.sqrt(den[good])
    return out


def monopole_dipole_fit(diff, var, psf, x, y, half=8, nshift=0.5):
    """Separate a true on-source monopole from a centroid-offset dipole.

    A real transient at (x, y) is a *monopole*: the difference image matches the
    PSF with no derivative terms.  An imperfectly subtracted static source
    produces a *dipole*: the residual is the derivative of the PSF along the
    centroid-offset direction.  We fit

        diff = A * PSF + Bx * dPSF/dx + By * dPSF/dy + const

    on a small stamp by linear least squares with the propagated variance, and
    report the monopole significance A/sigma_A and the dipole-to-monopole ratio
    sqrt(Bx^2 + By^2)/|A|.
    """
    ny, nx = diff.shape
    xi, yi = int(round(x)), int(round(y))
    y0, y1 = max(0, yi - half), min(ny, yi + half + 1)
    x0, x1 = max(0, xi - half), min(nx, xi + half + 1)
    if (y1 - y0) < 7 or (x1 - x0) < 7:
        return dict(mono=np.nan, mono_err=np.nan, mono_snr=np.nan, dipole_ratio=np.nan)
    d = np.nan_to_num(diff[y0:y1, x0:x1]).astype(float)
    v = np.asarray(var[y0:y1, x0:x1], float)
    ok = np.isfinite(v) & (v > 0)
    if ok.sum() < 20:
        return dict(mono=np.nan, mono_err=np.nan, mono_snr=np.nan, dipole_ratio=np.nan)

    def shift(a, dx, dy):
        return shift_subpix(a, dx, dy)

    p0 = psf
    pdx = (shift(psf, nshift, 0) - shift(psf, -nshift, 0)) / (2 * nshift)
    pdy = (shift(psf, 0, nshift) - shift(psf, 0, -nshift)) / (2 * nshift)
    hy, hx = p0.shape[0] // 2, p0.shape[1] // 2
    cy, cx = yi - y0, xi - x0
    ty0, ty1 = cy - hy, cy + hy + 1
    tx0, tx1 = cx - hx, cx + hx + 1
    if ty0 < 0 or tx0 < 0 or ty1 > d.shape[0] or tx1 > d.shape[1]:
        return dict(mono=np.nan, mono_err=np.nan, mono_snr=np.nan, dipole_ratio=np.nan)

    stamp_shape = (ty1 - ty0, tx1 - tx0)
    cols = [p0, pdx, pdy, np.ones(stamp_shape)]
    M = np.array([c.reshape(-1) for c in cols]).T
    yv = d[ty0:ty1, tx0:tx1].reshape(-1)
    w = 1.0 / v[ty0:ty1, tx0:tx1].reshape(-1)
    good = np.isfinite(w) & (w > 0)
    Mw = M[good] * np.sqrt(w[good])[:, None]
    yw = yv[good] * np.sqrt(w[good])
    try:
        coef, *_ = np.linalg.lstsq(Mw, yw, rcond=None)
        cov = np.linalg.inv(Mw.T @ Mw)
    except np.linalg.LinAlgError:
        return dict(mono=np.nan, mono_err=np.nan, mono_snr=np.nan, dipole_ratio=np.nan)
    A, Bx, By = coef[0], coef[1], coef[2]
    sigA = float(np.sqrt(max(cov[0, 0], 1e-30)))
    dip = float(np.hypot(Bx, By))
    return dict(mono=float(A), mono_err=sigA, mono_snr=float(A / sigA),
                dipole_ratio=float(dip / abs(A)) if A != 0 else np.inf)
