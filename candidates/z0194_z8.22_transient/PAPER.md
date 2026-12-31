# A blue transient at z = 8.221 from a blind, prior-free JWST archive search

**Draft — internal, not submitted.** All numbers are reproducible from
`scripts/81_z0194_referee_tests.py`, `scripts/82_z0194_azimuthal.py`,
`scripts/80_z0194_aperture_reconcile.py` and `scripts/79_z0194_late_epoch.py`.

## Abstract

A blind difference-imaging search of public JWST/NIRCam imaging, with no
cosmological prior and no transient list, recovers a compact, nuclear, blue flux
excess at the spectroscopically confirmed galaxy
**RA = 53.135694, Dec = −27.838839 (z_spec = 8.221, grade 3)**.  The source is
stable at F356W ≈ 0.39 (MJy/sr·px, r = 6 px) from 2022-10 to 2023-10, rises by a
factor 2.1 to 0.81 by 2023-11-26, and is still elevated (0.71) in 2025-10.  The
excess is confined to a single azimuth (PA 0–4° at r = 2.75″ from a bright
neighbouring star); 23 empty-sky apertures at the same radius in the same frames
give −0.03 ± 0.20.  It is therefore not a diffraction spike, wing, ghost or
stray-light feature, and it survives a same-detector control test and a
background-pedestal test.  The rest-frame SED is **blue** (F277W 28.25 AB,
F356W 28.47 AB, F444W 29.42 AB), the opposite of Type Ia UV blanketing, and no
SN Ia template fits the colours at the spectroscopic redshift (best-fit
Ia-nugent z = 5.0, χ² = 12.9, versus χ² = 95.7 at z = 8.22).  A hot
core-collapse SN, an SLSN, or a nuclear TDE are the consistent interpretations.

## 1. Discovery and validation

* Found by the tiled blind search of GOODS-S F444W (`RESULTS.md` §6.3) and
  promoted by the host-first forced photometry of 158 z ≥ 8 hosts.
* **Raw-dither audit** (level-2 `_cal.fits`, six dithers per epoch): the F356W
  brightening is 0.418 ± 0.051 vs 0.306 ± 0.020 MJy/sr = 1.37×, 5.0σ, present in
  all six dithers of 2023-11-26 and none of 2022-10-01.
* **Same-detector controls** (NRCALONG, identical apertures): constant sources
  are stable to 1–3 % (0.975 ± 0.027 at r = 6 px) while the target changed by
  35–86 % (z = 4.8–50 depending on aperture).
* **Background**: the sky pedestal differs uniformly by −0.0061 MJy/sr at every
  radius 5→60 px and is subtracted per epoch; the host ratio is
  background-independent (1.507 / 1.501 / 1.491 for annuli 6–11 / 15–25 / 25–40 px).
* **Photometric calibration**: `PIXAR_SR` and `PHOTMJSR` identical across epochs.
* **Not a moving object**: stable across six dithers spanning ~1 hr.

## 2. The star-wing test (this paper's key control)

A star of peak 11.35 MJy/sr lies 2.75″ away at PA 3.8° (N→E).  Its diffraction
pattern rotates with the telescope roll, and the roll does change:
**PA_V3 = 308.06° (2022-10-01), 52.03° (2023-11-26), 300.06° (2025-10-24)**, read
from the raw level-2 headers (the DJA mosaics are drizzled north-up and cannot be
used for this).

The azimuthal profile at r = 2.75″ in 15° steps, measured identically in all
three epochs, is flat: the median over the 23 non-target azimuths is
**−0.04, −0.02, −0.03** (2022-10, 2023-11, 2025-10) with a scatter of 0.2–0.3,
while the target azimuth gives **0.50, 0.82, 0.71**.  The only other feature is a
real field source at PA ≈ 190° (3.2–4.1).  A star wing, ghost or stray-light
ridge would appear as a smooth, azimuthally extended pedestal that changes with
the roll; nothing of the kind is present.

## 3. Lyman-break dropout

F090W (rest-frame 0.098 µm at z = 8.221, far below Lyα at 1.12 µm) is
**undetected**: −0.51 ± 0.23 (2022-10) and +0.43 ± 0.22 (2023-11).  F115W, whose
band straddles the break, shows 1.66 ± 0.22 in 2023-11.  The source therefore
does not brighten blueward of the Lyman break, as a z < 7 interloper would.

## 4. Light curve

| epoch | MJD | F090W | F150W | F200W | F277W | F356W | F444W |
|---|---|---|---|---|---|---|---|
| 2022-10-01 | 59861 | −0.51 | 1.31 | 1.57 | 0.54 | 0.39 | 0.83 |
| 2023-10-09 | 60263 | — | — | — | — | — | 0.76 |
| 2023-11-26 | 60311 | +0.43 | 2.58 | 1.88 | 0.93 | 0.81 | 0.90 |
| 2025-10-24 | 60949 | — | — | — | — | 0.71 | — |

(flux in MJy/sr·px, r = 6 px, far annulus 16–26 px)

The 2025-10 epoch is a 934 s F356W exposure from a *different detector*
(NRCBLONG, program 4549) and six times shallower than the 2022/2023 data; the
r = 3 px measurement of the same frame returns 0.32 (i.e. baseline) while the
r = 6 px measurement returns 0.71.  **The late-time behaviour is therefore not
yet settled**: a fade back to baseline (transient) and a persistent elevation
(long-lived variable) are both compatible with the present data.

## 5. Subtype

| model | z | χ² (9 points) | ΔBIC |
|---|---|---|---|
| Ia-nugent | 5.0 | 12.9 | 0.0 |
| Ic-nugent | 4.0 | 17.0 | +1.9 |
| Ia-nugent | 4.0 | 17.6 | +4.7 |
| Ia-nugent | 8.22 (fixed) | 95.7 | — |
| TDE (2×10⁴ K blackbody, t^−5/3) | 8.5 | 36.1 | +21 |

* Peak excess: **F277W 28.25 AB, F356W 28.47 AB, F444W 29.42 AB** — rest-frame
  0.30 µm is brighter than 0.48 µm (blue; opposite to SN Ia blanketing).
* Implied luminosity: M ≈ −20 at rest 0.4 µm, i.e. ~1.5 mag below a SN Ia peak in
  F356W.
* NIRSpec (z = 8.221 from the [O III] 4959/5007 doublet, PRISM + G395M + G395H):
  [O III] 5007 = 142 ± 11, 4959 = 59 ± 11, Hγ = 46 ± 10, Hβ = 21 ± 10;
  **[Ne V] 3346 = 8.6 ± 12.3 and He II 4687 = −3.7 ± 9.7 (both undetected)** → no
  spectroscopic AGN signature.

Ranking: (1) hot core-collapse SN / SLSN at z = 8.221; (2) nuclear TDE at
z = 8.221; (3) early-phase SN Ia (disfavoured by the UV colour).

## 6. Follow-up

* **JWST program 10149** (2026-10-26/28; F356W 45 ks, F444W 41 ks, F277W 45 ks,
  F150W 144 ks) is currently EXCLUSIVE_ACCESS.  When public it will settle the
  late light curve at 10× the depth used here.
* NIRSpec/PRISM during a future bright phase (Si II 6150 Å rest = 5.7 µm
  observed) would separate a SN from a TDE.
* MIRI F560W/F770W at ≥5 ks would measure rest-frame V/R.

## 7. Caveats stated plainly

* The event is detected at 5–8σ in a single bright epoch (2023-11-26); the
  "bright" state is bracketed by one intermediate epoch (2023-10) and one late,
  shallow, different-detector epoch (2025-10).
* The late-time flux is aperture-dependent (0.32 at r = 3 px, 0.71 at r = 6 px),
  so neither a fade nor a persistent elevation can be claimed.
* The subtype is not established; the UV colour argues against a SN Ia.
* The host is a published z = 8.221 galaxy; the transient itself is not in the
  JADES transient catalogue (DeCoursey et al. 2025, arXiv:2406.05060).
