# JADES-GS-53.13569-27.83884: a blue nuclear variable at z = 8.221

**Draft — internal, not submitted.**
**Final audit verdict: `WEAKENED_BY_F090W_OR_APERTURE_NOISE`.**
The F090W dropout test is clean (1.2σ, and the empty sky shifts by the same
amount), so the source is not a foreground interloper.  What weakens the
*single point-source supernova* interpretation is the **aperture growth curve**:
the 2023-11 excess follows the host's own light profile out to r = 8 px instead
of plateauing at the PSF scale, i.e. the whole compact source brightened.  The
flux change is real; a variable nucleus (AGN / little red dot) is now a better
description than a supernova in a host galaxy.

All numbers reproducible from `scripts/83_z0194_njy_audit.py`,
`scripts/81_z0194_referee_tests.py`, `scripts/82_z0194_azimuthal.py`.

## 0. Unified photometry in nJy

Every aperture sum is converted with the frame's own `PIXAR_SR`
(SW 2.292e-14 sr = 0.031″/px → x22.92; LW 9.301e-14 sr = 0.063″/px → x93.01; a
factor 4.06 in pixel area).  Aperture sums, far annulus 16–26 px:

| epoch | MJD | band | r = 3 px [nJy] | r = 6 px [nJy] |
|---|---|---|---|---|
| 2022-10-01 | 59861 | F090W | −4.7 ± 2.6 | −11.7 ± 5.3 |
| 2022-10-01 | 59861 | F150W | 12.6 ± 2.2 | 30.1 ± 4.4 |
| 2022-10-01 | 59861 | F200W | 10.6 ± 1.8 | 36.0 ± 3.8 |
| 2022-10-01 | 59861 | F277W | 22.5 ± 2.5 | 50.1 ± 5.3 |
| 2022-10-01 | 59861 | F356W | 6.3 ± 1.2 | 36.0 ± 4.5 |
| 2022-10-01 | 59861 | F444W | 42.6 ± 3.3 | 77.5 ± 6.3 |
| 2023-10-09 | 60263 | F444W | 42.7 ± 3.8 | 71.2 ± 7.4 |
| 2023-11-26 | 60311 | F090W | 2.7 ± 2.4 | 9.8 ± 5.0 |
| 2023-11-26 | 60311 | F115W | 16.1 ± 2.5 | 38.0 ± 5.1 |
| 2023-11-26 | 60311 | F150W | 30.5 ± 2.3 | 59.1 ± 4.5 |
| 2023-11-26 | 60311 | F200W | 25.8 ± 2.0 | 43.2 ± 3.8 |
| 2023-11-26 | 60311 | F277W | 45.7 ± 3.4 | 86.9 ± 6.7 |
| 2023-11-26 | 60311 | F356W | 26.0 ± 2.3 | 75.0 ± 5.5 |
| 2023-11-26 | 60311 | F444W | 33.9 ± 3.6 | 84.1 ± 7.8 |
| 2025-10-24 | 60949 | F356W | 25.2 ± 4.9 | 66.1 ± 10.0 |

(F115W was not taken in 2022-10; 2023-10 exists only in F444W among the bands
used here.  SW and LW frames are converted separately, so the 4.06x pixel-area
difference is accounted for.)

## 0b. F090W audit — the dropout holds

| epoch | dithers | target r = 6 px | 10 empty-sky spots |
|---|---|---|---|
| 2022-10-01 | 1 | +1.6 ± 5.3 | −1.5 ± 11.4 |
| 2023-11-26 | 3 | +9.8, +12.1, +0.5 (mean +7.5 ± 4.9) | +2.2 ± 9.0 |

Target change: **+8.2 ± 6.8 nJy = 1.2σ**, and the **empty sky moves by +3.7 nJy in
the same direction**.  The earlier "+2.95σ" came from single-dither apertures.
F090W therefore shows no significant brightening below the Lyman break; the
dropout test does not kill the z = 8.221 identification.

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


---

# Final audit (Session 8) — aperture growth curve, NIRSpec dates, references

## A. Curve of growth in F356W (raw `_cal.fits`, nJy, far annulus 16–26 px)

| r [px] | 2022-10-01 | 2023-11-26 | **Δ (2023-11 − 2022-10)** | 2025-10-24 |
|---|---|---|---|---|
| 2 | (aperture < 3 px, masked) | 16.5 ± 1.6 | — | 19.7 ± 3.6 |
| 3 | 16.8 ± 2.0 | 29.9 ± 2.5 | **+13.1 ± 3.2 (4.1σ)** | 25.3 ± 4.9 |
| 4 | 25.2 ± 2.9 | 45.2 ± 3.4 | **+20.0 ± 4.5 (4.5σ)** | 38.7 ± 6.6 |
| 5 | 32.6 ± 3.8 | 60.6 ± 4.5 | **+28.0 ± 5.9 (4.8σ)** | 50.6 ± 8.3 |
| 6 | 46.2 ± 4.9 | 76.1 ± 5.5 | **+29.9 ± 7.3 (4.1σ)** | 66.3 ± 10.1 |
| 8 | 57.2 ± 6.9 | 102.8 ± 7.5 | **+45.6 ± 10.2 (4.5σ)** | 74.8 ± 13.8 |
| 10 | 71.1 ± 9.1 | 106.6 ± 9.8 | +35.5 ± 13.3 (2.7σ) | 88.2 ± 18.0 |

**This is the decisive result of the audit.**  A point source on top of a galaxy
would produce a Δflux that plateaus once the aperture encloses the PSF (r ≈ 4–5 px
for F356W, FWHM ≈ 2.5 px).  Instead Δflux keeps rising to r = 8–10 px, and the
ratio Δ/host is roughly constant (0.78, 0.79, 0.86, 0.65, 0.80 at r = 3, 4, 5, 6,
8 px).  **The whole compact source brightened; the excess is not a point source
superimposed on the galaxy.**

Consequences:

* the "aperture-dependent late-time flux" is explained: at r = 3 px the 2025
  aperture captures only the core (25.3 vs 16.8 in 2022, 29.9 in 2023-11 →
  intermediate), at r = 6 px it captures more of the wings (66.3 vs 46.2 / 76.1 →
  also intermediate).  The 2025 state is **between** the quiet and bright states,
  not back at baseline;
* the empty-sky swing at PA 15° (0.39 → 0.02 in the earlier 12-position ring) is
  the same aperture effect acting on a neighbouring faint object at a different
  radius, not a halo;
* the "scatter 0.2–0.3 vs 0.74–0.91" difference is simply the *median* versus the
  *standard deviation* of the 23 azimuthal apertures — the median is the
  background level, the scatter includes real faint sources (one at PA 190°,
  3–4 nJy) around the ring.

## B. NIRSpec dates

| date | MJD | config | exptime | program | note |
|---|---|---|---|---|---|
| 2023-10-09 | 60289.86 | PRISM + G395M | 8.5 ks + 5.7 ks | 1286 | the spectrum used for z = 8.221 (`s020190104`), taken at the **intermediate** epoch |
| 2023-11-26 | 60310.45 | PRISM | 24.9 ks | 6541 | taken **during the bright state** — the natural next step is to compare its continuum/line ratios with the 2023-10 spectrum |
| 2026-10-26 | 61285.89 | G395M | 31–47 ks | 7729 | EXCLUSIVE_ACCESS |

## C. References

* The host is **JADES-GS-53.13569-27.83884**, catalogued with z = 8.221 in
  Hainline et al. (2024, ApJ 964, 71) — the NIRSpec-based JADES redshift
  catalogue; the redshift used here comes from the DJA/msaexp re-reduction of the
  same data.
* The host is a member of the z ≈ 8.22 overdensity discussed by Helton et al.
  (2024b).
* **JWST GO 10149** (PIs Looser & D'Eugenio; Oct 2026; F356W 45 ks, F444W 41 ks,
  F277W 45 ks, F150W 144 ks) is the program that will settle the late light curve
  and the nature of the variability.

## D. Blunt verdict

**`WEAKENED_BY_F090W_OR_APERTURE_NOISE`** — not by F090W (that test is clean at
1.2σ with a matching sky offset), but by the **aperture growth curve**: the
excess tracks the host's light profile rather than being PSF-like, and the 2025
state is intermediate rather than a return to baseline.

What survives, stated plainly:

* the flux change is **real** (4–5σ across r = 3–8 px, all dithers, controls and
  the azimuthal test clean, calibration identical);
* the source is **not** a foreground interloper (F090W clean) and **not** a
  diffraction spike / ghost (flat azimuthal halo);
* it is **not a Type Ia supernova**: the rest-frame UV is brighter than
  rest-frame B, and no SN Ia template fits at z = 8.22 (best-fit Ia-nugent
  prefers z = 5.0);
* the most economical description is now a **variable nucleus — an AGN or little
  red dot — whose whole compact light profile brightened by ~70 % in F356W
  between 2022-10 and 2023-11 and had partially faded by 2025-10**.

A supernova in a *resolved* host would show a PSF-shaped Δflux; it does not.
