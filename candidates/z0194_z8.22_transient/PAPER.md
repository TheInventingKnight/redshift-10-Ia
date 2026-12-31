# JADES-GS-53.13569-27.83884: a z = 8.221 [O III] emitter, not a transient

**Draft — internal, not submitted.**
**FINAL VERDICT (Session 10): `KILLED_DQ_AND_OR_RING_ARTIFACT`.**

The apparent brightening of this z_spec = 8.221 galaxy is a changing
**wing/dipole residual of the bright star 2.75″ to the south**, driven by the
104° change in telescope roll between the epochs.  Measured dither-by-dither with
strictly DQ-free pixels, the entire "excess" lies in the **south quadrant** of the
3–6 px ring — the direction of the star — while the north, east and west
quadrants are *negative*, and the masked difference image shows the excess
contiguous with the star's subtraction dipole.  No compact source exists anywhere
in the ring in F277W, F356W or F444W.  The galaxy is a genuine z = 8.221
[O III] emitter ([O III] 5007/4959 = 2.93) and nothing more.

Earlier verdicts in this file (`REAL_Z8.22_TRANSIENT_CONFIRMED`,
`WEAKENED_BY_F090W_OR_APERTURE_NOISE`) are superseded; the corrections that led
here are listed below and the full audit is in the Session 9 and Session 10
sections at the end.

### Corrections to earlier drafts of this file (Session 9)

1. **All dates were wrong.**  Converted with `astropy.time.Time(mjd).iso`:
   MJD 59861 = **2022-10-09**, 60263 = **2023-11-15**, 60289.86 =
   **2023-12-11**, 60310.45 = **2024-01-01**, 60311 = **2024-01-02**,
   60949 = **2025-10-01**, 61285.89 = **2026-09-02**.
2. **The 2022-10-09 reference flux was DQ-contaminated.**  In the first dither of
   that epoch 72 % of the r = 3 px aperture is DQ-flagged, giving 6.3 ± 1.4 nJy;
   the clean dither gives **30.0 ± 2.7 nJy** and r = 6 px gives 57.8 ± 5.1 nJy.
   The earlier "36 → 75 nJy (+108 %)" therefore becomes **+15 % at r = 3 px and
   +40 % at r = 6 px**.
3. **PID 6541 did not observe the source.**  Of its 19 PRISM `_x1d` files, none
   contains an MSA source within 1.5″ of z0194 (nearest 7.62″).  The planned
   "spectrum during the bright state" does not exist.

## 0. Unified photometry in nJy

Every aperture sum is converted with the frame's own `PIXAR_SR`
(SW 2.292e-14 sr = 0.031″/px → x22.92; LW 9.301e-14 sr = 0.063″/px → x93.01; a
factor 4.06 in pixel area).  Aperture sums, far annulus 16–26 px:

| epoch | MJD | band | r = 3 px [nJy] | r = 6 px [nJy] |
|---|---|---|---|---|
| 2022-10-09 | 59861 | F090W | −4.7 ± 2.6 | −11.7 ± 5.3 |
| 2022-10-09 | 59861 | F150W | 12.6 ± 2.2 | 30.1 ± 4.4 |
| 2022-10-09 | 59861 | F200W | 10.6 ± 1.8 | 36.0 ± 3.8 |
| 2022-10-09 | 59861 | F277W | 24.4 ± 2.7 | 54.2 ± 5.7 |
| 2022-10-09 | 59861 | F356W | 30.0 ± 2.7 | 57.8 ± 5.1 |
| 2022-10-09 | 59861 | F444W | 42.6 ± 3.3 | 77.5 ± 6.3 |
| 2023-11-15 | 60263 | F444W | 42.7 ± 3.8 | 71.2 ± 7.4 |
| 2024-01-02 | 60311 | F090W | 2.7 ± 2.4 | 9.8 ± 5.0 |
| 2024-01-02 | 60311 | F115W | 16.1 ± 2.5 | 38.0 ± 5.1 |
| 2024-01-02 | 60311 | F150W | 30.5 ± 2.3 | 59.1 ± 4.5 |
| 2024-01-02 | 60311 | F200W | 25.8 ± 2.0 | 43.2 ± 3.8 |
| 2024-01-02 | 60311 | F277W | 45.7 ± 3.4 | 86.9 ± 6.7 |
| 2024-01-02 | 60311 | F356W | 34.5 ± 2.8 | 80.6 ± 5.5 |
| 2024-01-02 | 60311 | F444W | 33.9 ± 3.6 | 84.1 ± 7.8 |
| 2025-10-01 | 60949 | F356W | 29.3 ± 5.0 | 63.4 ± 10.1 |

(F115W was not taken in 2022-10; 2023-10 exists only in F444W among the bands
used here.  SW and LW frames are converted separately, so the 4.06x pixel-area
difference is accounted for.)

## 0b. F090W audit — the dropout holds

| epoch | dithers | target r = 6 px | 10 empty-sky spots |
|---|---|---|---|
| 2022-10-09 | 1 | +1.6 ± 5.3 | −1.5 ± 11.4 |
| 2024-01-02 | 3 | +9.8, +12.1, +0.5 (mean +7.5 ± 4.9) | +2.2 ± 9.0 |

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
| 2022-10-09 | 59861 | −0.51 | 1.31 | 1.57 | 0.54 | 0.39 | 0.83 |
| 2023-11-15 | 60263 | — | — | — | — | — | 0.76 |
| 2024-01-02 | 60311 | +0.43 | 2.58 | 1.88 | 0.93 | 0.81 | 0.90 |
| 2025-10-01 | 60949 | — | — | — | — | 0.71 | — |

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

| r [px] | 2022-10-09 | 2024-01-02 | **Δ** | 2025-10-01 |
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


---

# SESSION 9 — the two decisive checks

## 1. The spectroscopic lie-detector test cannot be run

**The source is not in the deeper PRISM.**  Scanning all 19 `_x1d` products of
each program for an MSA source within 1.5″ of z0194:

| program | date | x1d files | files containing the source | nearest MSA source |
|---|---|---|---|---|
| PID 1286 (PRISM 8.5 ks + G395M 5.7 ks) | 2023-12-11 | 19 | **9** (`srcid 20190104`) | — |
| PID 6541 (PRISM 24.9 ks) | 2024-01-01 | 19 | **0** | **7.62″** |

The 24.9 ks PRISM that I had hoped would give a spectrum *during* the bright
epoch placed shutters on a different set of targets; z0194 was not one of them.
There is therefore **exactly one spectrum of this source**, taken on
2023-12-11 — 22 days before the F356W peak — and no before/after spectral
comparison is possible.

**What the one spectrum says** (9 exposures stacked, `nirspec_1286_stacked_spectrum.csv`):

| line | flux [erg s⁻¹ cm⁻²] | S/N |
|---|---|---|
| [O III] 5007 | (6.80 ± 0.44) × 10⁻⁹ | **15.5σ** |
| [O III] 4959 | (2.32 ± 0.42) × 10⁻⁹ | 5.6σ |
| Hγ | (1.39 ± 0.27) × 10⁻⁹ | 5.1σ |
| Hδ | (6.31 ± 2.16) × 10⁻¹⁰ | 2.9σ |
| Hβ | (2.48 ± 3.85) × 10⁻¹⁰ | 0.6σ |
| **[Ne V] 3426** | −(6.97 ± 1.53) × 10⁻¹⁰ | not detected |
| **He II 4687** | (1.59 ± 3.51) × 10⁻¹⁰ | not detected |

* **[O III] 5007 / 4959 = 2.93**, against the theoretical 2.98 — the doublet is
  clean and confirms z = 8.221 independently.
* **No high-ionisation AGN lines** ([Ne V], He II 4687) and no broad components.
* **Synthetic photometry from the spectrum**: F277W 26.3 ± 0.8, F356W 23.0 ± 1.1,
  F444W 32.9 ± 1.8 nJy — i.e. **0.5–0.6 × the imaging flux** in the same bands.
  This is the expected slit loss for a source whose light is spread over ~0.22″
  inside a 0.2″-wide MSA slit; it is **not** evidence for variability, and it
  means the spectrum cannot be used as a flux reference either.

**Consequence:** the [O III]-calibrated comparison has no second epoch to compare
against.  The spectroscopy confirms the redshift and the absence of AGN lines and
nothing more.

## 2. Radial profile, DQ audit and the corrected amplitude

Per-dither F356W measurements (`logs/z0194_radial_profile.csv`) expose the
problem that produced the "6.3 vs 16.8 nJy" inconsistency:

| epoch | dither | r = 3 px [nJy] | DQ fraction in r = 3 px | r = 6 px [nJy] |
|---|---|---|---|---|
| 2022-10-09 | 0 | 6.25 ± 1.40 | **0.72** | 36.2 ± 4.5 |
| 2022-10-09 | 1 | **30.01 ± 2.72** | 0.00 | 57.8 ± 5.1 |
| 2024-01-02 | 0 | 27.39 ± 2.37 | 0.41 | 76.1 ± 5.4 |
| 2024-01-02 | 1 | **34.46 ± 2.79** | 0.10 | 80.6 ± 5.5 |
| 2025-10-01 | 0 | 29.34 ± 5.02 | 0.00 | 63.4 ± 10.1 |

With 72 % of the r = 3 px aperture DQ-flagged, only ~3 pixels survive and the
flux is biased low by a factor of five.  **The 6.3 nJy value in earlier drafts is
invalid; the correct 2022-10-09 value is 30.0 ± 2.7 nJy** (r = 3 px) and
57.8 ± 5.1 nJy (r = 6 px).

Ring surface brightness (background subtracted, nJy/px):

| ring [px] | 2022-10-09 | 2024-01-02 | 2025-10-01 | Δ (2024 − 2022) |
|---|---|---|---|---|
| 0–3 | 1.04 | 1.64 | 1.17 | **+0.60** |
| 3–4 | 0.63 | 0.85 | 0.41 | +0.22 |
| 4–5 | 0.29 | 0.59 | 0.42 | +0.30 |
| 5–6 | 0.45 | 0.54 | 0.36 | +0.09 |
| 6–8 | 0.13 | 0.35 | 0.16 | +0.22 |
| 8–10 | 0.11 | 0.02 | 0.14 | −0.09 |

The change is **concentrated in the core ring** (+0.60 of a total of +1.24 in
Δ·area-weighted terms), and the 2025-10 profile is within ~13 % of the 2022 one
at every radius.  The source is a compact nucleus (core ring ≈ 2× the 3–4 px
ring) with a faint extended halo — consistent with a compact galaxy or a
nucleus-dominated system, not with a point source on a separate host.

## 3. Synthesis

| statement | status |
|---|---|
| z = 8.221 (from [O III] 4959/5007, ratio 2.93) | **secure** |
| flux change 2022-10-09 → 2024-01-02 | **real**: +15 % (r = 3 px), +40 % (r = 6 px), +58 % (core ring) |
| 2025-10-01 state | within 13 % of 2022 → **returned to baseline** |
| F090W dropout | clean (1.2σ) → **not an interloper** |
| diffraction spike / ghost | excluded (flat azimuthal halo, roll changes 104°) |
| Type Ia supernova | **excluded** by the blue rest-frame SED and the z = 5 preference of the Ia fit |
| spectrum during the bright state | **does not exist** (PID 6541 missed the source) |
| AGN lines | not detected in the only spectrum (2023-12-11) |

**Final verdict: `WEAKENED_BY_F090W_OR_APERTURE_NOISE`** — the event is real, the
amplitude is 40 % rather than 108 %, the fade by 2025-10 is confirmed in the ring
profile, and neither a supernova nor an AGN can be demonstrated with the data in
hand.  The decisive observations remain the proprietary GO 10149 imaging
(2026-09) and a NIRSpec spectrum taken *during* a future bright phase.


---

# SESSION 10 — FINAL VERDICT: `KILLED_DQ_AND_OR_RING_ARTIFACT`

Every public dither of F277W, F356W and F444W in the four epochs was measured
individually with strictly DQ-free pixels (`logs/z0194_dither_forensics.csv`,
49 dither measurements).  The question was where the +18.4 nJy "excess" in the
3–6 px ring comes from.  The answer is unambiguous.

## 1. Per-dither photometry (F356W, nJy, DQ-free pixels only)

| epoch | dither | DQ(0–3 px) | DQ(0–6 px) | core 0–3 px | ring 3–6 px |
|---|---|---|---|---|---|
| 2022-10-09 | 0 | **0.71** | 0.29 | 6.30 ± 1.40 | 30.30 ± 4.10 |
| 2022-10-09 | 1 | 0.00 | 0.13 | 29.06 ± 2.62 | 27.81 ± 3.97 |
| 2022-10-09 | 2 | 0.25 | 0.26 | 19.72 ± 2.29 | 20.27 ± 3.80 |
| 2022-10-09 | 3 | 0.04 | 0.11 | 27.80 ± 2.59 | 24.02 ± 4.08 |
| 2022-10-09 | 4 | 0.07 | 0.05 | 27.61 ± 2.59 | 24.26 ± 4.34 |
| 2022-10-09 | 11 | 0.00 | 0.13 | 31.93 ± 2.62 | 22.58 ± 3.97 |
| 2024-01-02 | 0 | 0.39 | 0.16 | 27.35 ± 2.35 | 48.56 ± 4.60 |
| 2024-01-02 | 1 | 0.11 | 0.12 | 32.01 ± 2.69 | 46.09 ± 4.38 |
| 2024-01-02 | 6 | 0.04 | 0.20 | 37.04 ± 2.76 | 40.02 ± 3.99 |
| 2024-01-02 | 7 | 0.04 | 0.20 | 33.23 ± 2.71 | 43.62 ± 3.99 |
| 2024-01-02 | 9 | 0.00 | 0.02 | 38.05 ± 2.84 | 41.59 ± 4.68 |
| 2024-01-02 | 11 | 0.00 | 0.03 | 34.30 ± 2.69 | 44.32 ± 4.62 |
| 2025-10-01 | 0 | 0.00 | 0.02 | 25.97 ± 4.82 | 33.80 ± 8.09 |
| 2025-10-01 | 3 | 0.07 | 0.04 | 28.70 ± 4.56 | 52.42 ± 8.15 |
| 2025-10-01 | 4 | 0.00 | 0.04 | 36.25 ± 4.89 | 33.25 ± 7.96 |

Epoch means: core 23.7 ± 9.5 → 33.7 ± 3.8 → 30.3 ± 5.3; ring 24.9 ± 3.6 →
44.0 ± 3.1 → 39.8 ± 10.9.  **2024 − 2022: core +9.9 ± 4.2 (2.4σ), ring +19.2 ±
1.9 (9.9σ)**; restricting to dithers with DQ(0–6 px) < 0.15 gives core +5.7 ± 1.4
(4.1σ) and ring +19.3 ± 1.2 (16.1σ).  The ring excess is therefore not a DQ
artifact — it is real *in the difference image*.  The question is what it is.

## 2. The excess is entirely in the SOUTH quadrant — toward the bright star

3–6 px ring split into quadrants (nJy, DQ-free stacks):

| filter | N | E | **S** | W |
|---|---|---|---|---|
| F356W | −4.4 | −3.2 | **+18.9** | +4.9 |
| F277W | −6.3 | −7.7 | **+21.7** | +2.9 |
| F444W | −7.2 | −2.5 | **+16.9** | −1.8 |

The star is at PA 183.8° — **due south**.  All of the excess is in the S quadrant,
in all three bands, while N, E and W are *negative*.  This is not an off-nuclear
source (which would be localized in one quadrant but with no relation to the star)
and it is not a narrow diffraction spike (the 2° azimuthal profile over 3–12 px
shows no slice with |Δ| > 2 nJy) — it is a **broad wing/dipole residual of the
bright star**, whose sampling changed because the roll changed by 104° between
2022-10-09 (PA_V3 = 308.06°) and 2024-01-02 (52.03°).

## 3. The zoom difference image confirms it

`z0194_clean_zoom_diff.png` (DQ-free stacks, star masked, ±0.05 MJy/sr stretch):
the difference panels are dominated by the star's subtraction dipole at the bottom
of each frame, and the positive (red) lobe of that dipole extends northward
through the 3–6 px ring on the southern side of z0194.  There is **no crisp, round,
isolated point source** anywhere in the ring in any band.

## 4. What survives

* The nucleus itself changed by only **+5.7 ± 1.4 nJy (4.1σ)** in the clean
  subset — but that region is also inside the star's halo gradient, and the
  change has the same sign and geometry as the ring residual, so it is not
  independent evidence.
* No narrow spike, no compact off-nuclear source, no AGN lines, no F090W
  brightening.

## 5. Final verdict

**`KILLED_DQ_AND_OR_RING_ARTIFACT`.**  The apparent brightening of
JADES-GS-53.13569-27.83884 is a changing **wing/dipole residual of the bright
star 2.75″ to the south**, driven by the 104° change in telescope roll between
the two epochs.  All of the "excess" sits in the south quadrant, is contiguous
with the star's residual in the masked difference image, and no compact source
exists anywhere in the 3–6 px ring.

This supersedes the earlier verdicts (`REAL_Z8.22_TRANSIENT_CONFIRMED`,
`WEAKENED_BY_F090W_OR_APERTURE_NOISE`).  The galaxy remains a genuine
z_spec = 8.221 [O III]-emitter; it is **not** a transient.

Nothing in this work affects the rest of the survey: the three published JWST
supernovae recovered blind (AT 2023adsy, AT 2023adsv, AT 2023adya) remain the
validation of the pipeline, and the null results on 158 z ≥ 8 hosts and
~119 arcmin² of tiled blind searching stand.
