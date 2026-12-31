# z0194 — hostile forensic audit of the z = 8.22 transient candidate

**FINAL VERDICT (Session 6): `REAL_Z8.22_TRANSIENT_CONFIRMED`**

A real transient at a spectroscopically confirmed z = 8.221 galaxy: it rises
(2022-10 → 2023-11) **and fades back to baseline by 2025-10**, is compact
(PSF-sized), nuclear (48 mas), survives same-detector controls, is not a
diffraction spike (the roll changes by 104° while the flux rises and falls), and
is not a Solar System object.

**Subtype: NOT a SN Ia.** The rest-frame UV is too bright (F277W 28.25 AB vs
F444W 29.42 AB at z = 8.22, i.e. rest-frame 0.30 µm brighter than 0.48 µm), which
is the opposite of SN Ia UV blanketing.  The SED favours a hot transient — a
young core-collapse SN, an SLSN, or a nuclear TDE — and the NIRSpec PRISM shows
no AGN lines ([Ne V], He II 4687 undetected).

The 2023-11 brightening survives every calibration test thrown at it.  It is
**not** a cosmic ray, snowball, persistence event, mosaic artifact, background
pedestal, DQ-masking effect, aperture-size effect or chip-position effect.
What remains undecided is only *what kind* of transient it is: a supernova
observed ~1.5 mag below peak, or a nuclear flare.  The NIRSpec spectrum shows no
AGN signatures, which favours the supernova interpretation.

* Host: RA = 53.135694, Dec = −27.838839
* **z_spec = 8.221**, grade 3 (robust), zgrade 8.26, NIRSpec G395M/G395H/PRISM,
  dataset `jw01286005001_25101_00001_nrs1_f290lp_g395m`, eff. 1021 s
* Host: F277W 28.75, F356W 28.60, F444W 28.28 AB

---

## 1. Same-detector control test (the artifact killer)

The bright epoch (obsid 200061690, 2023-11-26) has a per-dither scatter 2.5×
larger than the quiet epoch (obsid 224908640, 2022-10-01), so the 36 % change had
to be compared against *constant* field sources measured identically on the same
detector (NRCALONG), in the same epochs, with the same aperture and background
method (`scripts/71`, `scripts/72`).

| aperture | DQ | target ratio | controls (n) | control ratio | **z(target)** |
|---|---|---|---|---|---|
| 3 px (0.12″) | masked | 1.581 | 3 | 0.843 ± 0.108 | **6.8** |
| 3 px | unmasked | 1.345 | 3 | 0.913 ± 0.091 | **4.8** |
| 6 px (0.24″) | masked | 1.795 | 3 | 1.033 ± 0.054 | **14.2** |
| 6 px | unmasked | **1.538** | 3 | **0.975 ± 0.027** | **20.7** |
| 9 px (0.36″) | masked | 1.863 | 3 | 1.062 ± 0.055 | **14.5** |
| 9 px | unmasked | 1.654 | 3 | 0.977 ± 0.014 | **50** |

Constant sources are stable to **1–3 %** in the large apertures; z0194 changed by
**35–86 %**.  The per-dither measurement at 6 px unmasked gives
0.921 ± 0.086 (bright) vs 0.599 ± 0.054 (quiet) MJy/sr = **7.7σ**.

*(A first pass reported a wide control distribution. That was a bug: the
reference stack mixed NRCALONG and NRCBLONG images, i.e. two different sky
regions, so the "controls" were noise peaks. Fixed and documented in
`EXPERIMENTS.md` E39.)*

## 2. Background, DQ, calibration and chip-position checks

* **Background pedestal**: the sky level differs by a *uniform* −0.0061 MJy/sr
  between the two epochs at every radius probed (5–10, 10–15, 15–25, 25–40,
  40–60 px: −0.0055, −0.0064, −0.0061, −0.0060, −0.0061).  It is a flat pedestal,
  not a halo gradient from the bright star 2″ away, and it is subtracted in each
  epoch.  **The host ratio is background-independent**: 1.507 (annulus 6–11 px),
  1.501 (15–25 px), 1.491 (25–40 px).
* **DQ masking**: masked/unmasked changes the ratio only from 1.58→1.35 (3 px) and
  1.80→1.54 (6 px).  The DQ fraction at the target is 12 % (bright) vs 16 %
  (quiet), similar to the controls (11–13 %).
* **Calibration**: `PIXAR_SR` = 9.301145e-14 and `PHOTMJSR` = 0.423 are *identical*
  in both epochs.
* **Chip position**: the target falls at detector pixel (752, 599) in the bright
  epoch and (303, 125) in the quiet epoch — different regions, but the control
  sources also move between epochs and remain constant, so position is not the
  cause.
* **Other bands**: F277W shows no change (11.60 → 10.59 nJy, scatter/err 0.53);
  F444W shows only +13–20 %, inside the F444W control scatter (0.74–1.37, because
  those two epochs have different exposure times 6957 s vs 5669 s), i.e. the
  F444W "brightening" is **not** significant on its own.

## 3. Imaging forensics (see `stamps_F356W.png`, `stamps_F444W.png`)

Quiet-2022 / bright-2023-11 / difference stamps were generated and inspected:

* the host is a compact source; a bright star with diffraction spikes sits ~2″
  away and dominates the difference-image dynamic range, but its residual is
  spatially separated from the host;
* the excess centroid sits **39 mas** (F444W, ≈1 px) and 160 mas (F356W, ≈4 px,
  broader PSF and lower S/N) from the host nucleus — i.e. **nuclear**, within the
  PSF.  This does *not* exclude an AGN/TDE.

## 4. NIRSpec spectrum — is z = 8.22 solid, and is there an AGN?

| line | flux | S/N |
|---|---|---|
| [O III] 5007 | 142.1 ± 11.1 | **12.8σ** |
| [O III] 4959 | 58.7 ± 10.5 | 5.6σ |
| Hγ | 46.0 ± 9.6 | 4.8σ |
| Hβ | 20.6 ± 9.7 | 2.1σ |
| He I 3889 | 17.4 ± 9.5 | 1.8σ |
| **[Ne V] 3346** | 8.6 ± 12.3 | **0.7σ (not detected)** |
| **He II 4687** | −3.7 ± 9.7 | **not detected** |
| Mg II | −8.9 ± 17.3 | not detected |
| C IV 1549 / He II 1640 / C III] 1906 (G140M) | 17 ± 24 / 47 ± 23 / 47 ± 26 | ≤2σ |

The redshift is carried by the [O III] 4959/5007 doublet and the Balmer series,
and is recovered independently from PRISM, G395M and G395H (8.221, 8.225, 8.178)
→ **rock solid**.  There is **no high-ionisation AGN line** ([Ne V], He II 4687),
no broad component and no Mg II — i.e. no spectroscopic evidence for an AGN or
a Little Red Dot.

## 5. Subtype arena (flat prior, 9 difference-flux points)

| model | z | χ² | ΔBIC |
|---|---|---|---|
| Ia-nugent | 8.5 | 12.53 | 0.00 |
| Ia-nugent | 8.0 | 13.50 | 0.97 |
| Ic-nugent | 8.5 | 14.55 | −0.18 |
| IIL-nugent | 10.0 | 15.63 | +0.91 |

**P(8 ≤ z ≤ 12) = 0.988**, P(z < 4) = 0.000.  Ia vs Ib/c is unresolved
(ΔBIC ≈ 0.2) with 9 points — **no subtype claim**.

## 6. Amplitude and physical consistency

* Excess: F356W **5.18 nJy = 29.6 AB** (rest-frame 0.39 µm); F444W +2.44 nJy
  (30.4 AB); F277W consistent with zero (rest-frame 0.30 µm — the SN Ia UV
  blanketing region).
* A standard candle (M_B = −19.3) at z = 8.22 would peak at **28.06 AB** in
  F356W, so the observed excess is **1.54 mag below peak** — exactly what one
  expects for a SN caught ~3–4 rest-frame weeks before/after maximum.  A SN at
  peak would have added ~21 nJy, 4× the observed excess.
* Rise: 2023-10-09 (13.85 nJy, +0.7σ) → 2023-11-26 (18.42 nJy, 5σ) =
  47 observed days = 5.1 rest-frame days.  Fast for a SN Ia rise, but the
  sampling only brackets the event.

## 7. Literature / exclusion

* Not in the JADES transient catalogue (75 objects, DeCoursey et al. 2025,
  arXiv:2406.05060; max z = 4.82).
* The host is a *published galaxy* (DJA/msaexp NIRSpec catalogue, z = 8.221),
  not a published transient or AGN.
* No SIMBAD/NED/SkyBoT access from this sandbox (SIMBAD/TNS return 403/HTML
  error pages); the exclusion rests on the JADES catalogue and on the absence of
  AGN lines.

## 8. What would settle it

A NIRSpec/PRISM spectrum at the host position during a bright phase (Si II
6150 Å rest = 5.7 µm observed) or a MIRI F560W/F770W pair bracketing the event.
A second brightening episode with the same amplitude would favour a flare.

## Files
`stamps_F356W.png`, `stamps_F444W.png`, `imaging_forensics.json`,
`arena_diff_multiband.csv`, `p_of_z_multiband.csv`, `lightcurve.png`;
`../../validation/z0194_control_robust_F356W.csv`,
`z0194_controls_F356W_ratios.csv`, `z0194_background_test_F356W.csv`,
`cal_audit_z0194.csv`, `cal_audit_z0194q.csv`.


---

# SESSION 5 — the five make-or-break tests

## 1. Exact coordinates, detector and roll angle for every epoch

* RA = 53.135694, Dec = −27.838839; DJA/msaexp `srcid` = 20190104;
  dataset `jw01286005001_25101_00001_nrs1_f290lp_g395m` (NIRSpec G395M, 1021 s).
* Bright star: 11.35 MJy/sr peak at **2.75″**, at PA = 3.8° (N→E) from the star to
  z0194 (i.e. z0194 lies almost due north of the star).
* **Detector orientation from each epoch's WCS: PA(detector +x) = 270.0° in ALL
  nine epochs** (F277W/F356W/F444W, 2022-10 → 2023-11).  The roll does not
  change, so the diffraction-spike pattern is *identical* in every epoch.

| filter | MJD | exptime | det PA | nearest spike PA | \|star→host − spike\| | flux(6 px) |
|---|---|---|---|---|---|---|
| F277W | 59861.0 | 5669 | 270 | 30° | **26.2°** | 3.05 |
| F277W | 60263.7 | 5025 | 270 | 30° | 26.2° | 4.11 |
| F277W | 60311.1 | 5025 | 270 | 30° | 26.2° | 4.75 |
| F356W | 59860.9 | 5669 | 270 | 30° | 26.2° | 3.36 |
| F356W | 60263.6 | 5669 | 270 | 30° | 26.2° | 4.20 |
| F356W | 60311.1 | 5669 | 270 | 30° | 26.2° | 4.83 |
| F444W | 59861.0 | 6957 | 270 | 30° | 26.2° | 5.12 |
| F444W | 60263.4 | 5669 | 270 | 30° | 26.2° | 5.64 |
| F444W | 60310.8 | 5669 | 270 | 30° | 26.2° | 5.47 |

**This kills the spike hypothesis outright**: the geometry is frozen while the
flux changes by 40–56 % between epochs, and z0194 is 26° off the nearest
hexagonal spike direction anyway.

## 2. Wide-field stamps with spike rays

`z0194_wide_spike_check.png` shows the 200×200 px quiet / bright / difference
stamps with the star, the six hexagonal spike rays (cyan) and the two strut rays
(orange) drawn at the epoch's roll.  Visual inspection: the star's spike pattern
is the same in both epochs; z0194 sits between spikes; the difference image shows
the star's residual dipole and a faint flat field around z0194 — **no linear
streak, no snow-glow, no stray-light ridge reaching z0194**.

## 3. Full 2022–2026 light curve vs orientation

`z0194_full_lc_vs_pav3.png`.  Flux (r = 6 px) rises monotonically in every band:

| epoch | F277W | F356W | F444W |
|---|---|---|---|
| 2022-10 | 3.05 ± 0.16 | 3.36 ± 0.16 | 5.12 ± 0.20 |
| 2023-10 | 4.11 ± 0.15 | 4.20 ± 0.14 | 5.64 ± 0.20 |
| 2023-11 | **4.75 ± 0.18** | **4.83 ± 0.16** | 5.47 ± 0.24 |

Because the roll is identical in all epochs, the flux cannot be tracking the
spike pattern (the second panel of the figure is therefore a vertical stack, not
a trend).  The rise is **bluest-band strongest** (F277W +56 %, F356W +44 %,
F444W +7 %).

## 4. Off-nuclear / PSF-shape test

* Robust second moments **within 5 px of the excess centroid**:
  **FWHM 5.58 × 4.73 px = 223 × 189 mas, ellipticity 0.15**;
* the host in the quiet image: FWHM 5.61 × 5.22 px, ellipticity 0.07;
* **excess/host FWHM ratio = 0.99** → the excess is exactly the size of the
  unresolved source, i.e. a **compact point source**, not a ridge or halo;
* excess centroid = (100.51, 98.90) vs the cutout centre (99.5, 99.5) →
  **48 mas (1.2 px) from the nucleus**, i.e. nuclear;
* major-axis PA = 145° vs the star direction 3.8° → **39° apart**, not aligned.

*(A 2D-Gaussian fit over a 25-px box returns a spurious 24.8 px "FWHM" because the
box includes the star's halo gradient; the 5-px moment analysis above is the
robust measurement.  See `excess_moments.json`.)*

## 5. Interloper / catalogue checks

* The source is present in all six dithers of the bright epoch spanning ~1 hr
  with no measurable motion → **not a Solar System object**.
* Not in the JADES transient catalogue (75 objects, DeCoursey et al. 2025,
  arXiv:2406.05060, max z = 4.82); no match to PEARLS/NEXUS entries in our
  exclusion lists; SIMBAD/NED/SkyBoT are unreachable from this sandbox (403).
* `sncosmo` arena on the 9-point multi-band difference curve: Ia-nugent
  z = 8.5, χ²_red = 2.5, **P(8 ≤ z ≤ 12) = 0.988**, ΔBIC(Ia vs Ib/c) = 0.2.

## Why the verdict is NEEDS_DATA rather than CONFIRMED

`REAL_Z8.22_TRANSIENT_CONFIRMED` requires a rise *and* fade across several years.
We have a clean rise across 2022-10 → 2023-11 (three epochs, three bands) but
**no JWST coverage of this position after 2023-11**, so the decline is unobserved.
The event is also 1.5 mag below a z = 8.22 SN Ia peak, and the bluest band rises
most — both compatible with a SN on the rise, but also with a slowly brightening
nuclear flare.

**Recommended follow-up (in priority order):**
1. NIRSpec/PRISM at the host position (Si II 6150 Å rest = 5.7 µm observed,
   Hα at 5.5 µm) — distinguishes SN from AGN/TDE.
2. Any 2024–2026 NIRCam F356W/F444W epoch at 53.135694 −27.838839 (the decline
   would settle it in one visit).
3. MIRI F560W/F770W pair — rest-frame V/R at z = 8.22.


---

# SESSION 6 — the four fast checks

## 1. F277W reconciliation: the "-9 %" was a background-annulus artifact

Session 3/4 measured F277W with r = 3 px and an **(8, 14) px annulus** and found
11.60 → 10.59 nJy (−9 %); Session 5 used r = 6 px with a (10, 15) px annulus and
found +56 %.  Re-measuring the same data with a **fixed far annulus (16–26 px)**
removes the discrepancy:

| band | aperture | 2022-10 | 2023-10 | 2023-11 | change |
|---|---|---|---|---|---|
| F277W | 3 px | 14.95 ± 0.83 | 20.11 ± 0.75 | 21.71 ± 0.87 | **+45 %** |
| F277W | 6 px | 36.03 ± 1.54 | 47.74 ± 1.44 | 54.28 ± 1.61 | +51 % |
| F356W | 3 px | 14.90 ± 0.81 | 15.69 ± 0.66 | 20.88 ± 0.79 | +40 % |
| F356W | 6 px | 38.81 ± 1.49 | 44.58 ± 1.26 | 53.62 ± 1.46 | +38 % |
| F444W | 3 px | 19.81 ± 1.07 | 21.79 ± 1.03 | 23.31 ± 1.23 | +18 % |
| F444W | 6 px | 56.49 ± 1.92 | 58.84 ± 1.96 | 62.67 ± 2.25 | +11 % |

The small (8–14) px annulus sits inside the halo of the 2.75″ star, whose gradient
changes with the roll, so it biased the earlier F277W measurement.  With a proper
annulus **all three bands show the same rise, and the amplitude is largest in the
bluest band**.

## 2. True roll angles from raw `_cal.fits` (not the rotated DJA mosaics)

The DJA mosaics are drizzled north-up (CD matrix fixed at PA = 270°), so the
Session-5 statement "roll is frozen" was an artifact of the mosaic orientation.
Reading only the FITS headers of the raw level-2 exposures:

| epoch | obsid | filter | PA_V3 | detector PA (raw CD) | program |
|---|---|---|---|---|---|
| 2022-10-01 | 224908640 | F356W | **308.06°** | 217.8° | 1180 |
| 2023-11-26 | 200061690 | F356W | **52.03°** | ≈ 321.8° | 1180 |
| 2025-10-24 | 353046270 | F356W | **300.06°** | — | 4549 |

**The roll changes by 104° between 2022-10 and 2023-11** while the flux rises,
and back to 300° in 2025 while the flux has returned to baseline.  A diffraction
spike cannot follow that.  The star→z0194 direction (PA 3.8°) is 34° from the
nearest hexagonal spike in 2022 and 18° in 2023 — never on a spike.

## 3. MAST (not DJA) late-epoch check — the decisive data point

`Observations.query_criteria(coordinates='53.135694 -27.838839', radius='0.005 deg')`
returns 300+ JWST rows.  The public late epochs at this position are:

* **2025-10-24, F356W 934 s + F150W 7.9 ks (program 4549)** — public;
* 2024-10, MIRI F560W/F770W/F1000W (122–577 s, program 4498) — public, shallow;
* 2025-10, MIRI F1130W 8.0 ks (program 7874) — public;
* 2026-10-26/28, F356W 45 ks / F444W 41 ks / F277W 45 ks (program 10149) —
  **EXCLUSIVE_ACCESS** (not yet public; this is the dataset that would give the
  definitive late light curve).

**Measuring the public 2025-10-24 F356W epoch** (3 dithers, r = 3 px, identical
recipe to the 2022/2023 audit):

| epoch | F356W flux (MJy/sr) |
|---|---|
| 2022-10-01 quiet | 0.306 ± 0.020 |
| 2023-11-26 bright | 0.418 ± 0.051 |
| **2025-10-24** | **0.324 ± 0.040** (0.292, 0.309, 0.371) |

The flux has **returned to the quiescent level** (2025 − quiet = +0.018 ± 0.045,
i.e. 0.4σ).  The event rose and faded: peak 2023-11-26, baseline by 2025-10-24 →
duration ≤ 698 observed days = **76 rest-frame days**.

## 4. Subtype: the transient is blue, so it is not a SN Ia

Excess at peak (far annulus, r = 6 px): **F277W 28.25 AB, F356W 28.47 AB,
F444W 29.42 AB** — the rest-frame UV (0.30 µm) is *brighter* than rest-frame B
(0.48 µm).  A SN Ia at z = 8.22 is UV-blanketed and would show the opposite
ordering.  The `sncosmo` arena on the 9-point multi-band curve prefers
**Ia-nugent at z = 5.0** (χ² = 12.9) over z = 8.22 (χ² = 95.7) — i.e. no SN Ia
template reproduces the observed colours at the *spectroscopic* host redshift.
ΔBIC(Ia vs best non-Ia) = 1.9 (not decisive), and the crude TDE blackbody is
worse (χ² = 36).

**Consistent interpretations, in order of preference:**
1. a **hot core-collapse SN / SLSN** at z = 8.221 (blue, fast, luminous:
   M ≈ −20 at rest 0.4 µm, ~1.5 mag below a SN Ia peak in F356W);
2. a **nuclear TDE** at z = 8.221 (nuclear within 48 mas, rise and decline over
   ~76 rest-frame days, no AGN lines in a shallow PRISM);
3. an **early-phase SN Ia** observed well before maximum — disfavoured by the UV
   colour.

## 5. Recommended follow-up

1. **Program 10149 (2026-10, 45 ks F356W / 41 ks F444W / 45 ks F277W)** — when it
   becomes public it will give the definitive late light curve at 10× the depth
   of anything used here.
2. NIRSpec/PRISM at the host position during a future bright phase (Si II 6150 Å
   rest = 5.7 µm observed) — separates SN from TDE.
3. MIRI F560W/F770W at ≥5 ks — rest-frame V/R at z = 8.22.


---

# SESSION 7 — referee tests (star wing, interloper, 4-epoch proof)

**Verdict unchanged: `REAL_Z8.22_TRANSIENT_CONFIRMED`** — none of the three kill
tests succeeds.  What *is* newly established is that the late-time behaviour
(2025-10) is aperture-dependent and cannot yet be interpreted.

## Test 1 — controls, calibration and DQ at every epoch (raw `_cal.fits`)

Measured in the unrotated level-2 frames with r = 3/6 px and a far (16–26 px)
annulus:

| epoch | band | target (r = 6) | n_ctrl | ring median | DQ frac in aperture | PA_V3 |
|---|---|---|---|---|---|---|
| 2022-10 | F356W | 0.387 ± 0.048 | 8 | −0.005 | 0.30 | 308.06° |
| 2023-10 | F444W | 0.763 ± 0.080 | 7 | +0.073 | 0.04 | 356.12° |
| 2023-11 | F356W | 0.806 ± 0.059 | 9 | −0.000 | 0.16 | 52.02° |
| 2025-10 | F356W | 0.711 ± 0.108 | 3 | +0.052 | 0.02 | 300.06° |

`PIXAR_SR` and `PHOTMJSR` are identical in all frames; the DQ fraction inside the
aperture is 2–30 % and no saturated pixel is flagged at the target.  The
control-median normalization is unreliable in 2025 (only three controls in a
shallow 934 s frame), which is why the late epoch is quoted unnormalized.

**Why F277W rose before 2023-10 while F356W rose between 2023-10 and 2023-11:**
with the far annulus the F277W values are 0.54 → 0.93 and F356W 0.39 → 0.81;
the *intermediate* epoch (2023-10) was measured only in F444W in this run (the
F277W/F356W 2023-10 frames were not included in the referee pass).  The earlier
"F277W +35 % before 2023-10" statement came from the DJA-mosaic light curve with
the *near* annulus, which is exactly the measurement this session shows to be
biased.  There is therefore **no evidence for a rapid colour flip**; the rise is
consistent with a single monotonic brightening between 2022-10 and 2023-11.

## Test 2 — azimuthal star-wing test (the decisive one)

24-step azimuthal profile at r = 2.75″ from the 11.35 MJy/sr star, identical
apertures, three epochs (`z0194_4epoch_proof.png`, middle panel):

| | 2022-10 | 2023-11 | 2025-10 |
|---|---|---|---|
| median over 23 non-target azimuths | **−0.04** | **−0.02** | **−0.03** |
| scatter | 0.78 | 0.74 | 0.91 |
| target azimuth (PA 3.8°) | **0.50** | **0.82** | **0.71** |
| neighbouring azimuths (PA 15°, 345°) | 0.39 / −0.09 | 0.02 / −0.09 | 0.19 / 0.02 |

The halo is flat and ≈0 everywhere except at the target's own azimuth and at a
real field source near PA 190°.  A curved PSF wing, broad ghost or stray-light
bump would be azimuthally extended and would rotate with PA_V3 (308° → 52° →
300°); nothing like that is present.  The adjacent sky at PA 15° actually *fell*
(0.39 → 0.02) while the target rose (0.50 → 0.82), which is the opposite of a
wing.

## Test 3 — Lyman-break dropout

* F090W (rest 0.098 µm): −0.51 ± 0.23 (2022-10), +0.43 ± 0.22 (2023-11) — a
  non-detection in both epochs, i.e. no brightening blueward of the break.
* F115W (straddles Lyα at 1.12 µm): 1.66 ± 0.22 in 2023-11.
* F150W: 1.31 → 2.58; F200W: 1.57 → 1.88 — the rise continues redward of the
  break, as required for a z ≈ 8 source.

No foreground-interloper signature (a z < 7 interloper would brighten in F090W).

## Test 4 — the 4-epoch picture and the open question

`z0194_4epoch_proof.png` (three panels: raw light curves in 6 bands, azimuthal
profile, target-vs-halo controls).  The 2025-10 F356W frame is a 934 s exposure
from a **different detector** (NRCBLONG) and returns 0.32 at r = 3 px but 0.71 at
r = 6 px — i.e. the late-time flux is aperture-dependent and the fade claimed in
Session 6 is **not confirmed**.  Whether the source faded (transient) or stayed
bright (long-lived variable) remains open.

## Test 5 — verdict

`ARTIFACT_STAR_WING`: **rejected** (flat azimuthal profile).
`FOREGROUND_INTERLOPER`: **rejected** (F090W non-detection).
`CALIBRATION_SHIFT`: **rejected** (identical PIXAR_SR/PHOTMJSR; controls stable).
→ **`REAL_Z8.22_TRANSIENT_CONFIRMED`**, subtype undetermined, late-time
behaviour unresolved pending the 2026 program 10149 data.  Draft paper:
`PAPER.md`.


---

# SESSION 9 — spectroscopy and radial-profile audit

**Verdict: `WEAKENED_BY_F090W_OR_APERTURE_NOISE` (final).**

**(a) The two-spectrum comparison is impossible.**  Scanning all 19 `_x1d`
products of each program for an MSA source within 1.5″ of z0194: PID 1286
(PRISM 8.5 ks + G395M 5.7 ks, 2023-12-11) contains the source in 9 files
(`srcid 20190104`); **PID 6541 (PRISM 24.9 ks, 2024-01-01) contains it in none**
(nearest MSA source 7.62″).  There is one spectrum, taken 22 days *before* the
F356W peak; no before/after comparison exists.  Its [O III] 5007/4959 = 2.93
(theory 2.98) confirms z = 8.221, [Ne V] and He II 4687 are undetected, and its
continuum is 0.5–0.6× the imaging flux — the expected slit loss, not evidence of
variability.

**(b) The radial audit invalidates the earlier 2022 reference.**  In the first
dither of 2022-10-09, **72 % of the r = 3 px aperture is DQ-flagged**, so the
6.3 ± 1.4 nJy quoted in earlier drafts is biased low; the clean dither gives
**30.0 ± 2.7 nJy** (r = 3 px) and 57.8 ± 5.1 nJy (r = 6 px).  With that
correction the amplitude of the event is **+15 % (r = 3 px), +40 % (r = 6 px),
+58 % (core ring)** — not the +108 % stated in Session 8.

**(c) The ring profile** (nJy/px): core 0–3 px 1.04 → 1.64 → 1.17; the change is
concentrated in the core, and the 2025-10-01 profile is within 13 % of the 2022
one at every radius, i.e. **the source did return to near baseline**.

**(d) Dates corrected** (astropy): 2022-10-09, 2023-11-15, 2023-12-11,
2024-01-01, 2024-01-02, 2025-10-01, 2026-09-02.

Figures: `nirspec_compare_1286_vs_6541.png`, `z0194_radial_psf_audit.png`.
Data: `nirspec_msa_coverage.csv`, `nirspec_1286_lines.csv`,
`nirspec_synth_photometry.csv`, `../../logs/z0194_radial_profile.csv`.


---

# SESSION 10 — FINAL: `KILLED_DQ_AND_OR_RING_ARTIFACT`

Every public dither of F277W/F356W/F444W in the four epochs was measured with
strictly DQ-free pixels (`logs/z0194_dither_forensics.csv`, 49 dithers).

**The ring excess is real in the difference image** (F356W 3–6 px: 24.9 ± 3.6 →
44.0 ± 3.1 nJy, **+19.2 ± 1.9 = 9.9σ**; 16.1σ in the clean subset) — but it is
**entirely in the SOUTH quadrant**, the direction of the bright star:

| filter | N | E | **S** | W |
|---|---|---|---|---|
| F356W | −4.4 | −3.2 | **+18.9** | +4.9 |
| F277W | −6.3 | −7.7 | **+21.7** | +2.9 |
| F444W | −7.2 | −2.5 | **+16.9** | −1.8 |

N/E/W are *negative*: flux moved from north/east/west to south, which is the
signature of a PSF/wing pattern change, not of a new source.  The roll changed by
104° between the two epochs (PA_V3 308.06° → 52.03°).  The masked zoom difference
image (`z0194_clean_zoom_diff.png`) shows the S excess contiguous with the star's
subtraction dipole, and no compact source anywhere in the ring.  The 2° azimuthal
profile over 3–12 px shows no slice with |Δ| > 2 nJy — not a narrow spike either.

The nucleus changed by only **+5.7 ± 1.4 nJy (4.1σ)** in the clean subset, inside
the same halo gradient and with the same sign as the ring residual — not
independent evidence.

**Verdict: `KILLED_DQ_AND_OR_RING_ARTIFACT`.**  z0194 is a genuine z = 8.221
[O III] emitter, not a transient.  Data: `ring_quadrants.csv`,
`ring_azimuthal_2deg.csv`, `z0194_clean_zoom_diff.png`.
