# z0194 — hostile forensic audit of the z = 8.22 transient candidate

**FINAL VERDICT (Session 5): `REAL_EXCESS_SINGLE_EPOCH_NEEDS_DATA`**

The brightening is a **real, compact, nuclear, PSF-sized flux change at a
z_spec = 8.221 galaxy**.  It is *not* a diffraction spike, stray light, snowball,
persistence, cosmic ray, background-pedestal, DQ-masking, aperture or
chip-position artifact, and it survives a same-detector control test.  What is
still missing is post-2023 coverage: the decline that would prove a transient
(rather than a slow variable) has never been observed.

*(Session-4 intermediate verdict was `REAL_Z8.2_TRANSIENT_CANDIDATE`.)*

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
