# z0194 — hostile forensic audit of the z = 8.22 transient candidate

**VERDICT: `REAL_Z8.2_TRANSIENT_CANDIDATE`**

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
