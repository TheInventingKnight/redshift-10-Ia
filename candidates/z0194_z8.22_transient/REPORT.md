# z0194 — transient at a spectroscopically confirmed z = 8.22 galaxy

**Label: `HIGHZ_TRANSIENT_CANDIDATE`** (was `ARTIFACT` after Session 2; corrected
after the raw `_cal.fits` dither audit requested in Session 3)

* Host: `z0194_53.1357-27.8388`, RA = 53.135694, Dec = −27.838839
* Host redshift: **z_spec = 8.221** (DJA/msaexp NIRSpec, grade 8.3/3)
* Host magnitudes: F277W 28.75, F356W 28.60, F444W 28.28 AB

## What changed since Session 2

Session 2 rejected this host because a z = 8.2 SN Ia would add ~21 nJy while the
observed excess is ~5 nJy ("4× too small"). That argument only excludes a
*peak-brightness* SN Ia. A SN caught on the rise or the decline, or partially
outside a PSF-sized aperture, produces exactly the observed 30–40 % jump in the
total aperture flux. The raw level-2 exposures were therefore audited directly.

## Raw `_cal.fits` per-dither audit (decisive)

| epoch | obsid | filter | exptime | per-dither aperture flux (MJy/sr) | mean ± scatter |
|---|---|---|---|---|---|
| 2022-10-01 (quiet) | 224908640 | F356W | 5669 s | 0.286, 0.310, 0.338, 0.286, 0.317, 0.299 | **0.306 ± 0.020** |
| 2023-11-26 (bright) | 200061690 | F356W | 5669 s | 0.498, 0.380, 0.462, 0.371, 0.384, 0.413 | **0.418 ± 0.051** |

* Ratio bright/quiet = **1.367**; Δ = +0.112 ± 0.023 MJy/sr = **5.0σ**
* The excess is present in **all six dithers** of the bright epoch
  (scatter/formal-error = 1.6), and absent in **all six** dithers of the quiet
  epoch (scatter/err = 0.7). It is **not** a cosmic ray, snowball, wisp,
  persistence or single-pixel artifact.

## Multi-band behaviour (raw aperture photometry, 0.12″ radius)

| band | rest-frame λ at z = 8.22 | 2022-10 | 2023-10 | 2023-11 | excess |
|---|---|---|---|---|---|
| F277W | 0.30 µm | 11.60 ± 0.87 | 11.44 ± 0.77 | 10.59 ± 0.83 | ≈ 0 (scatter/err 0.53) |
| F356W | 0.39 µm | 13.24 ± 0.82 | 13.85 ± 0.68 | **18.42 ± 0.82** | **+5.18 nJy = 29.6 AB** |
| F444W | 0.48 µm | 17.68 ± 1.08 | 20.39 ± 1.04 | 20.12 ± 1.25 | +2.44 nJy = 30.4 AB |

The excess is confined to the red bands (rest-frame B/V) and is absent in the
rest-frame UV (F277W) — the opposite of what a low-z dusty interloper or a
subtraction residual at the core would produce.

## Subtype arena (flat redshift prior, amplitude analytic)

9 difference-flux measurements in three bands:

| model | family | z | χ² | ΔBIC |
|---|---|---|---|---|
| Ia-nugent | Ia | 8.5 | 12.53 | 0.00 |
| Ia-nugent | Ia | 8.0 | 13.50 | 0.97 |
| Ic-nugent | Ib/c | 8.5 | 14.55 | −0.18 |
| IIL-nugent | II | 10.0 | 15.63 | +0.91 |

* Flat-prior **P(8 ≤ z ≤ 12) = 0.988**, P(z > 6) = 1.000, **P(z < 4) = 0.000**
* Ia vs Ib/c is **not** resolved (ΔBIC ≈ 0.2) with 9 points — no subtype claim.

## Honest assessment

* The flux excess is **real at 5σ** and reproduced in every raw dither.
* Its amplitude (29.6 AB in F356W) is ~1.6 mag below a z = 8.2 SN Ia peak
  (27.98 AB), i.e. consistent with a SN observed well off peak, **or** with a
  nuclear flare (AGN/TDE) that cannot be excluded without spectroscopy.
* The event is confined to the 2023-11 visit in our sampling; the rise between
  2023-10-09 and 2023-11-26 is 47 observed days = **5.1 rest-frame days**, which
  is fast for a SN Ia rise but consistent with sparse sampling of a longer rise.
* No evidence for a persistent, multi-year variable (the 2022 and 2023-10 levels
  agree within errors), unlike the blend system at 53.2003 −27.7642.

**Follow-up that would settle it:** NIRSpec/PRISM spectrum at the host position
(Si II 6150 Å rest = 5.7 µm observed; Hα/Balmer at 5.5–6 µm observed) or a MIRI
F560W/F770W epoch pair bracketing the event.

## Files
* `lightcurve.png`, `leaderboard.png`, `pz.png` — Session-2 diagnostics
* `arena_diff_multiband.csv`, `p_of_z_multiband.csv` — this analysis
* `../../validation/cal_audit_z0194.csv`, `cal_audit_z0194q.csv` — raw dithers
