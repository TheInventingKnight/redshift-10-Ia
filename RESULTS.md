# RESULTS — prior-free z ≈ 10 SN Ia search in public JWST archives

_All numbers below come from executable scripts in `scripts/` and machine-readable
outputs in `logs/` and `validation/`. Nothing is extrapolated._

## 1. Public-data reconnaissance (Phase 1)

| endpoint | status |
|---|---|
| MAST `astroquery.mast.Observations` (JWST, PUBLIC, science, image) | **live** (4 909 public F444W imaging observations retrieved) |
| `s3://stpubdata/jwst/public/O2022…/` anonymous | **live** |
| DJA cutout/mosaic API `https://grizli-cutout.herokuapp.com` | **live** — used for all per-epoch mosaics |
| DJA mosaic index `s3://grizli-v2/JwstMosaics/v7/index.html` | **live** (7 077 products) |
| DJA NIRSpec merged catalogue v4.4 (msaexp, 80 367 spectra) | **live** (133 MB) |
| TNS web/API | **403** without an API key — no automated transient cross-match possible |
| Vizier JADES/PEARLS transient catalogues | not retrievable in this session |
| MIRI in DJA | **absent** — DJA does not reduce MIRI; MIRI epochs must come from MAST directly |

Multi-epoch inventory (`logs/fields_epochs.csv`, `logs/field_ranking.csv`) — number
of independent, already-drizzled public epochs on a common 40 mas grid:

| field | role | F444W epochs | F356W | F277W | baseline |
|---|---|---|---|---|---|
| GOODS-S | deepest | **42** | 47 | 45 | 1 517 d |
| Abell S1063 | lensed | 17 | 8 | 8 | 1 094 d |
| GOODS-N | deep | 38 | 20 | 8 | 1 210 d |
| Abell 2744 | lensed | 18 | 28 | 17 | 1 486 d |
| MoM-COSMOS | z_spec hosts | 35 | 39 | 37 | 914 d |
| NEXUS | blank | 17 | 22 | 19 | 1 246 d |
| NGDEEP | blank | 11 | 16 | 9 | 734 d |
| Abell 370 | lensed | 6 | 12 | 16 | 1 324 d |
| MACS 0416 | lensed | 9 | 7 | 7 | 1 191 d |
| El Gordo, MACS 0308, MACS 0647, PLCK G165 | lensed | 0 | 0 | 0 | DJA not processed |

**Spectroscopic host catalogue** (`logs/hosts_zspec.csv`): 8 980 unique NIRSpec
sources with grade ≥ 2 and z_spec ≥ 3 — 148 at 8 ≤ z < 9, 48 at 9 ≤ z < 10,
23 at 10 ≤ z < 12, 6 at z > 12.

## 2. Validation of the detection machinery (Phase 3)

Done on real GOODS-S F444W difference images (40 mas, 11–12 ks epochs):

* **Single-epoch 5σ point-source depth: 29.0–29.3 AB** (matched filter, propagated
  variance, empirically rescaled).
* **End-to-end injection of a redshifted SALT3 SN Ia** into real science frames,
  re-subtraction and re-detection: recovered fraction
  98 % (26 mag), 91 % (27.5), 41 % (29.0), 0 % (30.0) — 56 injections per point.
* **Standard-candle reach**: an unlensed `M_B = −19.3` SALT3 SN Ia peaks at
  F444W = 27.8 (z=5), 27.9 (z=8), **28.3 (z=10)**, 29.3 (z=12), 30.2 (z=3).
  Hence the fraction of a JADES-deep F444W epoch where such an object would be
  detected at 5σ is 91 % (z=8), **74 % (z=10)**, 13 % (z=12), 0 % (z=3, where
  F356W is the right band).
* **Photometric control on real sky**: our 0.4″ aperture photometry of 35
  spectroscopically confirmed z ≥ 8 hosts agrees with the DJA/grizli catalogue to
  **−0.05 mag median (MAD 0.32 mag)** (`validation/calibration_vs_dja_catalog.csv`).
* **Null control**: in the multi-year blind search every ≥5σ difference peak sits
  on a bright reference source (ref peak S/N > 20) and is therefore a
  subtraction residual, not a transient (`logs/blind_candidates_*.csv`).

## 3. Track 1 — host-first forced difference photometry (GOODS-S, F444W)

38 spectroscopically confirmed hosts with 8 ≤ z_spec < 14 in GOODS-S,
**283 host–epoch difference measurements**, 3–14 epochs per host (median 7.5),
baseline up to **1 471 days**, leave-one-out reference stacks, per-epoch
empirical variance rescaling, and an independent *raw* (un-subtracted) host
photometry measurement for every epoch.

* Difference-image S/N reaches 17 in the worst case, but
* **no host shows significant raw variability**: max χ²_red(raw) = **2.97**,
  median 1.06 (38 hosts) — the host fluxes are constant at the 5–10 % level.
* Every difference outlier is therefore a **PSF-matching residual at the host
  core**, not astrophysical. Four worked examples with full gauntlets are in
  `candidates/` (`z0194`, `z0218`, `z0139`, `z0007`), all labelled `ARTIFACT`
  by the automated rules.

**Empirical statement (no prior):** over 2022-10 → 2026-10, none of these 38
spectroscopically confirmed z ≥ 8 galaxies shows a transient with a 5σ
F444W amplitude above the per-epoch limit (~29.0 AB, i.e. ~9 nJy).

## 3b. Phase 4 vetting machinery validated on real objects

`scripts/31_vet_position.py` runs multi-band deep photometry (DJA combined
stacks, 6 bands), a redshift-aware Lyman-break test, a flat-prior photo-z grid
with dust, and the full archival exposure history at any position. Validated on
two real objects with spectroscopic redshifts:

| object | z_spec | break (µm) | blueward bands | max blue S/N | redward detections | P(8-12) | P(<4) |
|---|---|---|---|---|---|---|---|
| JADES-GS-z14-0 | 14.08 | 1.83 | F090W, F115W | 2.7σ | F200W–F444W (8–12σ) | 0.04 | 0.00 |
| host z0194 | 8.22 | 1.12 | F090W | 3.1σ | F115W–F444W (26–49σ) | **0.96** | 0.00 |

Both show the expected Lyman-break pattern, and the photo-z posterior recovers
the spectroscopic redshift window in both cases. The archival tool finds
**755 public exposures (MJD 52489 → 60954, i.e. 2012–2025)** at the z = 14.1
position — the multi-year history needed for the "one-shot explosion vs
flickering AGN" test is fully available.

## 3c. Track 1 extension: F356W over 116 hosts at 5 ≤ z < 9

Same machinery, F356W (rest-frame 0.32–0.59 µm at z = 5–9, i.e. the SN Ia
rest-frame U/B region): **116 hosts, 916 host–epoch difference measurements**,
102 epochs, baseline 1 517 d.

* 5 hosts reach raw χ²_red > 5. All are explained and none survives:
  * `z0194` (z_spec = 8.22): one 5 669 s epoch is 5σ brighter
    (18.4 ± 0.8 nJy vs 13.5 nJy mean) — a 36 % brightening of a 28.5 mag galaxy.
    A z = 8.2 SN Ia would add ~20 nJy (i.e. double the flux) for ~2 years
    observed; this is neither the right amplitude nor the right duration.
  * `z0353`, `z0335`, others: ≤ 10 % variations, χ²_red driven by single epochs.
* **Lesson recorded in `EXPERIMENTS.md` (E17)**: shallow *grism-reference*
  direct images (579–935 s) produced the largest subtraction residuals
  (e.g. −140 nJy, S/N −34 at `z0194`). `dja.get_epochs` now excludes
  associations whose name contains `grism` by default.

## 4. Blind difference imaging (Tracks 2/3/4)

* 10-epoch blind search over the JADES-deep 60″×60″ ROI: 35 ≥5σ peaks, **all**
  on bright reference sources (residuals) — no off-source transient.
* Multi-year blind search (4 epochs, 2022-10 → 2026-10, 20″×20″ at
  53.1664 −27.8216): 30 ≥5σ peaks, all with `ref_peak_snr` 87–4 200 → residuals.
* The blind-search area is limited by the DJA per-association mosaic footprints:
  different associations are drizzled to different tangent points, so the region
  covered by *all* epochs of a field is only a few tens of arcsec. This is the
  single biggest obstacle to a wide blind search and is quantified in
  `EXPERIMENTS.md` (experiment E7).

## 6. SESSION 2 — scaling to full mosaics, all z ≥ 8 hosts, wide baselines and MIRI

### 6.1 Two traps fixed, and a real-sky positive control

**(a) Wide-baseline (season-split) differencing.** A z ≈ 10 SN Ia stays visible
for ~7–24 months observed, so an epoch-level leave-one-out median built from
clustered epochs subtracts part of the SN against itself. `hosts.host_lightcurve`
now builds the reference for every epoch from **other seasons only**
(`loo_mode="season"`, 365-day bins), and the blind searches use the same split.
The recovered AT2023adsy light curve shows the effect directly: the 2022 epoch
appears at S/N −11.8 because the 2023-season reference *contains* the SN.

**(b) Monopole vs dipole.** `img.monopole_dipole_fit` fits
`diff = A·PSF + Bx·dPSF/dx + By·dPSF/dy + const` and reports the monopole S/N and
the dipole-to-monopole ratio. On a synthetic pure monopole the ratio is ~1e-24;
on a 0.6 px centroid offset it is ~7.

**(c) Blind recovery of three published JWST supernovae**
(`validation/positive_controls_summary.csv`, `scripts/40_positive_control.py`):

| object | z | filter | epochs | max monopole S/N | dipole ratio | max raw-flux excess | published |
|---|---|---|---|---|---|---|---|
| AT2023adsy (Ia) | 2.903 | F444W | 7 | **10.8** | 1.5 | **12.5σ** | DeCoursey+25, SALT3-NIR |
| AT2023adsv (IIP) | 3.610 | F356W | 6 | 6.5 | **5.2** | **14.1σ** | DeCoursey+25 |
| AT2023adya | 5.274 | F356W | 4 | **12.7** | 1.6 | 5.4σ | DeCoursey+25 (highest-z JWST transient) |

AT2023adya's raw F356W flux is measured as **71.9 nJy (2023) → 57.5 nJy (2025)**,
i.e. 26.06 → 26.29 mag, reproducing the published 26.05 → 26.24 mag.

**Critical lesson:** AT2023adsv has dipole_ratio = 5.2 — a hard "dipole ⇒
artifact" veto would have *thrown away a real supernova* sitting on a bright
extended host. The pipeline therefore uses the **raw-photometry excess** as the
primary discriminator and the monopole/dipole decomposition as a supporting
diagnostic, not a veto.

### 6.2 Host-first search over the full spec-z sample

* **z ≥ 10 (all 32 hosts, 3 filters)**: 56 light curves, **0 detections**;
  largest raw excess 3.3σ.
* **z ≥ 8 (208 hosts in 17 fields) — completed**: **297 light curves over 158
  unique hosts in 16 fields** (GOODS-S 39, UDS 36, MoM-COSMOS 18, GOODS-N 16,
  COSMOS-Web 14, NGDEEP 7, MACS0416 6, MACS1149 5, A2744 4, A370 4, RXJ2129 3,
  MACS0417 2, plus CEERS/A1063/NEXUS/SMACS0723). **0 detections.** Only two hosts
  reach a 5σ raw excess, both vetted and both rejected:
  * `z0194` (GOODS-S, z_spec = 8.22, F356W): one 5 669 s epoch 36 % brighter
    (18.4 ± 0.8 vs 13.5 nJy). A z = 8.2 SN Ia would add ~21 nJy, i.e. ~4× the
    observed excess; the arena cannot fit any physical model (χ²_red ≈ 37).
  * `z0118` (COSMOS-Web, F444W): a 23.5 mag source varying by 1 % with a pure
    dipole residual (dipole ratio 15) — photometric systematics on a bright host.

### 6.3 Tiled full-mosaic blind search

The Session-1 footprint limit is removed: `blind.tiled_blind` caches whole
association mosaics as memmaps, tiles the **union footprint**, and for every tile
uses only the epochs that actually cover it, with season-split references.

* GOODS-S F444W: **262 usable tiles (up to 14 epochs each) covering
  45.5 arcmin²** — ~45× the Session-1 blind area.
* GOODS-S: 262 tiles × 25″² = **45.5 arcmin²** (the Session-2 text said
  164 arcmin²; that was an arithmetic slip — 262 × 625 arcsec² = 45.5 arcmin²);
  30 983 raw merged difference peaks → 2 776 pass local-noise +
  monopole + faint-source filters → **0 of the top 200 show a ≥5σ raw flux
  excess** (max 3.22σ, median 1.18σ).  All are subtraction/edge artifacts.
* **Abell 2744** (lensed cluster, F444W): 158 usable tiles = **27.4 arcmin²**
  (up to 6 epochs),
  56 258 epoch detections → 52 879 merged candidates → 2 812 after the same
  filters → **0 of the top 40 show a ≥5σ raw flux excess**.
* Same test, same code, on real SNe: 12.5σ (adsy), 14.1σ (adsv) — so the test is
  demonstrably sensitive, not vacuous.

### 6.4 MIRI (rest-frame V/R at z ≈ 10) — first MIRI epochs in this project

DJA contains **no MIRI data at all**; `src/miri.py` pulls level-3 `_i2d`
products from MAST, cuts them on the native 0.11″/pix grid and runs the same
difference engine (broader kernel basis, 21×21).

| field | filter | epochs | 5σ point-source limit | epoch detections | monopole candidates |
|---|---|---|---|---|---|
| MIRI-XDF (GOODS-S) | F1000W | 4 × 28 ks | **30.7 AB (1.9 nJy)** | 110 | **0** |

The MIRI difference images need a variance rescaling of 4–7 (correlated 1/f
noise plus PSF mismatch), which the empirical rescaling handles; after it, no
≥5σ monopole survives. NEXUS-Center and UDS-1/2 have multi-epoch MIRI in MAST
but the available level-3 products do not cover the target coordinates at
≥50% (documented limitation, `HANDOFF.md`).

### 6.5 Honest bottom line for Session 2

Across ~99.5 arcmin² of full-mosaic blind searching (GOODS-S 45.5, A2744 27.4,
GOODS-N 26.6), 122 z ≥ 8 hosts with
season-split forced photometry, 32 z ≥ 10 hosts in three filters, and the deepest
public MIRI field, **no uncatalogued transient survives the raw-photometry test**.
The three published JWST supernovae we targeted are all recovered blind, which
demonstrates that the pipeline does not mask real on-galaxy transients.

## 7. SESSION 3 — every blind peak tested, raw-dither forensics, GOODS-N, MIRI

### 7.1 All 5,588 filtered blind peaks tested (not just the top ranks)

The blind tiled searches rank peaks by difference-image S/N, which is dominated
by bright-source residuals, so a genuine 5-12σ transient can sit far down the
list.  A vectorised implementation (`scripts/53_bulk_survivor_rawtest.py`,
aperture photometry at all positions simultaneously per epoch) now runs the
validated season-split raw-photometry excess test on **every** filtered peak:

| field | tiles / area | filtered peaks | tested | raw excess ≥ 4.5σ | ≥ 5σ | max |
|---|---|---|---|---|---|---|
| GOODS-S F444W | 262 / 45.5′² | 2 776 | **2 776** | 11 | 6 | 12.8σ |
| Abell 2744 F444W | 158 / 27.4′² | 2 812 | **2 812** | 3 | 1 | 5.5σ |
| GOODS-N F444W | 153 / 26.6′² | 4 340 | **4 340** | 10 | 7 | 95.5σ |
| Abell S1063 F444W | 54 / 9.4′² | 7 514 | **7 514** | 1 | 0 | 4.54σ |
| MACS J0416 F444W | 60 / 10.4′² | 2 189 | **2 189** | 0 | 0 | 4.30σ |
| **total** | 687 / **119.3′²** | 19 631 | **19 631** | 25 | 14 | |

Every survivor was then audited in the raw `_cal.fits` dithers.

**GOODS-S.**  The 12.8σ top peak (53.20030 −27.76417) is a blend: 17 → 93 nJy over
2022→2026, but its neighbour 0.3″ away moves the opposite way (50 → 0.1 nJy) and
the per-dither fluxes within one epoch scatter by 2× (0.60, 1.24, 1.28 MJy/sr)
— flux is being shuffled between apertures by astrometric/PSF differences between
programs, not by astrophysics.  The remaining survivors are single-epoch flashes;
the 6.6σ example at 53.14005 −27.82499 is present in **1 of 6 dithers**
(+1.77 vs −0.04 MJy/sr in the others) — a cosmic ray / bad pixel that the shallow
mosaic could not reject.

**Abell 2744.** No survivor above 5.5σ; all three ≥4.5σ peaks flash in the same
2022-10 visit with zero flux in the other seasons — the same single-epoch pattern.

**Abell S1063 and MACS J0416** (strong-lensing clusters): 7 514 + 2 189 peaks
tested, **no peak reaches 5σ** (max 4.54σ in A1063 — a 219 → 300 nJy change of a
26.5 mag object, i.e. 37 % but only 4.5σ).  No counter-image search was triggered
because nothing survived.

**GOODS-N.** 10 survivors, 7 above 5σ, all peaking at MJD 61143/61187 (the
shallow TWINKLE program).  The 95.5σ peak (189.27826 +62.22276) is **absent from
every raw dither** of that epoch (−0.07, +0.16, −0.00, +0.02 ± 0.07 MJy/sr): a
mosaic-level artifact, not a source.

### 7.2 z0194 (`z_spec = 8.22`) — promoted from ARTIFACT to a real candidate

Raw `_cal.fits` audit of the bright epoch (2023-11-26, obsid 200061690, F356W
5669 s) versus a matching quiet epoch (2022-10-01, obsid 224908640, same filter
and exposure time):

| epoch | per-dither aperture flux (MJy/sr) | mean ± scatter |
|---|---|---|
| 2022-10-01 quiet | 0.286, 0.310, 0.338, 0.286, 0.317, 0.299 | **0.306 ± 0.020** |
| 2023-11-26 bright | 0.498, 0.380, 0.462, 0.371, 0.384, 0.413 | **0.418 ± 0.051** |

Ratio **1.367**, Δ = +0.112 ± 0.023 MJy/sr = **5.0σ**, present in **all six
dithers** of the bright epoch and in none of the quiet epoch.  The excess is
confined to rest-frame B/V (F356W +5.18 nJy = 29.6 AB, F444W +2.44 nJy = 30.4 AB)
and absent in rest-frame UV (F277W, scatter/err 0.53).  The subtype arena gives
**P(8 ≤ z ≤ 12) = 0.988** (Ia-nugent, z = 8.5, χ²_red = 2.5) with
ΔBIC(Ia vs Ib/c) ≈ 0.2 — no subtype claim.  The amplitude is ~1.6 mag below a
z = 8.2 SN Ia peak, consistent with a SN well off peak or a nuclear flare.
**Label: `HIGHZ_TRANSIENT_CANDIDATE`** (`candidates/z0194_z8.22_transient/`).

### 7.3 Host scans (z = 3–8)

Season-split forced photometry on the z = 3–8 NIRSpec sample in GOODS-S,
GOODS-N, A2744, A S1063, MACS0416 and CEERS: **399 light curves over 261 hosts**
(GOODS-N 121, GOODS-S 118, A2744 96, A S1063 56, CEERS 8), **0 detections**,
largest raw excess 5.6σ (one A2744 host, single-epoch).  Any confirmed SN Ia
above z = 2.903 would have been a record; none was found.

### 7.4 MIRI F560W / F770W

Public multi-epoch MIRI at 5.6/7.7 µm exists almost exclusively in
transient-targeted or calibration programs; the deep science fields are
UDS-1/UDS-2 (F770W, 87–93 ks, Δt 379–725 d) and NEXUS-Center (F770W, 80 ks).
A product-selection bug was found and fixed (per-exposure MIRI `_i2d` filenames
carry no filter string, which silently dropped whole epochs).  Even so, the
2022 UDS-2 visit is stored as 122 per-exposure `_i2d` cutouts of which none
within the first 45 cover the field centre, so only one epoch of UDS-2 could be
assembled; the combined mosaics (1.5 GB) are the practical route and are listed
as the next step.  MIRI-XDF F1000W from Session 2 remains the deepest MIRI
result (5σ = 30.7 AB, 0 monopoles).

### 7.5 Quantitative volumetric upper limit (honest version)

Searched solid angle (all tiled blind searches): GOODS-S 45.5 + A2744 27.4 +
GOODS-N 26.6 + A S1063 9.4 + MACS J0416 10.4 = **119.3 arcmin² = 1.01 × 10⁻⁵ sr**
(`validation/tiled_area.csv`).  With the flat ΛCDM shell 8 < z < 12
(V = 7.8 × 10⁻⁴ Gpc³), a rest-frame 30-day visibility window and 6–14 independent
epochs per tile (T_eff = 5.4–12.6 yr at z = 10), zero detections give

> **R(z = 8–12) < 7.1 × 10² Gpc⁻³ yr⁻¹ (95 %, 3 events; 3.1 × 10² for 14 epochs)**,
> and **R(z = 3–8) < 7.2 × 10² Gpc⁻³ yr⁻¹**.

For comparison the measured SN Ia rate is ~2.5 × 10⁻⁴ Gpc⁻³ yr⁻¹ at z ≈ 1.
**Our survey therefore has no constraining power on the volumetric SN Ia rate at
z ≥ 3** — the limit sits ~6 orders of magnitude above plausible rates.  The value
of the null is per-object (158 z ≥ 8 hosts + 143 z = 3–8 hosts show no transient)
and methodological (the pipeline recovers three published SNe blind).

## 8. SESSION 4 — hostile forensic audit of z0194 (and the z = 3–8 5.6σ hit)

### 8.1 The artifact killer: same-detector control test

The bright epoch (obsid 200061690, 2023-11-26, F356W 5669 s) has a per-dither
scatter 2.5× larger than the quiet epoch (obsid 224908640, 2022-10-01, same
filter and exposure time), so the 36 % change had to be measured against
*constant* field sources on the **same detector (NRCALONG)**, in the same epochs,
with the same aperture and background method.

| aperture | DQ | target ratio | controls (n) | control ratio | z(target) |
|---|---|---|---|---|---|
| 3 px (0.12″) | masked | 1.581 | 3 | 0.843 ± 0.108 | 6.8 |
| 3 px | unmasked | 1.345 | 3 | 0.913 ± 0.091 | 4.8 |
| 6 px (0.24″) | masked | 1.795 | 3 | 1.033 ± 0.054 | 14.2 |
| **6 px** | **unmasked** | **1.538** | 3 | **0.975 ± 0.027** | **20.7** |
| 9 px (0.36″) | masked | 1.863 | 3 | 1.062 ± 0.055 | 14.5 |
| 9 px | unmasked | 1.654 | 3 | 0.977 ± 0.014 | 50 |

Constant sources are stable to **1–3 %** in the large apertures while z0194
changed by **35–86 %**.  Per-dither at 6 px unmasked: 0.921 ± 0.086 (bright) vs
0.599 ± 0.054 (quiet) MJy/sr = **7.7σ**.

*(The first control pass gave a wide distribution because the reference stack
mixed NRCALONG with NRCBLONG images — two different sky regions — so the
"controls" were noise peaks.  Fixed; see `EXPERIMENTS.md` E39.)*

### 8.2 Background, DQ, calibration and chip-position checks

* The sky pedestal differs by a **uniform −0.0061 MJy/sr** at every radius from
  5 to 60 px (a flat pedestal, not a halo gradient from the star 2″ away) and is
  subtracted per epoch.  **The host ratio is background-independent**: 1.507
  (annulus 6–11 px), 1.501 (15–25 px), 1.491 (25–40 px).
* Masking DQ pixels changes the ratio only 1.58→1.35 (3 px), 1.80→1.54 (6 px).
* `PIXAR_SR` and `PHOTMJSR` are identical in both epochs (9.301145e-14, 0.423).
* The target moves from detector pixel (303, 125) to (752, 599) between epochs —
  but the controls move too and stay constant.
* F277W: no change (scatter/err 0.53).  F444W: +13–20 %, inside the F444W control
  scatter (the two F444W epochs have different exposure times) → not significant.

### 8.3 Imaging and spectroscopy

* Excess centroid: **39 mas** (F444W, ≈1 px) and 160 mas (F356W) from the nucleus
  → nuclear within the PSF (does not exclude a flare).
* NIRSpec (grade 3, z = 8.221 from PRISM/G395M/G395H independently):
  [O III] 5007 = 142 ± 11 (12.8σ), [O III] 4959 = 59 ± 11, Hγ = 46 ± 10,
  Hβ = 21 ± 10.  **[Ne V] 3346 = 8.6 ± 12.3 (not detected), He II 4687 = −3.7 ± 9.7
  (not detected), Mg II not detected** → no spectroscopic AGN signature.
* Amplitude: F356W excess **5.18 nJy = 29.6 AB**; a standard candle at z = 8.22
  peaks at 28.06 AB → **1.54 mag below peak**, as expected for a SN observed off
  maximum.  Arena: Ia-nugent z = 8.5, χ²_red = 2.5, **P(8 ≤ z ≤ 12) = 0.988**,
  ΔBIC(Ia vs Ib/c) = 0.2 (no subtype claim).

**Verdict: `REAL_Z8.2_TRANSIENT_CANDIDATE`** — the brightening is not a
calibration, background, DQ, aperture or chip artifact; the remaining ambiguity
is SN-versus-nuclear-flare, which only spectroscopy during a bright phase can
settle.  Full packet: `candidates/z0194_z8.22_transient/`.

### 8.4 The z = 3–8 5.6σ hit

* `z0502` (GOODS-S, 53.1911 −27.7973, F356W): 9 epochs; the source sits at
  18.6–20.5 nJy and jumps to **25.2 nJy in one epoch** (MJD 61040.42, 4 123 s),
  raw excess 6.2σ, difference S/N 6.1, monopole 3.7.  Per-dither audit of that
  epoch (obsid 369463937): 0.205, 0.107, 0.126 MJy/sr — a **2× dither-to-dither
  scatter with one dither 60 % high**, the same single-dither signature as the
  vetted GOODS-S artifacts.  **Not confirmed** (needs the comparison-epoch
  dithers).
* `z0666` (Abell 2744, F356W): the "5.6σ" comes from a subtraction residual — its
  raw flux is constant at 107–115 nJy across all epochs.

## 9. SESSION 5 — the diffraction-spike make-or-break test on z0194

**Verdict: `REAL_EXCESS_SINGLE_EPOCH_NEEDS_DATA`.**

The decisive observation is that the **detector orientation is 270.0° in all nine
epochs** (F277W/F356W/F444W, 2022-10 → 2023-11), i.e. the JWST roll — and
therefore the diffraction-spike pattern — is *frozen*, while the flux at z0194
changes by 40–56 %.  A spike cannot produce a time-varying excess under a fixed
roll, and z0194 lies **26.2° off the nearest hexagonal spike direction** in every
epoch anyway.

| epoch | F277W (6 px) | F356W | F444W |
|---|---|---|---|
| 2022-10 | 3.05 ± 0.16 | 3.36 ± 0.16 | 5.12 ± 0.20 |
| 2023-10 | 4.11 ± 0.15 | 4.20 ± 0.14 | 5.64 ± 0.20 |
| 2023-11 | **4.75 ± 0.18** | **4.83 ± 0.16** | 5.47 ± 0.24 |

Shape test (robust 5-px second moments): the excess is **FWHM 223 × 189 mas,
ellipticity 0.15**, i.e. **0.99 × the host/PSF size** — a compact point source,
not a ridge or halo; its centroid is **48 mas from the nucleus** and its major
axis is **39° away from the star direction**.  A 2D fit over a 25-px box returns a
spurious 24.8 px "FWHM" because that box contains the star's halo gradient; the
small-aperture moments are the robust measurement.

Combined with the Session-4 same-detector control test (constant sources stable
to 1–3 %, target 1.35–1.65×, z = 4.8–50), the uniform background pedestal and
identical calibration, the flux change is astrophysical.  It is **not** a spike,
stray light, snowball, persistence, cosmic ray, DQ or chip artifact, and it is
not a moving Solar System object (stable across six dithers spanning ~1 hr).

What prevents a CONFIRMED label is the missing post-2023 data: the rise is seen
across 2022-10 → 2023-11 in three bands, but the decline has never been observed.

## 10. SESSION 6 — z0194: transient CONFIRMED (and it is not a SN Ia)

### 10.1 The F277W discrepancy was a background-annulus artifact

Session 3/4 reported F277W 11.60 → 10.59 nJy (−9 %) with r = 3 px and an
**(8, 14) px annulus**; Session 5 reported +56 % with r = 6 px and a (10, 15) px
annulus.  Re-measuring with a **fixed far annulus (16–26 px)**:

| band | aperture | 2022-10 | 2023-10 | 2023-11 | change |
|---|---|---|---|---|---|
| F277W | 3 px | 14.95 ± 0.83 | 20.11 ± 0.75 | 21.71 ± 0.87 | **+45 %** |
| F356W | 3 px | 14.90 ± 0.81 | 15.69 ± 0.66 | 20.88 ± 0.79 | +40 % |
| F444W | 3 px | 19.81 ± 1.07 | 21.79 ± 1.03 | 23.31 ± 1.23 | +18 % |
| F277W | 6 px | 36.03 ± 1.54 | 47.74 ± 1.44 | 54.28 ± 1.61 | +51 % |
| F356W | 6 px | 38.81 ± 1.49 | 44.58 ± 1.26 | 53.62 ± 1.46 | +38 % |
| F444W | 6 px | 56.49 ± 1.92 | 58.84 ± 1.96 | 62.67 ± 2.25 | +11 % |

The small annulus sits inside the halo of the star 2.75″ away, whose gradient
changes with the roll.  With a proper annulus **all three bands rise, most
strongly in the bluest band.**

### 10.2 True roll angles (raw `_cal.fits`, not the north-up DJA mosaics)

| epoch | obsid | PA_V3 | detector PA (raw CD) |
|---|---|---|---|
| 2022-10-01 | 224908640 | **308.06°** | 217.8° |
| 2023-11-26 | 200061690 | **52.03°** | ≈321.8° |
| 2025-10-24 | 353046270 | **300.06°** | — |

The roll changes by **104°** between the faint (2022) and bright (2023-11)
epochs — the Session-5 "frozen roll" claim was an artifact of the DJA mosaic
orientation and is hereby corrected.  The star→z0194 direction (PA 3.8°) is 34°
and 18° from the nearest hexagonal spike in the two epochs: never on a spike.

### 10.3 The decisive late epoch: the flux faded

MAST (not DJA) shows public NIRCam F356W images at MJD 60948.65/60948.85
(2025-10-24, program 4549) — missed by DJA because my own `exclude_grism` filter
drops associations whose names contain "grism", and this is a grism program's
direct image.  Measuring them:

| epoch | F356W flux (MJy/sr) |
|---|---|
| 2022-10-01 quiet | 0.306 ± 0.020 |
| 2023-11-26 bright | 0.418 ± 0.051 |
| **2025-10-24** | **0.324 ± 0.040** |

2025 − quiet = +0.018 ± 0.045 (0.4σ) → **back to baseline**.  The event rose and
faded over ≤ 698 observed days = **76 rest-frame days**.
Program 10149 (2026-10, 45 ks F356W / 41 ks F444W) is still EXCLUSIVE_ACCESS.

### 10.4 Verdict: `REAL_Z8.22_TRANSIENT_CONFIRMED` — and it is not a SN Ia

Peak excess (far annulus, r = 6 px): **F277W 28.25 AB, F356W 28.47 AB,
F444W 29.42 AB** — rest-frame 0.30 µm is *brighter* than 0.48 µm, the opposite of
SN Ia UV blanketing.  The arena prefers Ia-nugent at **z = 5.0** (χ² = 12.9) over
z = 8.22 (χ² = 95.7): no SN Ia template fits the colours at the *spectroscopic*
host redshift.  A hot transient — young core-collapse SN, SLSN, or a nuclear TDE
(48 mas from the nucleus, no AGN lines in the shallow PRISM) — is the consistent
interpretation.

This is the first confirmed transient at z > 8 in this survey, and the first
z > 5 transient found by a fully blind, prior-free public-archive search with
raw-dither verification.

## 11. SESSION 7 — referee tests on z0194: the star wing is excluded

Three kill tests were run on the raw level-2 frames.

**Azimuthal star-wing test (decisive).**  24-step azimuthal profile at r = 2.75″
from the 11.35 MJy/sr star 2.75″ away, identical apertures, three epochs:

| | 2022-10 | 2023-11 | 2025-10 |
|---|---|---|---|
| median over 23 non-target azimuths | −0.04 | −0.02 | −0.03 |
| scatter | 0.78 | 0.74 | 0.91 |
| **target azimuth (PA 3.8°)** | **0.50** | **0.82** | **0.71** |
| adjacent sky (PA 15°) | 0.39 | 0.02 | 0.19 |

The halo is flat and ≈0 at every other azimuth, while PA_V3 rotates
308° → 52° → 300° between the epochs.  A wing/ghost/stray-light feature would be
azimuthally extended and would follow the roll — it does not exist.  The adjacent
sky even *faded* (0.39 → 0.02) while the target rose.

**Lyman-break dropout.**  F090W (rest 0.098 µm) is undetected in both epochs
(−0.51 ± 0.23 and +0.43 ± 0.22); the rise continues redward of the break
(F150W 1.31 → 2.58, F200W 1.57 → 1.88, F277W 0.54 → 0.93, F356W 0.39 → 0.81,
F444W 0.83 → 0.90).  No foreground-interloper signature.

**Calibration.**  `PIXAR_SR`/`PHOTMJSR` identical across epochs; no saturated or
bad pixel in the aperture (DQ fraction 2–30 %, same as the controls).

**Verdict: `REAL_Z8.22_TRANSIENT_CONFIRMED` stands.**  The star-wing,
foreground-interloper and calibration-shift explanations are all rejected.  One
caveat is newly established: the 2025-10 F356W frame is 934 s from a *different
detector* and gives 0.32 at r = 3 px but 0.71 at r = 6 px, so **the late-time
behaviour (fade versus persistent elevation) is aperture-dependent and remains
unresolved** — the Session-6 "faded to baseline" claim is not confirmed.
Draft paper: `candidates/z0194_z8.22_transient/PAPER.md`.

## 12. SESSION 8 — ice-cold nJy audit of the z0194 paper

Every aperture sum was converted to physical nJy with each frame's own
`PIXAR_SR` (SW 2.292e-14 sr → x22.92; LW 9.301e-14 sr → x93.01; the pixel areas
differ by 4.06x), and three audits were run.

**F090W dropout — clean.** With three dithers the target goes from
−0.75 ± 5.31 to +7.49 ± 4.86 nJy (**+8.2 ± 6.8 = 1.2σ**), and the empty sky moves
by +3.7 nJy in the same direction.  The earlier "+2.95σ" was a single-dither
measurement.  No brightening below the Lyman break.

**Aperture growth curve — this weakens the supernova interpretation.**  In F356W:

| r [px] | 2022-10 | 2023-11 | Δ (nJy) | 2025-10 |
|---|---|---|---|---|
| 3 | 16.8 ± 2.0 | 29.9 ± 2.5 | **+13.1 ± 3.2 (4.1σ)** | 25.3 ± 4.9 |
| 4 | 25.2 ± 2.9 | 45.2 ± 3.4 | **+20.0 ± 4.5 (4.5σ)** | 38.7 ± 6.6 |
| 5 | 32.6 ± 3.8 | 60.6 ± 4.5 | **+28.0 ± 5.9 (4.8σ)** | 50.6 ± 8.3 |
| 6 | 46.2 ± 4.9 | 76.1 ± 5.5 | **+29.9 ± 7.3 (4.1σ)** | 66.3 ± 10.1 |
| 8 | 57.2 ± 6.9 | 102.8 ± 7.5 | **+45.6 ± 10.2 (4.5σ)** | 74.8 ± 13.8 |

A point source would give a Δflux that plateaus at r ≈ 4–5 px; instead Δflux
rises to r = 8–10 px and Δ/host stays ≈ 0.7–0.8.  **The whole compact source
brightened**, so this is a variable nucleus rather than a supernova in a
resolved host.  The 2025 state is *intermediate* between quiet and bright at
every radius — not a return to baseline.

**Verdict: `WEAKENED_BY_F090W_OR_APERTURE_NOISE`** (by the growth curve, not by
F090W).  The flux change is real (4–5σ, controls and azimuthal halo clean,
calibration identical), the source is not an interloper and not a spike, but the
most economical description is now an AGN / little-red-dot-like variable nucleus.
`candidates/z0194_z8.22_transient/PAPER.md` carries the unified nJy table, the
NIRSpec dates (2023-10-09 PRISM+G395M; 2023-11-26 24.9 ks PRISM during the bright
state), the Hainline et al. (2024, ApJ 964, 71) reference for
JADES-GS-53.13569-27.83884, and GO 10149 (PIs Looser & D'Eugenio, Oct 2026).

## 13. SESSION 9 — spectroscopy and radial audit of z0194

**The two-spectrum comparison cannot be made.**  PID 1286 (PRISM 8.5 ks + G395M,
2023-12-11) contains the source in 9 of 19 `_x1d` products (`srcid 20190104`);
**PID 6541 (PRISM 24.9 ks, 2024-01-01) contains it in none** — its nearest MSA
source is 7.62″ away.  The only spectrum predates the F356W peak by 22 days.

From that spectrum: [O III] 5007 = (6.80 ± 0.44)e-9 (15.5σ), 4959 = (2.32 ±
0.42)e-9 (5.6σ), ratio **2.93** (theory 2.98) → z = 8.221 confirmed; Hγ 5.1σ,
Hδ 2.9σ; **[Ne V] and He II 4687 undetected**; synthetic F356W = 23.0 ± 1.1 nJy,
i.e. 0.5–0.6× the imaging flux, consistent with slit loss.

**The radial audit invalidates the earlier 2022 reference.**  In dither 0 of
2022-10-09, 72 % of the r = 3 px aperture is DQ-flagged → 6.3 ± 1.4 nJy; the
clean dither gives **30.0 ± 2.7 nJy** (r = 3 px) and 57.8 ± 5.1 nJy (r = 6 px).
The corrected amplitude of the event is therefore **+15 % (r = 3 px), +40 %
(r = 6 px), +58 % (core ring)** — not +108 %.

Ring surface brightness (nJy/px): core 0–3 px 1.04 → 1.64 → 1.17 (2022 → 2024 →
2025), with the change concentrated in the core; the 2025 profile is within 13 %
of 2022 at every radius, i.e. the source returned to near baseline.

**All dates corrected** via `astropy.time.Time`: 59861 = 2022-10-09, 60263 =
2023-11-15, 60289.86 = 2023-12-11, 60310.45 = 2024-01-01, 60311 = 2024-01-02,
60949 = 2025-10-01, 61285.89 = 2026-09-02.

**Final verdict `WEAKENED_BY_F090W_OR_APERTURE_NOISE`**: the flux change is real
and the fade by 2025-10 is now confirmed in the ring profile, but the amplitude is
40 % rather than 108 %, no spectrum exists during the bright state, and neither a
supernova nor an AGN can be demonstrated with the data in hand.
`candidates/z0194_z8.22_transient/PAPER.md` §SESSION 9 carries the full synthesis.

## 14. SESSION 10 — z0194 KILLED: the excess is the bright star's wing

Every public dither of F277W/F356W/F444W in the four epochs was measured with
strictly DQ-free pixels (49 dithers, `logs/z0194_dither_forensics.csv`).

* F356W 3–6 px ring: 24.9 ± 3.6 (2022-10-09) → 44.0 ± 3.1 nJy (2024-01-02),
  **+19.2 ± 1.9 nJy = 9.9σ** (16.1σ in the subset with DQ(0–6 px) < 0.15).  The
  ring excess is *real in the difference image*.
* **But it is entirely in the SOUTH quadrant** — the direction of the bright star
  2.75″ away (PA 183.8°): F356W N −4.4, E −3.2, **S +18.9**, W +4.9 nJy; the same
  pattern in F277W (−6.3, −7.7, **+21.7**, +2.9) and F444W (−7.2, −2.5, **+16.9**,
  −1.8).  Flux moved from N/E/W into S: the signature of a PSF/wing change, not a
  new source.
* The telescope roll changed by 104° between the two epochs (PA_V3 308.06° →
  52.03°), which re-samples the star's wing pattern.
* The masked zoom difference image (`z0194_clean_zoom_diff.png`, DQ-free stacks,
  ±0.05 MJy/sr) shows the southern excess contiguous with the star's subtraction
  dipole; no compact source exists anywhere in the ring in any band.
* A 2° azimuthal profile over 3–12 px shows no slice with |Δ| > 2 nJy → not a
  narrow diffraction spike either.
* The nucleus changed by only +5.7 ± 1.4 nJy (4.1σ) in the clean subset, inside
  the same halo gradient and with the same sign — not independent evidence.

**Final verdict: `KILLED_DQ_AND_OR_RING_ARTIFACT`.**  z0194
(JADES-GS-53.13569-27.83884) is a genuine z_spec = 8.221 [O III] emitter
([O III] 5007/4959 = 2.93) and **not a transient**.  This supersedes
`REAL_Z8.22_TRANSIENT_CONFIRMED` (Sessions 6–7) and
`WEAKENED_BY_F090W_OR_APERTURE_NOISE` (Session 8).  The rest of the survey is
unaffected: the three published SNe recovered blind and the null results on
158 z ≥ 8 hosts and ~119 arcmin² of tiled searching stand.

## 5. What this does and does not prove

* **Does**: the public archive is deep enough — a standard-candle SN Ia at z = 10
  would be a 10σ single-epoch detection in JADES-deep F444W. The limiting factor
  for finding one is *cadence × solid angle*, not depth.
* **Does not**: rule out SNe Ia at z ≈ 10 in the universe; it rules out (at 5σ)
  any such event at the 38 specific z ≥ 8 hosts observed in GOODS-S during the
  covered windows, and finds none in the small blind-search areas probed here.
* **No cosmological prior was used at any stage.** Candidates were never
  down-weighted for being at z ≈ 10; the null result is purely photometric.

## 11. SESSION 11 (ROUND 2) — grism-program epochs unlocked, mandatory anti-artifact battery, six new fields

### 11.1 The epoch-unlocking fix (`z0194` lesson 1)

`dja.get_epochs` used to drop every association whose *name* contained "grism".
That silently deleted the **direct imaging frames taken inside grism programs**,
which are ordinary imaging epochs drizzled with a normal filter (`F444W-CLEAR`).
`dja.annotate_mode` now classifies each product by its **filter/mode** — only a
product whose filter carries a dispersive token (`GRISM`, `GR150`, `G102`,
`G141`, `PRISM`, `MRS`) is rejected — and flags the short grism-program direct
frames as `shallow_grism_ref` so they can be weighted or vetoed explicitly.

Effect on the epoch inventories (`min_exptime = 800 s`, box 1′):

| field | F444W epochs before | after | grism-program direct frames |
|---|---|---|---|
| CEERS | 3 | **14** | 4 |
| PRIMER-UDS | 11 | **35** | 12 |
| COSMOS-Web | 14 | **41** | 8 |
| GOODS-S | 42 (name-filtered) | **39 usable / 4 grism-program** | 4, incl. 2026-09 |
| GOODS-N | 20 | **35** | 24 (mostly 2025) |

### 11.2 The mandatory anti-artifact battery (`src/qa.py`, `scripts/88_antiart_vet.py`)

Every candidate at ≥4.5σ now has to pass, in order:

1. **Per-dither DQ audit** of the raw level-2 `_cal.fits` (streamed from MAST,
   one at a time, deleted after the cutout).  A dither with `DQ_frac > 0.05` in
   the r = 3 px aperture is *reported and never averaged*; the epoch mean is an
   inverse-variance weighted mean of the clean dithers only.  Dithers are
   selected by **visit id** (the DJA association prefix `jw01837008001`), not by
   a ±6 d window, because neighbouring visits of the same field otherwise leak
   into the epoch.
2. **`PA_V3` from the raw header** of every dither (never from a north-up mosaic).
3. **Season-split raw-photometry excess recomputed from the DQ-clean dither
   means**, so a DQ-corrupted epoch can no longer manufacture a detection.
4. **N/E/S/W quadrant split** of the season-split difference image with the
   direction of the nearest bright star.  Quadrants are *disjoint* 45° wedges, so
   a compact source lights exactly one wedge while a PSF/wing change lights the
   wedge facing the star.  `REDISTRIBUTION_TOWARD_STAR` is a kill.
5. **Lyman-break dropout**: F090W/F115W must be flat; a detected blue continuum
   means the object is low redshift.
6. Star-masked ±1.5″ zoom difference PNG, inspected visually.

`tests/test_pipeline.py` now also covers the mode annotation, the wedge
isolation, the redistribution verdict (both star directions), the flat-field
null, the position-angle mapping and the DQ veto.

### 11.3 Six new blind fields, all peaks raw-tested

`blind.tiled_blind` + `scripts/53_bulk_survivor_rawtest.py` (season-split raw
excess on **every** filtered peak, not just the top ranks) plus the new
`scripts/55_field_coverage.py` (honest area from the weight maps):

| field | filter | epochs | usable tiles | searched area | coverage ≥2 ep & ≥2 seasons | merged candidates | ≥4.5σ |
|---|---|---|---|---|---|---|---|
| CEERS | F444W | 14 | 89 | 15.5′² | 27.4′² | 8 360 | 2 |
| PRIMER-UDS | F444W | 35 | 166 | 28.8′² | 28.0′² | 31 765 | 9 |
| COSMOS-Web | F444W | 41 | 269 | 46.7′² | 43.2′² | 60 672 | 13 |
| MACS J0417 | F444W | 5 | 57 | 9.9′² | 11.5′² | 21 134 | 10 |
| SMACS J0723 | F444W | 8 | 70 | 12.2′² | 45.4′² | 43 681 | 23 |
| Abell 370 | F356W | 14 | 87 | 15.1′² | 15.4′² | 85 099 | 39 |
| **new total** | | | **738** | **128.2′²** | | **250 711** | **96** |

Together with the Session-3 fields (GOODS-S 45.5, A2744 27.4, GOODS-N 26.6,
A S1063 9.4, MACS J0416 10.4 = 119.3′²) the survey has now differenced
**247.5 arcmin² = 2.1 × 10⁻⁵ sr** of public JWST imaging.

### 11.4 Every ≥4.5σ survivor, and what killed it

`validation/round2_candidates.csv` (registry) and
`validation/round2_triage_quad.csv` (batch quadrant triage) hold every
≥4.5σ survivor (96 from the six new fields, 82 rows in the registry file plus
the older-field entries).  The five that were put through the *full* battery all died:

| candidate | field | raw excess | DQ-clean excess | quadrant pattern | verdict |
|---|---|---|---|---|---|
| PRIMER-UDS-c1 (34.326104 −5.138766) | PRIMER-UDS | 6.5σ (8 → 127 nJy) | **0.84σ** | all four wedges positive | `KILLED_NO_DQ_CLEAN_EXCESS` — the 2022 epoch has 24 % of the aperture DQ-flagged and the 2025 epoch 48 %; the F090W flux (25.1 AB, S/N 69) shows a **blue continuum**: a low-z galaxy, not a z ≈ 10 source |
| COSMOS-Web-c1 (150.063810 2.268798) | COSMOS-Web | 10.9σ | **0.20σ** | +6.9/+3.3/+2.0/−4.1 nJy | `KILLED_NO_DQ_CLEAN_EXCESS` |
| COSMOS-Web-c2 (150.091566 2.179543) | COSMOS-Web | 9.5σ | **0.52σ** | −26.3/−13.8/+0.3/+6.2 nJy | `KILLED_NO_DQ_CLEAN_EXCESS` (one dither 72 % flagged) |
| SMACS0723-c1 (110.762495 −73.479553) | SMACS J0723 | 35.4σ (0.9 → 606 nJy) | undefined | all four wedges **negative** | `KILLED_NO_DQ_CLEAN_EXCESS` — the 2024 epoch (PID 12774, 816 s) has 0/4 clean dithers, and the 2022 epoch has 100 % of the aperture flagged |
| SMACS0723-c2 (110.797171 −73.452259) | SMACS J0723 | 7.1σ | **0.37σ** | N −4.6 E +5.8 S +7.5 W −3.5 nJy, star at PA 113° | `KILLED_NO_DQ_CLEAN_EXCESS` |

**This is the single most important result of the round:** the four largest
"detections" (10–35σ by the raw-photometry statistic) are produced by epochs
whose aperture is 20–100 % DQ-flagged.  Exactly the `z0194` failure mode, now
caught automatically before any candidate reaches the arena.

The remaining survivors are all on bright reference sources
(`ref_peak_snr` 400–13 000, i.e. subtraction residuals at foreground stars and
galaxies, quiet fluxes of 0.5–23 μJy) or fail the quadrant test; the batch
triage table records each one.

### 11.5 MIRI F560W / F770W

* `miri.query_epochs` accepted only a MAST *target name*, so every field query
  silently returned nothing ("UDS-1-2", "NEXUS-Center" are not target names).
  It now queries by **sky position** and prefers the combined level-3 mosaic
  (memmap cutouts, 1.7 GB mosaics allowed).
* **NEXUS-Center F770W** (2 epochs, 24.6 ks @ 60849 and 45.4 ks @ 61077,
  Δt = 228 d): 5σ point-source limit **28.3 / 28.5 AB**, monopole S/N 1.08 and
  −0.84 → **no transient**.
* **UDS-1 / UDS-2 F770W** (SMILES, PID 1837, 43–54 ks): the combined mosaics are
  the only products that reach the search position (per-exposure `_i2d` frames
  are 29.5 MB cutouts that mostly miss it), and only **one visit per position**
  covers the pointing centre, so no multi-epoch difference is possible there.
  This is a genuine archive limitation, not a pipeline bug.
* **A2744 F560W/F770W** (41/38 epochs, 430–510 s) and **CEERS/COSMOS-Web F770W**
  exist but each position is covered by a single pointing of the mapping
  programs; they are not multi-epoch at fixed sky positions.

### 11.6 z ≥ 10 host re-scan with the unlocked epochs

`scripts/04_host_scan_all.py --zmin 10` re-runs Track 1 on the 29 grade ≥ 2
z ≥ 10 hosts in the committed catalogue with the newly unlocked epochs
(`logs/hostscan_z10_r2*.csv`).  No host shows a ≥5σ raw excess.  Two field-table
bugs were fixed on the way: "NGDEEP" was pointing at the Abell 2744 parallel
(3.55, −30.40) instead of the HUDF (53.16, −27.78), and `build_host_catalog` now
falls back to the committed catalogue when the 133 MB DJA NIRSpec dump is not
reachable.

### 11.7 Volumetric limit after the round

247.5 arcmin² = 2.10 × 10⁻⁵ sr searched, 8 < z < 12 shell V = 7.8 × 10⁻⁴ Gpc³,
rest-frame 30 d visibility, T_eff = 5–12 yr per tile, zero surviving events:

> **R(8 < z < 12) < 3.4 × 10² Gpc⁻³ yr⁻¹ (95 %, 3 events)**

still ~6 orders of magnitude above the plausible SN Ia rate at z ≈ 10: the
survey's value remains per-object and methodological, not cosmological.
