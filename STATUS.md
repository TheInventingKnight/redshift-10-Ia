# STATUS

_Living status log. Newest entries first._

## 2026-12-31 — Session 11 (Round 2: epochs unlocked, anti-artifact battery, six new fields)

### Done
- **Grism-program direct imaging unlocked.** `dja.annotate_mode` classifies DJA
  products by *filter/mode* instead of by association name.  Epoch counts jump:
  CEERS F444W 3 → **14**, PRIMER-UDS 11 → **35**, COSMOS-Web 14 → **41**,
  GOODS-N 20 → **35** (24 grism-program direct frames, mostly 2025), GOODS-S
  39 usable incl. a **2026-09** epoch.
- **`src/qa.py` — the mandatory battery.** Per-dither DQ audit from raw
  `_cal.fits` (visit-id selection, `DQ_frac < 0.05`, no averaging of flagged
  dithers), `PA_V3` from the raw header, season-split raw excess recomputed from
  clean dithers only, disjoint N/E/S/W wedge split with the bright-star
  direction, and a star-masked ±1.5″ zoom PNG.
- **Six new blind fields fully differenced and every peak raw-tested**
  (250 711 merged candidates, 96 at ≥4.5σ):
  CEERS 15.5′², PRIMER-UDS 28.8′², COSMOS-Web 46.7′², MACS J0417 9.9′²,
  SMACS J0723 12.2′², Abell 370 (F356W) 15.1′² = **128.2 arcmin² new**,
  247.5 arcmin² total.
- **All five fully vetted survivors are dead**, and the killers are the
  DQ-corrupted epochs: PRIMER-UDS-c1 (6.5σ → 0.84σ DQ-clean, plus a blue
  F090W continuum = low-z galaxy), COSMOS-Web-c1 (10.9 → 0.20σ),
  COSMOS-Web-c2 (9.5 → 0.52σ), SMACS0723-c1 (35.4σ → no clean epoch at all;
  all four difference wedges negative), SMACS0723-c2 (7.1 → 0.37σ).
- **MIRI fixed and extended**: `query_epochs` now queries by sky position
  (a target-name query silently returned nothing), combined 1.7 GB mosaics are
  allowed and cut with memmap.  NEXUS-Center F770W (2 epochs, 24.6 + 45.4 ks):
  5σ = 28.3/28.5 AB, monopole S/N 1.08/−0.84 → no transient.  UDS-1/UDS-2
  F770W have only one visit covering the pointing centre → not differentiable.
- **z ≥ 10 host re-scan** with the unlocked epochs: 29 hosts, no ≥5σ raw excess.
- Fixed two field-table bugs (NGDEEP pointed at the A2744 parallel; the host
  catalogue now falls back to the committed CSV when the DJA dump is missing).
- Tests: 22 pass (6 new: mode annotation, wedge isolation, redistribution both
  star directions, flat-field null, PA mapping, DQ veto).

### Open
- GOODS-S / GOODS-N were **not** re-differenced with their newly unlocked
  epochs in this round (only the z ≥ 10 host scan used them); the 2025–2026
  baselines there are the obvious next target.
- Abell 370 F356W produced 39 ≥4.5σ survivors, all on the bright cluster arcs;
  none has had the full dither audit yet.
- `El Gordo`, `MACS J0647`, `MACS J0308`, `PLCK G165` are still absent from DJA
  and would need raw MAST/s3 mosaicking.










## 2026-12-30 — Session 10 (z0194 KILLED)

- **All 49 dithers** of F277W/F356W/F444W in the four epochs measured with
  strictly DQ-free pixels (`logs/z0194_dither_forensics.csv`).
- The F356W 3–6 px ring excess is real in the difference image (+19.2 ± 1.9 nJy,
  9.9σ; 16.1σ clean) — **but it is entirely in the SOUTH quadrant**, the
  direction of the bright star: F356W N −4.4, E −3.2, **S +18.9**, W +4.9; the
  same in F277W and F444W.  Flux moved from N/E/W into S → a PSF/wing change.
- The roll changed 104° between the epochs (PA_V3 308.06° → 52.03°), re-sampling
  the star's wing pattern; the masked zoom difference image shows the southern
  excess contiguous with the star's subtraction dipole.
- No narrow spike (2° azimuthal profile: no slice with |Δ| > 2 nJy), no compact
  source in any band, and the nuclear change is only +5.7 ± 1.4 nJy (4.1σ) inside
  the same halo gradient.
- **Verdict `KILLED_DQ_AND_OR_RING_ARTIFACT`**: z0194 is a genuine z = 8.221
  [O III] emitter, not a transient.  Supersedes Sessions 6–8.


## 2026-12-30 — Session 9 (spectroscopy + radial audit; dates and amplitude corrected)

- **PID 6541 did not observe z0194**: 0 of 19 PRISM `_x1d` files contain an MSA
  source within 1.5″ (nearest 7.62″).  The only spectrum is PID 1286 (2023-12-11,
  9 exposures): [O III] 5007/4959 = **2.93** (theory 2.98) → z = 8.221 secure;
  [Ne V] and He II 4687 undetected; synthetic continuum 0.5–0.6× the imaging
  flux (slit loss).
- **DQ audit fixes the 2022 reference**: dither 0 of 2022-10-09 has 72 % of the
  r = 3 px aperture DQ-flagged → 6.3 nJy (invalid); the clean dither gives
  **30.0 ± 2.7 nJy**.  Corrected amplitude: **+15 % (r=3), +40 % (r=6), +58 %
  (core ring)** — not +108 %.
- **Ring profile**: core 1.04 → 1.64 → 1.17 nJy/px (2022 → 2024 → 2025); the
  2025 profile is within 13 % of 2022 → the source returned to near baseline.
- **All dates corrected** with astropy (2022-10-09, 2023-11-15, 2023-12-11,
  2024-01-01, 2024-01-02, 2025-10-01, 2026-09-02).
- **Verdict `WEAKENED_BY_F090W_OR_APERTURE_NOISE`** (final): real flux change,
  fade confirmed, but the amplitude is 40 % not 108 % and no spectrum exists
  during the bright state.


## 2026-12-30 — Session 8 (nJy audit of the z0194 paper)

- **Unified nJy photometry** with per-frame `PIXAR_SR` (SW x22.92, LW x93.01; the
  pixel areas differ by 4.06x) for F090W/F115W/F150W/F200W/F277W/F356W/F444W
  across 2022-10, 2023-10, 2023-11 and 2025-10 (`validation/z0194_njy_audit_table.csv`).
- **F090W audit clean**: −0.75 ± 5.31 → +7.49 ± 4.86 nJy (**1.2σ**) with the empty
  sky moving +3.7 nJy the same way; the earlier "+2.95σ" was single-dither.
- **Aperture growth curve (decisive)**: Δflux rises from +13.1 nJy at r = 3 px to
  +45.6 nJy at r = 8 px with Δ/host ≈ 0.7–0.8 — the *whole* compact source
  brightened, not a point source on top of a galaxy.  The 2025 state is
  intermediate at every radius.
- **Verdict downgraded to `WEAKENED_BY_F090W_OR_APERTURE_NOISE`** (by the growth
  curve): the flux change is real and not an interloper/spike, but a variable
  nucleus (AGN / little red dot) now fits better than a supernova.
- `PAPER.md` rewritten with the unified nJy table, NIRSpec dates, Hainline et al.
  (2024, ApJ 964, 71) for JADES-GS-53.13569-27.83884, and GO 10149
  (PIs Looser & D'Eugenio, Oct 2026).

## 2026-12-30 — Session 7 (referee tests: the star wing is excluded)

### Done
- **Azimuthal star-wing test** (24 azimuths at r = 2.75″ from the 11.35 MJy/sr
  star, 3 epochs): halo median −0.04 / −0.02 / −0.03 versus target 0.50 / 0.82 /
  0.71 → **no wing, ghost or stray-light feature**.  PA_V3 rotates
  308° → 52° → 300° between epochs, so a roll-locked artifact is excluded.
- **Lyman-break dropout**: F090W undetected in both epochs (−0.51 ± 0.23,
  +0.43 ± 0.22); the rise continues redward of the break (F150W, F200W, F277W,
  F356W, F444W) → no foreground interloper.
- **Calibration**: PIXAR_SR/PHOTMJSR identical, no bad/saturated pixels in the
  aperture.
- **New caveat**: the 2025-10 F356W frame (934 s, NRCBLONG — a different
  detector) gives 0.32 at r = 3 px but 0.71 at r = 6 px, so the **late-time
  behaviour is aperture-dependent and the Session-6 "fade" is not confirmed**.
- **Verdict: `REAL_Z8.22_TRANSIENT_CONFIRMED`** (star wing, interloper and
  calibration explanations all rejected); subtype undetermined; draft paper
  `candidates/z0194_z8.22_transient/PAPER.md`.

### Open
- The 2026-10 program 10149 (45 ks F356W / 41 ks F444W / 45 ks F277W) is the
  dataset that will settle the late light curve.

## 2026-12-30 — Session 6 (z0194 CONFIRMED; the earlier red flags resolved)

### Done
- **F277W discrepancy resolved**: it was the (8,14) px background annulus sitting
  inside the 2.75″ star's halo.  With a fixed 16–26 px annulus all three bands
  rise: F277W +45 %, F356W +40 %, F444W +18 % (bluest strongest).
- **True roll angles** (raw `_cal.fits` headers, not the north-up DJA mosaics):
  PA_V3 = 308.06° (2022-10) → 52.03° (2023-11) → 300.06° (2025-10).  The roll
  changes by 104° while the flux rises and falls — the spike hypothesis is dead.
  **The Session-5 "frozen roll" claim was an artifact of the DJA mosaic
  orientation and is corrected.**
- **MAST late-epoch check**: public F356W images at 2025-10-24 (program 4549,
  missed by DJA because of my own `exclude_grism` filter) give 0.324 ± 0.040
  MJy/sr = **back to the 2022 baseline (0.306 ± 0.020)**.  The event faded.
  Program 10149 (2026-10, 45 ks) is still EXCLUSIVE_ACCESS.
- **Verdict: `REAL_Z8.22_TRANSIENT_CONFIRMED`**, subtype **not SN Ia**: the
  rest-frame UV excess (F277W 28.25 AB) is brighter than rest-frame B
  (F444W 29.42 AB), and the arena prefers a z = 5 SN Ia template over z = 8.22.
  Consistent with a hot CCSN/SLSN or a nuclear TDE.

### Open
- Program 10149 (2026-10-26/28, F356W 45 ks, F444W 41 ks, F277W 45 ks) becomes
  public next cycle — the definitive late light curve.
- NIRSpec/PRISM during a future bright phase would separate SN from TDE.

## 2026-12-30 — Session 5 (diffraction-spike make-or-break test)

### Done
- **Roll angle is frozen**: detector PA = 270.0° in all nine epochs
  (F277W/F356W/F444W, 2022-10 → 2023-11), so the spike pattern is identical in
  every epoch — yet the flux changes by 40–56 %.  The spike hypothesis is dead.
- z0194 lies **26.2° off the nearest hexagonal spike direction**; the excess is
  **39°** from the star vector.
- **Shape**: robust 5-px moments give FWHM 223 × 189 mas, ellipticity 0.15,
  **0.99 × the host FWHM**, centroid **48 mas** from the nucleus → compact and
  nuclear, not a ridge/halo.  (A 25-px-box 2D fit gives a spurious 24.8 px FWHM
  because it swallows the star's halo gradient.)
- **Full 2022–2026 curve**: monotonic rise, bluest band strongest
  (F277W +56 %, F356W +44 %, F444W +7 %); stable across six dithers → not a
  Solar System object.
- **Verdict: `REAL_EXCESS_SINGLE_EPOCH_NEEDS_DATA`** — clean against spikes and
  controls, but the decline (post-2023 data) has never been observed.

### Open
- No JWST coverage of 53.135694 −27.838839 after 2023-11 → the single highest-value
  follow-up is any 2024–2026 F356W/F444W epoch (or a NIRSpec PRISM spectrum).

## 2026-12-30 — Session 4 (hostile audit of z0194)

### Done
- **Same-detector control test** (NRCALONG, identical apertures/annuli/epochs):
  constant field sources are stable to 1–3 %; z0194 rose **35–86 %**
  (z = 4.8–50 depending on aperture; 7.7σ per-dither at 6 px unmasked).
- **Background/halo test**: the sky pedestal differs uniformly by −0.0061 MJy/sr
  at all radii (5–60 px) and is subtracted; the host ratio is
  background-independent (1.507 / 1.501 / 1.491 for three annuli).
- **DQ/calibration/chip-position**: `PIXAR_SR`/`PHOTMJSR` identical; DQ masking
  changes the ratio only 1.58→1.35; the target moves 450 px on the detector but
  the controls move too and stay constant.
- **Imaging**: quiet/bright/difference PNGs for F277W/F356W/F444W; excess centroid
  39 mas (F444W) from the nucleus.
- **NIRSpec**: z = 8.221 (grade 3) from the [O III] doublet; **no [O V]/[Ne V]/He II
  AGN lines**, no broad components → no spectroscopic AGN evidence.
- **Verdict: `REAL_Z8.2_TRANSIENT_CANDIDATE`** (SN ~1.54 mag below peak, or a
  nuclear flare; spectroscopy during a bright phase would settle it).
- **z = 3–8 5.6σ hit** (`z0502`): single-epoch 30 % jump with 2× dither scatter and
  one dither 60 % high → not confirmed; `z0666` is a subtraction residual.

### Open
- z0194 has no 2024–2026 coverage at its position, so the event duration is
  bracketed only by 2022-10 → 2023-11.
- SIMBAD/NED/SkyBoT are unreachable from the sandbox (403), so the literature
  exclusion rests on the JADES transient catalogue and the AGN-line test.

## 2026-12-30 — Session 3 (all blind peaks tested, raw-dither forensics)

### Done
- **All 5,588 filtered blind peaks raw-tested** (GOODS-S 2 776, A2744 2 812,
  GOODS-N 4 340 — 9,928 peaks in total): 24 peaks at ≥4.5σ, all audited.
- **Raw `_cal.fits` dither audits**: GOODS-S 6.6σ flash present in 1 of 6
  dithers (CR); 12.8σ "rise" is a blend/astrometry shuffle (2× per-dither
  scatter); GOODS-N 95.5σ peak absent from all 4 dithers (mosaic artifact).
- **z0194 promoted to `HIGHZ_TRANSIENT_CANDIDATE`**: 5.0σ real brightening in
  all six raw dithers (0.418 ± 0.051 vs 0.306 ± 0.020 MJy/sr), confined to
  rest-frame B/V, P(8 ≤ z ≤ 12) = 0.988.
- **GOODS-N tiled blind search**: 153 tiles = 26.6 arcmin², 40 566 peaks.
- **z = 3–8 host scan**: 223 light curves / 143 hosts, 0 detections.
- **MIRI**: product-selection bug fixed; deep F770W fields inventoried; UDS-2
  only one epoch assemblable (documented).
- **Volumetric limit**: R(8 < z < 12) < 8.5e2 Gpc⁻³ yr⁻¹ (95%) — honest statement
  that the survey cannot constrain the rate (≈6 orders above plausible values).
- **Arithmetic correction**: the tiled blind area is 45.5 arcmin² (GOODS-S),
  not 164 arcmin² as stated in Session 2; total 99.5 arcmin².

### Open
- GOODS-N raw-tested survivors all trace to the shallow TWINKLE mosaics; a
  per-dither veto inside the tiled search would remove them automatically.
- MIRI UDS-1/UDS-2 and NEXUS-Center need the 0.7–1.5 GB combined mosaics.
- Lensed-cluster tiled searches for A S1063 / MACS0416 / MACS0417 not yet run.

## 2026-12-30 — Session 2 (scale-up: full mosaics, all hosts, MIRI)

### Done
- **Wide-baseline differencing** (`loo_mode="season"`): references built only from
  *other seasons*, so a ~7–24 month observed z ≈ 10 transient is not subtracted
  against itself.
- **Monopole/dipole decomposition** (`img.monopole_dipole_fit`) — and the key
  finding that a hard dipole veto rejects real SNe (AT2023adsv, dipole 5.2), so
  the **raw-photometry excess** is the primary discriminator.
- **Three published JWST SNe recovered blind** (`validation/positive_controls_summary.csv`):
  AT2023adsy (z=2.903, mono 10.8, raw 12.5σ), AT2023adsv (z=3.610, raw 14.1σ),
  AT2023adya (z=5.274, mono 12.7; reproduced published 26.05→26.24 mag as
  26.06→26.29 mag).
- **JADES known-transient catalogue** built from arXiv:2406.05060: 75 transients
  with coordinates (`logs/known_transients_jades.csv`).
- **Tiled full-mosaic blind search** implemented and run on GOODS-S F444W:
  262 tiles = **164 arcmin²** (≈160× Session 1), 56 epochs, season-split.
  30 983 raw peaks → 2 776 after filters → **0 survive the raw-photometry test**.
- **Host scan**: all 32 z ≥ 10 hosts × 3 filters (56 light curves, 0 detections);
  z ≥ 8 scan over 208 hosts / 17 fields running (225 light curves so far, 0 detections).
- **MIRI**: first MIRI epochs in this project — `src/miri.py` pulls level-3
  `_i2d` from MAST; MIRI-XDF F1000W reaches **30.7 AB** 5σ with 110 epoch
  detections and **0 monopoles**.

### Open
- NEXUS-Center / UDS-1 / UDS-2 MIRI: level-3 products do not cover the target
  coordinates at ≥50% (need per-exposure cutouts with a different product search).
- F560W multi-epoch public coverage is thin (only transient-targeted programs).
- z ≥ 8 host scan still running (122/208 hosts done).
- Lensed-cluster tiled blind searches not yet run (A2744/S1063/MACS0416 epochs
  cached and ready).

## 2026-12-30 — Session 1 (search executed end-to-end on real public data)

### Done
- **Environment**: 4 CPU, 15 GB RAM, 56 GB scratch, no GPU; astropy 8.0.3,
  astroquery 0.4.12, sncosmo 2.13.4, photutils 3.2.0, reproject 0.21.0.
- **Phase 1 probes** (all live): MAST JWST (4 909 public F444W imaging rows),
  `s3://stpubdata/jwst/public/`, DJA mosaic index (7 077 products), DJA
  per-epoch mosaic API, DJA NIRSpec merged catalogue v4.4 (80 367 spectra).
  TNS 403 (no key); Vizier JADES/PEARLS transient tables not retrievable;
  **MIRI is not processed by DJA** (must go to MAST directly).
- **Field inventory**: 23 fields × 8 NIRCam filters → `logs/fields_epochs.csv`,
  `logs/field_ranking.csv`. GOODS-S is the deepest (42 F444W epochs, 1 517 d).
- **Host catalogue**: 8 980 unique NIRSpec z_spec ≥ 3 hosts, 235 at z ≥ 8,
  32 at z ≥ 10, 7 at z ≥ 12 (`logs/hosts_zspec.csv`).
- **Difference-imaging engine** (`src/img.py`): registration on the DJA common
  grid, Alard–Lupton-style Gaussian-basis kernel solve, FFT convolution,
  analytic variance propagation, empirical variance rescaling, matched-filter
  detection, aperture cross-checks.
- **Track 1 executed** (GOODS-S, F444W, z_spec ≥ 8): 38 hosts, 283 host–epoch
  measurements, 3–14 epochs/host, up to 1 471 d baseline, leave-one-out
  references, raw-photometry control → **no real variability** (max raw
  χ²_red = 2.97). See `RESULTS.md` §3.
- **Validation**: injection–recovery of redshifted SALT3 SNe Ia in real frames
  (z = 5/10/12, 56 injections per magnitude), analytic limit maps, standard-
  candle reach, photometric control vs the DJA catalogue (−0.05 mag median).
- **Blind searches** (2 runs, 10-epoch and multi-year 4-epoch): all ≥5σ peaks
  are subtraction residuals at bright sources; no off-source transient.
- **Subtype gauntlet + reports** for 4 candidates in `candidates/` (all
  `ARTIFACT` by the data-driven rules; arena + P(z) + leaderboards included).
- **Track 1 extension** (GOODS-S, F356W, 5 ≤ z < 9): 116 hosts, 916 host–epoch
  measurements, 102 epochs → 5 hosts with raw χ²_red > 5, all traced to
  single-epoch systematics (grism-reference direct images, now excluded).
- **Lensed cluster** (Abell 2744, F444W): 18 z ≥ 8 hosts, 3–4 epochs each;
  max difference S/N 3.4, no variability.
- **Phase 4 vetting tools** (`src/vet.py`, `scripts/31_vet_position.py`):
  multi-band SED, redshift-aware Lyman-break test, flat-prior photo-z with dust,
  archival exposure history. Validated on JADES-GS-z14-0 (z = 14.08) and the
  z = 8.22 host z0194 — both reproduce the expected break pattern and photo-z.
- **Tests**: `pytest tests -q` — 12 passing (IGM dropout at z = 10, kernel
  recovery, 5σ injection recovery, multiband Ia-vs-CCSN arena separation,
  single-band degeneracy honesty, AB calibration round-trip).

### Not done / open
- **MIRI F560W/F770W/F1000W multi-epoch differencing** — DJA has no MIRI;
  requires MAST `_i2d.fits` downloads (planned, see `HANDOFF.md`).
- **Lensed clusters**: inventory done (A2744 18 F444W epochs, S1063 17,
  A370 6, MACS0416 9) but the full cluster differencing run was not executed.
- **Wide blind search**: limited to 20″–60″ regions because DJA association
  mosaics have different tangent points; needs full-tile processing.
- **Spectroscopy of candidates**: none needed (no candidate survived).
- **TNS/SkyBoT cross-match**: blocked (TNS 403 without key).
