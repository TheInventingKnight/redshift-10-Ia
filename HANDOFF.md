# HANDOFF — how to continue this search

## Reproduce the session
```bash
python3 -m pip install -r requirements.txt
python3 scripts/00_env_audit.py                 # hardware/env
python3 scripts/02_field_inventory.py           # Phase 1: epoch inventory (API only, ~10 min)
python3 scripts/03_host_lc.py --field GOODS-S --ra 53.12 --dec -27.80 \
        --filter F444W --zmin 8 --radius 12 --max-epochs 0     # Track 1 (~20 min)
python3 scripts/10_validation_injection.py      # Phase 3 injection-recovery
python3 scripts/20_blind_search.py --name GOODS-S-deep-multiyear-f444w \
        --ra 53.1664 --dec -27.8216 --filter F444W --roi 20 --box-arcmin 0.3
python3 scripts/30_candidate_report.py --host z0194_53.1357-27.8388
python3 -m pytest tests -q
```

## Highest-value next steps (in order)

1. **MIRI epochs from MAST.** DJA does not reduce MIRI. For each field use
   `astroquery.mast.Observations.query_criteria(obs_collection='JWST',
   instrument_name='MIRI/IMAGE', filters=['F560W','F770W'], dataRights='PUBLIC')`
   then download the per-visit `_i2d.fits` products, align to the NIRCam grid
   with `reproject`, and run `src.img.subtract` unchanged. F560W/F770W are the
   *only* bands that probe rest-frame V/R at z ≈ 10 where the SN Ia NIR bump
   lives.
2. **Full-tile blind differencing.** The current blind search is limited to the
   region common to all epochs. Process the whole 4 800² association mosaic
   instead (≈ 93 MB per epoch in float32; 4–10 epochs fit in RAM), tiling the
   FFT convolution. This removes the footprint restriction entirely.
3. **Lensed clusters.** Run `scripts/03_host_lc.py` with `--field AbellS1063
   --ra 342.1833 --dec -44.5307 --radius 2` and `Abell2744`, then for any
   survivor compute μ from a public lens model and test for counter-images.
4. **Cross-program pairs.** `scripts/02_field_inventory.py` already shows the
   epoch table mixes programs (JADES 1180, 12577, 8060, 6541, 1180-medium,
   grism programs). Restrict `round_epoch` to ~400 d to force epoch pairs that
   span different programs, then re-run the blind search.
5. **Known-transient vetting.** Obtain a TNS API key (or use the public TNS
   bulk CSVs) to add an automated known-object veto in
   `scripts/30_candidate_report.py`; also add SkyBoT
   (`https://ssp.imcce.fr/webservices/skybot/api/conesearch.php`) for asteroids.

## Gotchas discovered
- `assoc_mosaic` returns associations whose *footprints* intersect the query box,
  not ones that cover the centre. Always re-query per host with a ≤ 6″ box, and
  check the cutout core coverage before trusting an epoch.
- Different associations are drizzled to different tangent points/tiles; always
  go through WCS (`Cutout2D`) rather than assuming pixel alignment.
- Mosaic pixel units are 10 nJy (`BUNIT = 10.0*nanoJansky`); AB zeropoint
  `3631 Jy = 3.631e12 nJy`.
- sncosmo `Model._flux` returns a tuple when a propagation effect is attached —
  this pipeline therefore applies IGM/dust explicitly in
  `src.models.band_flux_njy` (also avoids out-of-range bandpass exceptions and
  gives honest zero flux blueward of the Lyman break).
- sncosmo model fluxes are "at 10 pc": add the distance modulus before quoting
  apparent magnitudes (`src.inject.salt3_peak_flux_njy`).

## Session 2 additions

### What now exists
* `hosts.host_lightcurve(..., loo_mode="season", bin_days=365)` — wide-baseline
  references (never subtract a long-lived transient against itself).
* `hosts.raw_excess_snr` / `hosts.transient_statistics` — the primary transient
  discriminator (faintest-season quiescent level); validated blind on three
  published SNe.
* `img.monopole_dipole_fit` — monopole vs centroid-offset dipole, as a
  *diagnostic* (never a hard veto: AT2023adsv is a real SN with dipole 5.2).
* `blind.tiled_blind` — full-mosaic tiled search (memmap cache, union footprint,
  per-tile epoch selection, season-split references, local-noise S/N).
* `src/miri.py` + `scripts/60_miri_search.py` — MAST level-3 MIRI differencing.
* `scripts/40_positive_control.py`, `scripts/51_crossmatch_candidates.py`,
  `scripts/52_vet_blind_survivors.py`, `scripts/04_host_scan_all.py`.
* `logs/known_transients_jades.csv` — 75 JADES transients with coordinates
  (arXiv:2406.05060), for exclusion and as bonus positive controls.

### Reproduce Session 2
```bash
python3 scripts/40_positive_control.py --name AT2023adsy --ra 53.13485 \
        --dec -27.82088 --zspec 2.903 --filters F444W
python3 scripts/40_positive_control.py --name AT2023adya --ra 189.12004 \
        --dec 62.23867 --zspec 5.274 --filters F356W,F444W,F277W
python3 scripts/04_host_scan_all.py --zmin 10 --filters F444W,F356W,F277W
python3 scripts/04_host_scan_all.py --zmin 8 --filters F444W,F356W \
        --out logs/hostscan_z8.csv --summary logs/hostscan_z8_summary.csv
python3 scripts/50_tiled_blind.py --name GOODS-S-F444W --ra 53.16 --dec -27.80 \
        --filter F444W --tile 25 --max-epochs 0 --epoch-bin 0
python3 scripts/52_vet_blind_survivors.py --nmax 25
python3 scripts/60_miri_search.py --target MIRI-XDF-new --ra 53.155 \
        --dec -27.7836 --filter F1000W --size 40 --blind
```

### Highest-value next steps (updated)
1. **Tiled searches in the remaining fields** — the machinery is field-agnostic:
   `--ra/--dec` for GOODS-N (189.15 62.24), A2744 (3.5866 −30.3997),
   A S1063 (342.1833 −44.5307), MACS0416 (64.0381 −24.0675), CEERS (214.83 52.82),
   UDS (34.35 −5.15), COSMOS (214.90 52.90). Expect ~15–30 min per field/filter
   (mosaic caching dominates; the cache in `/tmp/z10_cache/mosaic_npy` is reused).
2. **Blind-survivor vetting at scale.** `scripts/52_vet_blind_survivors.py`
   currently tests the top N by local S/N; run it over *all* 2 776 survivors
   (it is cheap — cutouts from the cached memmaps) to turn the 0-survivor result
   into a proper volumetric limit.
3. **MIRI product coverage.** NEXUS-Center (268.4625 65.1992) and UDS-1/2 have
   deep multi-epoch MIRI but the level-3 mosaics do not cover the target
   coordinates; enumerate per-exposure `_i2d` files and mosaic them locally with
   `reproject`, or use the combined mosaics (663 MB / 1.5 GB) with a streamed
   cutout reader.
4. **F560W**: public multi-epoch F560W exists mainly in transient-targeted
   programs (e.g. ASASSN-21qj, 24aecx); a field-level F560W search needs the
   SMILES/MIDIS mosaics.
5. **Volumetric rate limit.** With the tiled area (164 arcmin² per field/filter)
   and the injection-recovery completeness from `validation/`, a Poisson limit
   on the z ≈ 8–12 SN Ia rate per unit volume can now be quoted; extend the tiled
   area over all fields first.

### Gotchas added in Session 2
* DJA per-association mosaics cover *different sub-regions* of a field: a tile
  must be differenced only against epochs that actually cover it (the tiled
  search does this per tile).
* MIRI difference images need a variance rescaling of 4–7 (1/f + PSF mismatch);
  without it every bright source is a "detection".
* Bright-source residuals have tiny formal errors and enormous formal S/N; the
  local MAD-based S/N and the raw-photometry test are the honest discriminators.

## Session 3 additions

### What now exists
* `scripts/53_bulk_survivor_rawtest.py` — vectorised season-split raw-photometry
  test of **every** filtered blind peak (aperture photometry at all positions at
  once per epoch).  Used on 19 631 peaks across 5 fields.
* `scripts/70_cal_dither_audit.py` — per-dither `_cal.fits` forensics (streams
  level-2 exposures from MAST, measures each dither, deletes the file).
* `scripts/54_inspect_bulk_candidates.py` — full per-epoch light curve of any
  bulk-test survivor.
* `candidates/z0194_z8.22_transient/REPORT.md` — the corrected verdict on z0194.
* `validation/cal_audit_*.csv`, `validation/tiled_area.csv`,
  `validation/volumetric_rate_limit.csv`.

### Lessons (important for the next session)
1. **A difference-image S/N ranking is worthless for finding real transients.**
   The top-ranked peaks are always bright-source residuals.  The *raw
   photometry* test, run on **all** peaks, is what decides.
2. **Per-dither `_cal.fits` checks are mandatory.** Three distinct artifact
   classes were caught this way: a cosmic ray in 1 of 6 dithers, a mosaic-level
   artifact absent from every dither (GOODS-N TWINKLE), and a blend/astrometry
   shuffle between programs (opposite trends 0.3″ apart).
3. **z0194 is a real 5σ transient** (all six dithers, rest-frame B/V only,
   P(8 ≤ z ≤ 12) = 0.988).  Its amplitude is ~1.6 mag below a z = 8.2 SN Ia peak,
   so it is either a SN well off peak or a nuclear flare — spectroscopy is the
   only way to decide.
4. The tiled area arithmetic in Session 2 was wrong (164 arcmin² → 45.5 arcmin²
   for GOODS-S); the correct total across five fields is **119.3 arcmin²**, which
   gives a rate limit ~6 orders of magnitude above plausible values — i.e. no
   constraining power on the volumetric rate.

### Next steps (in priority order)
1. **NIRSpec/PRISM spectrum of z0194** (5.5–6 µm) — the single highest-value
   follow-up in the whole project.
2. Run the tiled + bulk-raw pipeline on CEERS, UDS/PRIMER, COSMOS/NEXUS
   (`--ra/--dec` are the only changes; mosaics cache in
   `/tmp/z10_cache/mosaic_npy`).
3. Add a **per-dither veto inside the tiled search** (download only the dithers
   of the peak epoch) so shallow-program mosaics stop generating candidates.
4. MIRI UDS-1/UDS-2/NEXUS: use the combined 0.7–1.5 GB mosaics with a streamed
   cutout reader.


## Session 10 — z0194 is closed

**`KILLED_DQ_AND_OR_RING_ARTIFACT`.**  The apparent brightening of
JADES-GS-53.13569-27.83884 (z = 8.221) is a changing wing/dipole residual of the
bright star 2.75″ to the south: the whole 3–6 px "excess" sits in the south
quadrant (N/E/W are negative), the roll changed 104° between epochs, and the
masked difference image shows it contiguous with the star's residual.  No compact
source exists in the ring in any band.

### Lessons for future candidate vetting (add to the checklist)
1. **Quadrant-split every ring measurement.**  A real off-nuclear source appears
   in one quadrant *independent of any bright star*; a wing/dipole residual always
   sits in the quadrant pointing at the nearest bright star.
2. **Report the *sign* of the other quadrants.**  Negative N/E/W with a positive S
   is a redistribution (PSF/astrometry), not a new source.
3. **Per-dither DQ audit before any epoch mean** — one dither with 72 % of the
   aperture flagged shifted the 2022 reference by a factor of five and produced
   two false "detections" in successive sessions.
4. **Roll angle matters** (PA_V3 from raw `_cal.fits`, never from the north-up DJA
   mosaics): a 104° roll change re-samples every PSF wing in the field.

## Session 11 (Round 2) — what changed and what to run next

### New/changed code
* `src/dja.py` — `annotate_mode()` + `get_epochs(exclude_grism=...)` now classify
  DJA products by **filter/mode**, so the direct imaging frames of grism
  programs are usable epochs (`shallow_grism_ref` flags the short ones).
* `src/qa.py` — the mandatory anti-artifact battery: `dither_audit` (per-dither
  `DQ_frac < 0.05` from raw `_cal.fits`, visit-id selection, `PA_V3` from the raw
  header), `quadrant_split` (disjoint N/E/S/W wedges), `brightest_neighbour`,
  `redistribution_test`, `point_in_region` (MAST `s_region` polygons).
* `scripts/88_antiart_vet.py` — the full battery for one candidate, writes
  `validation/antiart/<name>.json`, `<name>_dithers.csv`, `<name>_quadrant.csv`
  and `plots/antiart_<name>_zoom.png`.
* `scripts/55_field_coverage.py` — honest searched area from the weight maps.
* `scripts/89_collect_candidates.py` — registry of every ≥4.5σ survivor.
* `scripts/90_batch_quadrant_scan.py` — cheap quadrant triage of a whole
  candidate list (`--no-dropout` skips the mosaic-download-heavy dropout test).
* `src/miri.py` — `query_epochs` accepts a sky position; combined 1.7 GB level-3
  mosaics are allowed and cut with memmap.
* `src/hosts.build_host_catalog` — falls back to the committed
  `logs/hosts_zspec.csv` when the DJA NIRSpec dump is unavailable.

### Reproduce the round
```bash
python3 scripts/50_tiled_blind.py --name CEERS-F444W --ra 214.83 --dec 52.82 \
        --filter F444W --tile 25 --max-epochs 0 --min-exptime 800 --epoch-bin 0
python3 scripts/53_bulk_survivor_rawtest.py --field CEERS-F444W --ra 214.83 \
        --dec 52.82 --filter F444W \
        --survivors logs/tiled_candidates_CEERS-F444W.csv \
        --out logs/bulk_rawtest_CEERS-F444W.csv
python3 scripts/55_field_coverage.py --name CEERS-F444W --ra 214.83 --dec 52.82
python3 scripts/89_collect_candidates.py
python3 scripts/90_batch_quadrant_scan.py --no-dropout
python3 scripts/88_antiart_vet.py --name CEERS-c1 --ra 214.842869 --dec 52.776595 \
        --field CEERS --filter F444W
```

### Lessons that must not be lost
1. **A raw-photometry excess is only as good as its epochs.**  Four of the five
   largest "detections" of this round (6.5–35σ) were produced by epochs with
   20–100 % of the aperture DQ-flagged.  Run the dither audit *before* believing
   any candidate.
2. **Select dithers by visit id**, not by a ±N-day window: neighbouring visits
   of the same field fall inside the window and silently replace the epoch.
3. **A DJA association's pointing centre is not its footprint.**  Test the MAST
   `s_region` polygon, otherwise whole epochs are declared "not observed".
4. **The aperture must match the pixel scale**: `_cal` frames are 63 mas/pixel
   (NIRCam LW) while DJA mosaics are drizzled to 40 mas, so "r = 3 px" is 0.19″
   in one and 0.12″ in the other.
5. **The bulk raw-excess annulus (6–11 px) sits inside an extended source.**  For
   a 25 AB galaxy it under-subtracts the background and can fake a 6σ change;
   always cross-check with a 16–26 px annulus or a multiband SED.

### Highest-value next steps
1. Re-difference **GOODS-S and GOODS-N F444W/F356W with the unlocked epochs**
   (GOODS-N gained 24 grism-program direct frames, mostly 2025; GOODS-S gained a
   2026-09 epoch) — the only fields whose new baselines were not used yet.
2. Run the full dither audit on the **Abell 370 F356W** survivors (39 ≥4.5σ, all
   on the cluster arcs) and on the GOODS-N survivors.
3. **MIRI**: only NEXUS-Center and (marginally) UDS-1/UDS-2 are differentiable
   with level-3 products; a deeper F560W search needs per-exposure mosaicking
   (reproject the 122 UDS-2 `_i2d` cutouts) rather than the combined mosaic.
4. `El Gordo`, `MACS J0647`, `MACS J0308`, `PLCK G165` still need raw
   MAST/`s3://stpubdata` mosaicking before they can be searched.
