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
