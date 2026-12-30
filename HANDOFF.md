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
