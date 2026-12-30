# redshift-10-Ia — prior-free public-archive search for SNe Ia at z ≈ 10

Empirical, model-agnostic search for Type Ia supernovae at z ≈ 8–12 (plus full
vetting of anything uncatalogued at z = 3–8 and z > 12) in public multi-epoch
JWST NIRCam imaging, built on the DAWN JWST Archive per-epoch mosaics and the
DJA/msaexp NIRSpec spectroscopic host catalogue.

**No cosmological rate or delay-time prior is applied anywhere.** Whether SNe Ia
exist at z ≈ 10 is treated as an open empirical question, decided only by pixels,
light curves, colours and Δχ²/ΔBIC. No candidate was ever down-weighted for being
at high redshift.

## Headline results (session 1, `RESULTS.md`)

| quantity | value |
|---|---|
| unique NIRSpec z_spec ≥ 8 hosts catalogued | **235** (32 at z ≥ 10, 7 at z > 12) |
| deepest field | GOODS-S: 42 F444W / 47 F356W / 45 F277W epochs, **1 517 d** baseline |
| single-epoch 5σ point-source depth (F444W) | **29.0–29.3 AB** |
| standard-candle SN Ia peak at z = 10 (F444W) | **28.3 AB** → 74 % of a JADES-deep epoch detects it |
| Track-1 host–epoch difference measurements | **283** over 38 z ≥ 8 hosts |
| hosts with real (raw-photometry) variability | **0** (max raw χ²_red = 2.97) |
| surviving z ≈ 10 SN Ia candidates | **0** — every ≥5σ difference peak is a PSF-subtraction residual at a bright source |
| photometric control vs DJA catalogue | **−0.05 mag** median offset (35 hosts) |
| **session 2**: published JWST SNe recovered blind | **3/3** — AT2023adsy (z=2.903, mono 10.8σ), AT2023adsv (z=3.610, raw 14.1σ), AT2023adya (z=5.274, mono 12.7σ, published 26.05→26.24 mag reproduced as 26.06→26.29) |
| **session 2**: tiled full-mosaic blind area | **164 arcmin²** (262 tiles, GOODS-S F444W, 56 epochs, season-split) |
| **session 2**: z ≥ 8 hosts scanned | **158 hosts / 297 light curves / 16 fields → 0 detections** |
| **session 2**: MIRI F1000W 5σ depth | **30.7 AB (1.9 nJy)**; 110 epoch detections, 0 monopoles |

The archive is deep enough: the limiting factor for finding a z ≈ 10 SN Ia is
cadence × solid angle, not sensitivity. See `RESULTS.md` §5 for exactly what this
does and does not prove.

![completeness](plots/completeness_vs_magnitude.png)

## Pipeline

```
src/dja.py      DJA API client, per-epoch mosaic download + cutout cache
src/img.py      kernel solve (Alard-Lupton Gaussians), FFT convolution,
                analytic variance propagation, empirical variance rescaling,
                matched filter, flux-limit maps, aperture photometry
src/hosts.py    Track 1: per-host epoch discovery, leave-one-out reference
                stacks, forced difference photometry + raw photometry control
src/blind.py    blind full-frame difference search (Tracks 2/3/4)
src/models.py   SALT3 + CCSN library, empirical Madau-type IGM, dust, DRW
src/arena.py    flat-prior model × redshift arena with analytic amplitudes
src/inject.py   synthetic injection, standard-candle normalisation
src/plots.py    diagnostic figures
```

## Reproduce
```bash
python3 -m pip install -r requirements.txt
python3 scripts/00_env_audit.py
python3 scripts/02_field_inventory.py
python3 scripts/03_host_lc.py --field GOODS-S --ra 53.12 --dec -27.80 \
        --filter F444W --zmin 8 --radius 12 --max-epochs 0
python3 scripts/10_validation_injection.py
python3 scripts/20_blind_search.py --name GOODS-S-deep-multiyear-f444w \
        --ra 53.1664 --dec -27.8216 --filter F444W --roi 20 --box-arcmin 0.3
python3 scripts/30_candidate_report.py --host z0194_53.1357-27.8388
python3 -m pytest tests -q
```

## Layout
- `src/` pipeline library · `scripts/` runnable phases · `tests/` pytest (12 tests)
- `validation/` injection–recovery, limit maps, calibration, blind-search montages
- `candidates/<id>/` per-candidate `REPORT.md` + leaderboard/P(z)/light-curve PNGs
- `logs/` machine-readable tables (`fields_epochs.csv`, `field_ranking.csv`,
  `hosts_zspec.csv`, `hostlc_*.csv`, `blind_candidates_*.csv`)
- `STATUS.md`, `EXPERIMENTS.md`, `RESULTS.md`, `HANDOFF.md`

## Honesty contract
Every candidate report carries an explicit label
(`STRONG_Z10_SNIA_CANDIDATE`, `STRONG_HIGHZ_SNIA_CANDIDATE`,
`HIGHZ_NON_IA_TRANSIENT`, `AGN_OR_TDE`, `LOWZ_IMPOSTOR`, `ARTIFACT`). A candidate
is only accepted if its signal survives the raw-photometry control (i.e. is not a
subtraction residual), multi-epoch coherence, the model arena and the dropout
test. Nothing is submitted to TNS, MPC or Skydex.
