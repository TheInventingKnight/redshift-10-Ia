# EXPERIMENTS

Chronological log of every executable experiment, its inputs, and its outcome.
All artefacts referenced here are committed (CSV/PNG/JSON); raw FITS are not.

| # | date | experiment | script | input | outcome |
|---|------|-----------|--------|-------|---------|
| E0 | 2026-12-30 | environment audit | `scripts/00_env_audit.py` | local | 4 CPU / 15 GB / no GPU / 56 GB scratch; all astro packages present |
| E1 | 2026-12-30 | MAST JWST public-imaging probe | inline | MAST API | 4 909 public F444W imaging rows; 1 260 distinct targets |
| E2 | 2026-12-30 | S3 + DJA endpoint probe | inline | `stpubdata`, `grizli-v2`, DJA API | stpubdata lists; DJA API live (1.7 s/query); `grizli-v2` list denied but key-level GET works |
| E3 | 2026-12-30 | DJA per-epoch mosaic API semantics | inline | `assoc_mosaic` | returns per-association sub-mosaics on a common 40 mas grid; *footprint intersection*, not coverage — must re-query per host |
| E4 | 2026-12-30 | NIRSpec catalogue build | `src/hosts.build_host_catalog` | DJA msaexp v4.4 (80 367 spectra) | 8 980 unique grade≥2 z_spec≥3 hosts; 235 at z≥8; 32 at z≥10; 7 at z>12 → `logs/hosts_zspec.csv` |
| E5 | 2026-12-30 | field/filter epoch inventory (23 fields × 8 filters) | `scripts/02_field_inventory.py` | DJA API | GOODS-S deepest (42 F444W / 47 F356W / 45 F277W, 1 517 d); El Gordo, MACS0308, MACS0647, PLCK G165 absent from DJA → `logs/fields_epochs.csv`, `logs/field_ranking.csv` |
| E6 | 2026-12-30 | kernel-solve / subtraction numerics | `tests/test_pipeline.py` | synthetic | kernel sum recovered to 5 %; diff scatter < 5 % of input |
| E7 | 2026-12-30 | blind search, 10 deepest F444W epochs, 60″ ROI | `scripts/20_blind_search.py` | GOODS-S 53.16 −27.81 | 35 ≥5σ peaks; **all** on bright sources (ref S/N 87–4 200); baseline only 9 d because "deepest" epochs cluster in one week |
| E8 | 2026-12-30 | Track 1 host-first differencing, z≥8, F444W | `scripts/03_host_lc.py` | 38 GOODS-S hosts, 89 epochs, 283 host-epochs | diff S/N up to 17 but raw host χ²_red ≤ 2.97 (median 1.06) → all difference signals are subtraction residuals; no transient |
| E9 | 2026-12-30 | injection–recovery, SALT3 z=3/5/8/10/12 | `scripts/10_validation_injection.py` | real GOODS-S difference images | 5σ single-epoch depth 29.0–29.3 AB; recovery 98 % @26 mag, 91 % @27.5, 41 % @29, 0 % @30 (56 injections/point) |
| E10 | 2026-12-30 | standard-candle reach vs redshift | `src/inject.salt3_peak_mag` | SALT3, M_B=−19.3, flat ΛCDM | F444W peak: 30.2 (z=3), 27.8 (z=5), 27.9 (z=8), 28.3 (z=10), 29.3 (z=12) |
| E11 | 2026-12-30 | photometric control vs DJA catalogue | inline | 35 z≥8 hosts | median offset −0.05 mag, MAD 0.32 mag (0.4″ aperture) → `validation/calibration_vs_dja_catalog.csv` |
| E12 | 2026-12-30 | multi-year blind search (epoch binning 180 d) | `scripts/20_blind_search.py` | 53.1664 −27.8216, 4 epochs 2022→2026 | 30 ≥5σ peaks, all on bright reference sources; no off-source transient |
| E13 | 2026-12-30 | subtype gauntlet on 4 top hosts | `scripts/30_candidate_report.py` | Track-1 light curves | arena + P(z) + ΔBIC leaderboards; all 4 labelled `ARTIFACT` because raw photometry is constant |
| E15 | 2026-12-30 | dropout/photo-z/archival vetting on real objects | `scripts/31_vet_position.py` | JADES-GS-z14-0 (z=14.08), host z0194 (z=8.22) | both reproduce the expected Lyman-break pattern; photo-z P(8–12)=0.96 for the z=8.22 host; 755 archival exposures found at the z=14.1 position |
| E16 | 2026-12-30 | Track 1 on lensed cluster Abell 2744 (F444W) | `scripts/03_host_lc.py` | 18 z≥8 hosts, 3–4 epochs each | max diff S/N 3.4, raw χ²_red 0.2–0.9 → no variability |
| E17 | 2026-12-30 | Track 1 extension, F356W, 5 ≤ z < 9 | `scripts/03_host_lc.py` | 116 GOODS-S hosts, 102 epochs, 916 host-epochs | 5 hosts with raw χ²_red > 5, all explained by single-epoch systematics (worst: grism-reference epochs, −140 nJy residual); no transient. `get_epochs` now excludes grism associations |
| E14 | 2026-12-30 | test suite | `pytest tests -q` | — | 12 passed (incl. z=10 IGM dropout, kernel recovery, 5σ injection, multiband Ia-vs-CCSN, single-band degeneracy honesty) |
