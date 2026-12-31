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
| E18 | 2026-12-30 | wide-baseline season-split LOO | `src/hosts.host_lightcurve(loo_mode="season")` | Track-1 hosts | self-subtraction of a long-lived z~10 transient removed; AT2023adsy's 2022 epoch now appears at S/N −11.8 against the 2023 reference |
| E19 | 2026-12-30 | monopole vs dipole decomposition | `src/img.monopole_dipole_fit` | synthetic + real | pure monopole -> ratio 1e-24, 0.6 px offset -> ratio 7.2 |
| E20 | 2026-12-30 | positive control: AT2023adsy (z=2.903 Ia) | `scripts/40_positive_control.py` | GOODS-S F444W, 7 epochs | **monopole S/N 10.8**, raw excess 12.5σ, raw flux 7.0->19.9 nJy |
| E21 | 2026-12-30 | positive control: AT2023adsv (z=3.610 IIP) | same | GOODS-S F444W+F356W | monopole 6.5 with dipole 5.2 (host-dominated), **raw excess 14.1σ** -> dipole veto would have discarded a real SN |
| E22 | 2026-12-30 | positive control: AT2023adya (z=5.274) | same | GOODS-N F277W/F356W/F444W | **monopole S/N 12.7**; raw F356W 71.9 -> 57.5 nJy = 26.06 -> 26.29 mag (published 26.05 -> 26.24) |
| E23 | 2026-12-30 | JADES known-transient catalogue | arXiv:2406.05060 tables | literature | 75 transients with coordinates (15 at z>=3, max z=4.82) -> `logs/known_transients_jades.csv` |
| E24 | 2026-12-30 | tiled full-mosaic blind search | `scripts/50_tiled_blind.py` | GOODS-S F444W, 56 epochs, 262 tiles = 164 arcmin^2 | 30 983 raw peaks -> 2 776 after local-noise+monopole+faint-source filters -> **0 of the top 25 pass the raw-photometry test** (max 3.2σ) |
| E25 | 2026-12-30 | z>=10 host scan (all 32 hosts, 3 filters) | `scripts/04_host_scan_all.py` | GOODS-S/N, COSMOS, UDS, MoM, NGDEEP, A2744 | 56 light curves, **0 detections**, max raw excess 3.3σ |
| E26 | 2026-12-30 | z>=8 host scan (208 hosts, 17 fields) | same | all DJA fields | 225 light curves / 122 hosts completed, **0 detections**, 2 hosts at 5σ raw excess (vetted) |
| E27 | 2026-12-30 | MIRI F1000W multi-epoch differencing | `src/miri.py`, `scripts/60_miri_search.py` | MIRI-XDF (GOODS-S), 4x28 ks | 5σ limit **30.7 AB (1.9 nJy)**; 110 epoch detections, **0 monopoles**; variance rescaling 4-7 |
| E28 | 2026-12-30 | raw-photometry vetting of 200 blind survivors | `scripts/52_vet_blind_survivors.py` | GOODS-S tiled survivors | **0/200 at >=5 sigma** (max 3.22σ, median 1.18σ) |
| E29 | 2026-12-30 | tiled blind search, Abell 2744 F444W | `scripts/50_tiled_blind.py` | 158 tiles, up to 6 epochs | 56 258 epoch detections -> 52 879 merged -> 2 812 after filters -> **0/40 top survivors pass the raw-photometry test** |
| E30 | 2026-12-30 | bulk season-split raw-photometry test of ALL filtered blind peaks | `scripts/53_bulk_survivor_rawtest.py` | 2 776 GOODS-S + 2 812 A2744 peaks | 11 + 3 peaks at >=4.5σ (max 12.8σ / 5.5σ); all subsequently shown to be artifacts |
| E31 | 2026-12-30 | raw `_cal.fits` dither audit, GOODS-S bulk survivors | `scripts/70_cal_dither_audit.py` | obsids 192112284, 454289823 | 6.6σ flash present in **1 of 6 dithers** (CR); 12.8σ blend scatters 2x between dithers (astrometry/blend) |
| E32 | 2026-12-30 | raw `_cal.fits` dither audit, z0194 (z=8.22) | same | obsids 200061690 (bright) vs 224908640 (quiet), F356W 5669 s | 0.418±0.051 vs 0.306±0.020 MJy/sr = **1.367x, 5.0σ, present in all 6 dithers** -> real transient |
| E33 | 2026-12-30 | z0194 multi-band difference arena | `src/arena.py` | F277W+F356W+F444W, 9 points | Ia-nugent z=8.5, χ²_red=2.5; **P(8-12)=0.988**; ΔBIC(Ia vs Ib/c)=0.2 (no subtype claim) |
| E34 | 2026-12-30 | tiled blind search, GOODS-N F444W | `scripts/50_tiled_blind.py` | 153 tiles = 26.6 arcmin², 24 epochs | 40 566 merged -> 4 340 filtered -> 10 at >=4.5σ, all in the shallow TWINKLE epochs |
| E35 | 2026-12-30 | raw dither audit, GOODS-N 95.5σ peak | `scripts/70_cal_dither_audit.py` | obsid 389719759 | flux ≈ 0 in **all 4 dithers** (-0.07,+0.16,-0.00,+0.02 MJy/sr) -> mosaic artifact |
| E36 | 2026-12-30 | z=3-8 host scan | `scripts/04_host_scan_all.py` | GOODS-S/N, A2744, A1063, MACS0416, CEERS | 223 light curves / 143 hosts, **0 detections**, max 5.6σ |
| E37 | 2026-12-30 | MIRI F560W/F770W inventory + search | `src/miri.py` | MAST level-3 | product-selection bug fixed (per-exposure i2d filenames carry no filter); deep fields UDS-1/2, NEXUS-Center; UDS-2 only 1 epoch assemblable (122 per-exposure cutouts) |
| E38 | 2026-12-30 | volumetric SN Ia rate upper limit | `validation/volumetric_rate_limit.csv` | 99.5 arcmin² tiled area | R(8<z<12) < 8.5e2 Gpc^-3 yr^-1 (95%); ~6 orders above plausible rates -> no constraining power |
| E39 | 2026-12-30 | same-detector control test, z0194 F356W | `scripts/71`, `scripts/72` | obsids 200061690 vs 224908640, NRCALONG only | 3 controls stable to 1–3 % (ratio 0.975±0.027 at 6 px); target ratio 1.538 → **z = 20.7** (50 at 9 px). First pass was invalid (stack mixed NRCALONG+NRCBLONG) — bug fixed |
| E40 | 2026-12-30 | background/halo gradient test, z0194 | `scripts/74` | 6+6 dithers, annuli 5→60 px | sky pedestal differs uniformly by −0.0061 MJy/sr at all radii; host ratio background-independent (1.507/1.501/1.491) → not a halo artifact |
| E41 | 2026-12-30 | imaging forensics + centroid, z0194 | `scripts/73` | F277W/F356W/F444W quiet/bright stacks | excess centroid 39 mas (F444W) / 160 mas (F356W) from the nucleus; PNGs saved |
| E42 | 2026-12-30 | NIRSpec line diagnostics, z0194 | DJA msaexp v4.4 | PRISM + G395M/G395H/G140M | z=8.221 from [O III] doublet; no [Ne V] (8.6±12.3), no He II 4687 (−3.7±9.7) → no AGN signature |
| E43 | 2026-12-30 | z=3-8 5.6σ hit audit | `scripts/70` | z0502, obsid 369463937 | per-dither 0.205/0.107/0.126 MJy/sr (2× scatter, one dither high) → not confirmed |
| E44 | 2026-12-30 | detector orientation (roll) for every z0194 epoch | `scripts/77` | 9 epochs, F277W/F356W/F444W | **detector PA = 270.0° in all epochs** → spike pattern frozen while flux varies by 40–56 % |
| E45 | 2026-12-30 | spike-geometry alignment | `scripts/76`, `scripts/77` | star 2.75″ at PA 3.8° | nearest hex spike is **26.2° away**; excess major axis 39° from the star vector |
| E46 | 2026-12-30 | excess shape (5-px moments) | inline | F356W bright−quiet | **FWHM 223×189 mas, ell 0.15, 0.99× host FWHM**, centroid 48 mas from the nucleus → compact, nuclear |
| E47 | 2026-12-30 | full 2022-2026 light curve | `scripts/77` | 9 epochs × 3 bands | monotonic rise, bluest band strongest (F277W +56 %, F356W +44 %, F444W +7 %) |
| E48 | 2026-12-30 | aperture/annulus reconciliation, z0194 | `scripts/80` | 3 bands × 3 epochs, radii 3–10 px, fixed 16–26 px annulus | all three bands rise (+45 % F277W, +40 % F356W, +18 % F444W); the Session-3/4 −9 % F277W was an (8,14) px-annulus artifact |
| E49 | 2026-12-30 | true PA_V3 from raw cal headers | `scripts/78` | ranged reads of level-2 headers | PA_V3 = 308.06° (2022-10), 52.03° (2023-11), 300.06° (2025-10) → roll changes by 104° while flux varies; DJA north-up mosaics had masked this |
| E50 | 2026-12-30 | MAST late-epoch search + measurement | `scripts/79` | program 4549 F356W 2025-10-24 | flux 0.324 ± 0.040 MJy/sr = baseline (0.306 ± 0.020) → **the event faded**; program 10149 (2026-10) still exclusive |
| E51 | 2026-12-30 | referee tests 1-3 on raw frames | `scripts/81` | 4 epochs × 7 bands, r=3/6 px, far 16-26 px annulus | F090W non-detection (−0.51/+0.43), F356W 0.39→0.81→0.71, controls stable, PIXAR_SR/PHOTMJSR identical |
| E52 | 2026-12-30 | azimuthal star-wing profile | `scripts/82` | 24 azimuths at r=2.75″ × 3 epochs | halo median −0.04/−0.02/−0.03 vs target 0.50/0.82/0.71 → **wing excluded**; PA_V3 rotates 308°→52°→300° |
| E53 | 2026-12-30 | 4-epoch proof figure + paper draft | inline | all bands | `z0194_4epoch_proof.png`, `PAPER.md`; late-time flux aperture-dependent (0.32 at 3 px vs 0.71 at 6 px) → fade unconfirmed |
| E54 | 2026-12-30 | unified nJy photometry + F090W + growth curve | `scripts/83` | 4 epochs × 7 bands, per-frame PIXAR_SR | F090W +1.2σ with a matching sky offset (clean); Δflux rises from +13 nJy (r=3) to +46 nJy (r=8) → whole source brightened → **WEAKENED_BY_F090W_OR_APERTURE_NOISE** |
| E55 | 2026-12-30 | NIRSpec MSA coverage + spectrum comparison | `scripts/84` | PID 1286 vs 6541 `_x1d` (19+19 files) | PID 1286 has the source in 9 files, **PID 6541 in none (nearest 7.62″)**; [O III] 5007/4959 = 2.93; [Ne V]/He II undetected; continuum 0.5–0.6× imaging (slit loss) |
| E56 | 2026-12-30 | radial ring profile + DQ audit | `scripts/85` | 3 epochs, per-dither r=3/6 px | 2022 dither 0 has 72 % DQ in the r=3 aperture (6.3 nJy, invalid) → clean value 30.0 nJy; corrected amplitude +15 %/+40 %/+58 %; 2025 within 13 % of 2022 |
| E57 | 2026-12-30 | per-dither DQ-free photometry, all bands/epochs | `scripts/86` | 49 dithers | ring 24.9→44.0 nJy (+19.2±1.9, 9.9σ); core +5.7±1.4 (4.1σ) clean |
| E58 | 2026-12-30 | ring quadrant + 2° azimuthal + masked zoom | `scripts/87` | DQ-free stacks | **all excess in the S quadrant (star direction)**, N/E/W negative; no narrow spike; no compact source → `KILLED_DQ_AND_OR_RING_ARTIFACT` |
| E14 | 2026-12-30 | test suite | `pytest tests -q` | — | 12 passed (incl. z=10 IGM dropout, kernel recovery, 5σ injection, multiband Ia-vs-CCSN, single-band degeneracy honesty) |
