# redshift-10-Ia — Prior-Free Public-Archive Search for SNe Ia at z ≈ 10

Empirical, model-agnostic search for Type Ia supernovae at z ≈ 8–12 (plus full
vetting of any uncatalogued candidate at z = 3–8 and z > 12) in public
multi-epoch JWST NIRCam/MIRI and HST archival imaging.

**No cosmological rate/delay-time prior is applied at any stage.** Whether SNe Ia
exist at z ≈ 10 is treated as an open empirical question decided only by pixels,
light curves, colors and Δχ²/ΔBIC likelihood comparisons.

## Layout
- `src/` — pipeline library (archive I/O, difference imaging, photometry, SED/LC fitting)
- `scripts/` — runnable phase scripts (probes, ranking, hunting, validation)
- `tests/` — pytest unit tests (incl. synthetic z=10 SALT3 vs IIP/SLSN/AGN separation)
- `validation/` — injection–recovery, positive/negative controls, diagnostic plots
- `candidates/<id>/` — per-candidate REPORT.md + diagnostic PNGs
- `logs/` — machine-readable tables (`fields.csv`, epoch tables, probe logs)
- `STATUS.md`, `EXPERIMENTS.md`, `RESULTS.md`, `HANDOFF.md` — living documents

## Reproduce
```
python3 -m pip install -r requirements.txt
python3 scripts/00_env_audit.py
python3 scripts/01_phase1_probes.py
python3 scripts/02_rank_fields.py
python3 -m pytest tests -q
```

## Honesty contract
Every candidate report states an explicit label
(`STRONG_Z10_SNIA_CANDIDATE`, `STRONG_HIGHZ_SNIA_CANDIDATE`, `HIGHZ_NON_IA_TRANSIENT`,
`AGN_OR_TDE`, `LOWZ_IMPOSTOR`, `ARTIFACT`). Nothing is submitted externally.
