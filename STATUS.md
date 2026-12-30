# STATUS

_Living status log. Newest entries first._

## 2026-12-30 — Session 1 bootstrap
- Environment: 4 CPU, 15 GB RAM, 56 GB free on `/`, 25 GB `/workspace`, **no GPU**.
- Python 3.13.15; installed astropy 8.0.3, astroquery 0.4.12, sncosmo 2.13.4,
  photutils 3.2.0, reproject 0.21.0, boto3 1.45.10, s3fs, scikit-image 0.26, pandas 3.1.
- Network probes: MAST reachable; `stpubdata` S3 anonymous list OK; `grizli-v2` S3
  listing denied (key-level GET to be tested); TNS HTML 403 (API needs a key).
