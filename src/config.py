"""Configuration for the z~10 SN Ia archival search."""
import os

CACHE = os.environ.get("Z10_CACHE", "/tmp/z10_cache")
CUTOUT = os.path.join(CACHE, "cutouts")
MOSAIC = os.path.join(CACHE, "mosaic")
CACHE_CAP_GB = 35.0

DJA_API = "https://grizli-cutout.herokuapp.com"

# Filters that matter at z~10 (rest-frame mapping at z=10, (1+z)=11):
#   F090W/F115W  -> rest 0.08-0.10 um  (blueward of Lya, MUST be blank)
#   F277W/F356W  -> rest 0.25-0.32 um  (UV, Fe-group blanketing -> suppressed for Ia)
#   F444W        -> rest 0.40 um       (rest B, near peak)
#   F560W        -> rest 0.51 um       (rest V)
#   F770W        -> rest 0.70 um       (rest R, secondary NIR bump)
#   F1000W       -> rest 0.91 um       (rest I)
BLUE_FILTERS = ["F070W", "F090W", "F115W", "F150W"]
RED_FILTERS = ["F200W", "F277W", "F356W", "F410M", "F444W"]
MIRI_FILTERS = ["F560W", "F770W", "F1000W", "F1280W", "F1500W", "F1800W", "F2100W"]

# Effective wavelengths (um) used for the z~10 rest-frame mapping / IGM dropout.
FILTER_EWAVE = {
    "F070W": 0.704, "F090W": 0.902, "F115W": 1.154, "F150W": 1.501,
    "F200W": 1.990, "F277W": 2.786, "F356W": 3.563, "F410M": 4.092,
    "F444W": 4.421, "F560W": 5.6, "F770W": 7.7, "F1000W": 10.0,
    "F1280W": 12.8, "F1500W": 15.0, "F1800W": 18.0, "F2100W": 21.0,
}

# sncosmo bandpass names
SNC_BAND = {f: f.lower() for f in FILTER_EWAVE}

# Reference cosmology for luminosity distance only (no rate priors are ever used).
H0, OM0, OL0 = 70.0, 0.3, 0.7

# Key lensed clusters (RA, Dec, name) -- searched in Track 2.
CLUSTERS = [
    ("Abell 2744", 3.5866, -30.3997),
    ("MACS J0416", 64.0381, -24.0675),
    ("MACS J0417", 64.3945, -11.8953),
    ("El Gordo", -53.6355, -49.2425),
    ("MACS J0308", 47.1060, -26.5820),
    ("SMACS J0723", 110.8322, -73.4552),
    ("Abell S1063", 342.1833, -44.5307),
    ("MACS J0647", 101.9590, 70.1843),
    ("RX J2129", 322.4160, 0.0897),
    ("Abell 370", 39.9700, -1.5767),
    ("MACS J1149", 177.3980, 22.3986),
    ("PLCK G165", 165.7192, 42.4661),
    ("SMACS J0416", 64.0378, -24.0680),
    ("Abell 1689", 197.8750, -1.3417),
    ("MACS J0744", 116.2160, 39.4630),
    ("RX J1347", 206.8770, -11.7533),
    ("MACS J1423", 215.9497, 24.0788),
    ("WHL0137", 24.4170, -8.4570),
    ("Sunburst Arc", 177.4264, -4.9990),
    ("SPT-CL J0615", 93.9653, -55.9503),
]
