"""Paper-wide configuration for the aerosol-MCS reproduction package.

The constants in this module follow the submitted manuscript rather than the
historical notebook numbering. External data locations can be overridden with
environment variables; no source-data directory is used as an output target.
"""
from __future__ import annotations

import os
from datetime import datetime
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
REFERENCE_DIR = DATA_DIR / "reference"
OUTPUT_DIR = PROJECT_ROOT / "outputs"
FIGURE_DIR = OUTPUT_DIR / "figures"
DOCS_DIR = PROJECT_ROOT / "docs"


def configured_path(variable: str, relative_default: str) -> Path:
    """Return an environment override or a project-local default path."""
    value = os.environ.get(variable)
    return Path(value).expanduser() if value else PROJECT_ROOT / relative_default


WRF_ROOT = configured_path("AEROSOL_MCS_WRF_ROOT", "data/raw/wrfout")
GEO_ROOT = configured_path("AEROSOL_MCS_GEO_ROOT", "data/raw/wps")
NPY_ROOT = configured_path("AEROSOL_MCS_NPY_ROOT", "data/raw/diagnostics")
OBS_RAIN_FILE = configured_path(
    "AEROSOL_MCS_OBS_RAIN_FILE", "data/raw/observations/rain.txt"
)
OBS_SURFACE_ROOT = configured_path(
    "AEROSOL_MCS_OBS_SURFACE_ROOT", "data/raw/observations/surface"
)
PROVINCE_SHP = configured_path(
    "AEROSOL_MCS_PROVINCE_SHP", "data/raw/boundaries/province.shp"
)
FIGURE14_ARTWORK = configured_path(
    "AEROSOL_MCS_FIGURE14_ARTWORK", "data/raw/artwork/figure14_conceptual_model.png"
)


EXPERIMENTS = ("MIN", "025", "AVE", "075", "MAX")
EXPERIMENT_COLORS = {
    "MIN": "#f6e61f",
    "025": "#72d054",
    "AVE": "#23a684",
    "075": "#2b758e",
    "MAX": "#414187",
}

SIMULATION_START_UTC = datetime(2022, 5, 9, 12)
SIMULATION_END_UTC = datetime(2022, 5, 11, 12)
ACCUMULATION_START_UTC = datetime(2022, 5, 10, 12)
ACCUMULATION_END_UTC = datetime(2022, 5, 11, 12)
DIAGNOSTIC_START_UTC = datetime(2022, 5, 10, 18)
DIAGNOSTIC_END_UTC = datetime(2022, 5, 11, 12)
DIAGNOSTIC_INTERVAL_MINUTES = 20
DIAGNOSTIC_RATE_FACTOR = 3.0

PAPER_WINDOWS = {
    "development": (datetime(2022, 5, 10, 21), datetime(2022, 5, 11, 5)),
    "adjustment": (datetime(2022, 5, 11, 5), datetime(2022, 5, 11, 12)),
}

MCE_WINDOWS = {
    "initiation": (datetime(2022, 5, 10, 19), datetime(2022, 5, 10, 22)),
    "development": (datetime(2022, 5, 10, 22), datetime(2022, 5, 11, 1)),
    "peak": (datetime(2022, 5, 11, 1), datetime(2022, 5, 11, 4)),
    "maintenance": (datetime(2022, 5, 11, 4), datetime(2022, 5, 11, 8)),
    "decay": (datetime(2022, 5, 11, 8), datetime(2022, 5, 11, 12)),
}

# Tuple order is y0, y1, x0, x1. At 1 km spacing this is the manuscript's
# 170 km x 200 km study region (reported in the text as 200 km x 170 km).
STUDY_BOX = (20, 190, 130, 330)
DCT_BOX = STUDY_BOX
GRID_SPACING_KM = 1.0
GRAVITY_M_S2 = 9.81
HYDROMETEOR_VARIABLES = ("QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")

SYSTEM_SCALE_MIN_KM = 150.0
INTERMEDIATE_SCALE_MIN_KM = 50.0
INTERMEDIATE_SCALE_MAX_KM = 150.0
CONVECTIVE_SCALE_MAX_KM = 50.0

# The candidate mask follows Sect. 2.7. The DCT intermediate component is used
# as the object intensity field after candidates are labeled on the original
# column-integrated total hydrometeor field.
MCE_CANDIDATE_THRESHOLD_KG_M2 = 1.0
MCE_AREA_CLASSES_KM2 = {
    "small": (0.0, 250.0),
    "medium": (250.0, 500.0),
    "large": (500.0, 1000.0),
    "total": (0.0, float("inf")),
}

CONVECTIVE_CORE_BOXES = {
    "development": {
        "MIN": (63, 73, 191, 201), "025": (76, 86, 234, 244),
        "AVE": (85, 95, 262, 272), "075": (57, 67, 205, 215),
        "MAX": (71, 81, 228, 238),
    },
    "adjustment": {
        "MIN": (49, 59, 235, 245), "025": (69, 79, 252, 262),
        "AVE": (77, 87, 270, 280), "075": (79, 89, 265, 275),
        "MAX": (69, 79, 248, 258),
    },
}

BACKGROUND_TIMES_UTC = (
    datetime(2022, 5, 10, 0), datetime(2022, 5, 10, 12),
    datetime(2022, 5, 11, 0), datetime(2022, 5, 11, 12),
)
REFLECTIVITY_TIMES_UTC = (
    datetime(2022, 5, 10, 18), datetime(2022, 5, 10, 22),
    datetime(2022, 5, 11, 0), datetime(2022, 5, 11, 2),
    datetime(2022, 5, 11, 4), datetime(2022, 5, 11, 8),
)

SYSTEM_DIAGNOSTIC_FILES = {
    "surface_precipitation": "aerosol_arr_ps_list.npy",
    "microphysics": "aerosol_mic_list   .npy",
    "storage": "aerosol_Qphi_list  .npy",
    "advection": "aerosol_Qdiv_list  .npy",
}
CORE_DIAGNOSTIC_PREFIXES = {
    "development_core": "诊断100-120",
    "adjustment_core": "诊断120-144",
}
CLOUD_DIAGNOSTIC_DIR = NPY_ROOT / "诊断"
FIGURE_S10_REFERENCE = REFERENCE_DIR / "system_microphysics_conversion_rates.csv"


def experiment_dir(experiment: str) -> Path:
    """Return the WRF directory for one manuscript experiment."""
    if experiment not in EXPERIMENTS:
        raise ValueError(f"Unknown experiment: {experiment}")
    return WRF_ROOT / f"aerosol{experiment}"
