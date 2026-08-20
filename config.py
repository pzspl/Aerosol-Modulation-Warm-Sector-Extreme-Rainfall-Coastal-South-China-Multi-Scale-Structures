"""Central configuration for the paper-reproduction project.

External input locations are supplied through environment variables.  This
keeps machine-specific paths out of code and lets independent reviewers use
either the documented project defaults or a local data mirror.  The project
never writes to source-data locations.
"""
from __future__ import annotations

import os
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parent
DATA_DIR = PROJECT_ROOT / "data"
RAW_DATA_DIR = DATA_DIR / "raw"
REFERENCE_DIR = DATA_DIR / "reference"


def configured_path(variable: str, relative_default: str) -> Path:
    """Return an environment override or the portable project-local default."""
    value = os.environ.get(variable)
    return Path(value).expanduser() if value else PROJECT_ROOT / relative_default


WRF_ROOT = configured_path("AEROSOL_MCS_WRF_ROOT", "data/raw/wrfout")
NPY_ROOT = configured_path("AEROSOL_MCS_NPY_ROOT", "data/raw/diagnostics")
OBS_RAIN_FILE = configured_path("AEROSOL_MCS_OBS_RAIN_FILE", "data/raw/observations/rain.txt")
OBS_SURFACE_ROOT = configured_path("AEROSOL_MCS_OBS_SURFACE_ROOT", "data/raw/observations/surface")
PROVINCE_SHP = configured_path("AEROSOL_MCS_PROVINCE_SHP", "data/raw/boundaries/province.shp")

PROCESSED_DIR = DATA_DIR / "processed"
OUTPUT_DIR = PROJECT_ROOT / "outputs"
FIGURE_DIR = OUTPUT_DIR / "figures"
LOG_DIR = OUTPUT_DIR / "logs"
DOCS_DIR = PROJECT_ROOT / "docs"
SOURCE_ARCHIVE_DIR = PROJECT_ROOT / "source_archive"

EXPERIMENTS = ("MIN", "025", "AVE", "075", "MAX")
COLORS = ("#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187")

# d03 grid boxes used in the supplied workflows (y0, y1, x0, x1).
SYSTEM_BOX = (40, 150, 150, 325)
CONV_BOXES = {
    "development": {"MIN": (63, 73, 191, 201), "025": (76, 86, 234, 244),
                    "AVE": (85, 95, 262, 272), "075": (57, 67, 205, 215),
                    "MAX": (71, 81, 228, 238)},
    "adjustment": {"MIN": (49, 59, 235, 245), "025": (69, 79, 252, 262),
                   "AVE": (77, 87, 270, 280), "075": (79, 89, 265, 275),
                   "MAX": (69, 79, 248, 258)},
}

PAPER_WINDOWS = {
    "development": ("2022-05-10T21:00:00", "2022-05-11T05:00:00"),
    "adjustment": ("2022-05-11T05:00:00", "2022-05-11T12:00:00"),
}
LEGACY_SLICES = {"development": slice(10, 30), "adjustment": slice(30, 50)}

# Archived diagnostic arrays begin at 18:00 UTC on 10 May and are sampled at
# 20-minute intervals.  Individual scripts infer their final timestamp from
# each array's length instead of padding incomplete records.
DIAGNOSTIC_START_UTC = "2022-05-10T18:00:00"
DIAGNOSTIC_INTERVAL_MINUTES = 20
DIAGNOSTIC_RATE_FACTOR = 3.0  # 20-minute accumulated tendencies -> hourly rate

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

for _path in (RAW_DATA_DIR, REFERENCE_DIR, PROCESSED_DIR, FIGURE_DIR, LOG_DIR, DOCS_DIR):
    _path.mkdir(parents=True, exist_ok=True)
