"""Export Figure 8 convective-scale PSD maps and stage precipitation to CSV.

The CSV is intentionally long-form: every plotted grid cell retains indices,
latitude, longitude, DCT-derived convective PSD, stage precipitation, and the
representative-core flag.  It is large, but it is the direct plotting input.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from netCDF4 import Dataset
from scipy.fft import dctn, idctn

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import write_csv, wrf_files, wrf_time
from config import CONV_BOXES, EXPERIMENTS, PAPER_WINDOWS, WRF_ROOT


HYDROMETEORS = ("QCLOUD", "QRAIN", "QICE", "QSNOW", "QGRAUP")
GRAVITY = 9.81
GRID_SPACING_KM = 1.0
CONVECTIVE_WAVELENGTH_MAX_KM = 50.0


def column_hydrometeor_mass(ds: Dataset) -> np.ndarray:
    """Return column-integrated total hydrometeor mass in kg m-2."""
    pressure = np.asarray(ds["P_HYD"][0], dtype=np.float64)
    top = float(np.asarray(ds["P_TOP"][0]))
    top_plane = np.full((1, *pressure.shape[1:]), top, dtype=np.float64)
    dp = -np.diff(np.concatenate([pressure, top_plane], axis=0), axis=0)
    total = np.zeros_like(pressure)
    for variable in HYDROMETEORS:
        total += np.asarray(ds[variable][0], dtype=np.float64) * dp / GRAVITY
    return np.sum(total, axis=0)


def convective_psd(field: np.ndarray, dx_km: float = 1.0) -> np.ndarray:
    """Return the squared convective DCT reconstruction at each grid cell.

    This is a squared reconstructed amplitude retained for visual comparison,
    not a conventional frequency-domain power spectral density.
    """
    ny, nx = field.shape
    y_mode, x_mode = np.indices(field.shape)
    wavenumber = np.hypot(y_mode / (2.0 * ny * dx_km), x_mode / (2.0 * nx * dx_km))
    wavelength = np.divide(1.0, wavenumber, out=np.full(field.shape, np.inf), where=wavenumber > 0)
    coefficients = dctn(field, type=2, norm="ortho")
    component = idctn(np.where(wavelength < CONVECTIVE_WAVELENGTH_MAX_KM, coefficients, 0.0), type=2, norm="ortho")
    return component * component


def stage_rows(experiment: str, stage: str, start: pd.Timestamp, end: pd.Timestamp) -> pd.DataFrame:
    paths = wrf_files(WRF_ROOT / f"aerosol{experiment}")
    by_time = {wrf_time(path): path for path in paths}
    selected = [path for path in paths if start.to_pydatetime() <= wrf_time(path) < end.to_pydatetime()]
    if not selected:
        raise RuntimeError(f"No d03 WRF files selected for {experiment} {stage}")
    psd_total: np.ndarray | None = None
    lat: np.ndarray | None = None
    lon: np.ndarray | None = None
    for path in selected:
        with Dataset(path) as ds:
            field = column_hydrometeor_mass(ds)
            if lat is None:
                lat = np.asarray(ds["XLAT"][0])
                lon = np.asarray(ds["XLONG"][0])
        current = convective_psd(field)
        psd_total = current if psd_total is None else psd_total + current

    with Dataset(by_time[end.to_pydatetime()]) as ds_end, Dataset(by_time[start.to_pydatetime()]) as ds_start:
        precipitation = (
            np.asarray(ds_end["RAINNC"][0]) + np.asarray(ds_end["RAINC"][0])
            - np.asarray(ds_start["RAINNC"][0]) - np.asarray(ds_start["RAINC"][0])
        )

    y0, y1, x0, x1 = CONV_BOXES[stage][experiment]
    core = np.zeros(psd_total.shape, dtype=bool)
    core[y0:y1, x0:x1] = True
    yy, xx = np.indices(psd_total.shape)
    return pd.DataFrame(
        {
            "stage": stage,
            "start_utc": start.isoformat(),
            "end_utc": end.isoformat(),
            "experiment": experiment,
            "y_index": yy.ravel(),
            "x_index": xx.ravel(),
            "latitude": lat.ravel(),
            "longitude": lon.ravel(),
            "convective_psd_kg2_m4": psd_total.ravel(),
            "stage_precipitation_mm": precipitation.ravel(),
            "is_representative_core": core.ravel(),
            "snapshot_count": len(selected),
            "transform": "2d_dct_type_ii_orthonormal",
            "grid_spacing_km": GRID_SPACING_KM,
            "convective_wavelength_max_km": CONVECTIVE_WAVELENGTH_MAX_KM,
        }
    )


if __name__ == "__main__":
    frames = []
    for stage, (start, end) in PAPER_WINDOWS.items():
        for experiment in EXPERIMENTS:
            print(f"Processing {stage}: {experiment}", flush=True)
            frames.append(stage_rows(experiment, stage, pd.Timestamp(start), pd.Timestamp(end)))
    output = write_csv(pd.concat(frames, ignore_index=True), "fig08_convective_psd.csv")
    print(output)
