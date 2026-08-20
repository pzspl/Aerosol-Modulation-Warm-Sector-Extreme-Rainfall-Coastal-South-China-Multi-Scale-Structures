"""Identify intermediate-scale convective elements and export stage counts.

This ports the valid object filters from the legacy Figure-8 notebook: a 3
kg m-2 intermediate-scale threshold, a 100 km2 minimum object area, and a
5 mm snapshot-precipitation requirement.  The prior maintained script skipped
all three filters and therefore could not reproduce the published counts.
"""
from __future__ import annotations
import sys
from datetime import datetime, timedelta
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import numpy as np
import pandas as pd
from scipy import ndimage
from config import EXPERIMENTS, NPY_ROOT
from common import write_csv

STAGES = [("initiation", datetime(2022, 5, 10, 19), datetime(2022, 5, 10, 22)),
          ("development", datetime(2022, 5, 10, 22), datetime(2022, 5, 11, 1)),
          ("peak", datetime(2022, 5, 11, 1), datetime(2022, 5, 11, 4)),
          ("maintenance", datetime(2022, 5, 11, 4), datetime(2022, 5, 11, 8)),
          ("decay", datetime(2022, 5, 11, 8), datetime(2022, 5, 11, 12))]
RANGES = [("small", 100, 250), ("medium", 250, 500), ("large", 500, 10000), ("total", 100, 10000)]
Y0, Y1, X0, X1 = 20, 170, 130, 330
THRESHOLD_KG_M2 = 3.0
MIN_AREA_KM2 = 100
MIN_PEAK_RAIN_MM = 5.0
CONNECTIVITY = np.ones((3, 3), dtype=int)  # eight-neighbour grid connectivity

if __name__ == "__main__":
    rows = []
    for experiment in EXPERIMENTS:
        arr = np.load(NPY_ROOT / f"{experiment}.npy", mmap_mode="r")[:, 2, Y0:Y1, X0:X1]
        rain = np.load(NPY_ROOT / f"{experiment}rain.npy", mmap_mode="r")[:, Y0:Y1, X0:X1]
        times = [datetime(2022, 5, 10, 18) + timedelta(minutes=20 * i) for i in range(arr.shape[0])]
        counts = []
        for image, rainfall in zip(arr, rain):
            # Object selection is deliberately separated into intensity, area,
            # and rainfall criteria so each criterion is auditable in the CSV.
            labels, n = ndimage.label(image > THRESHOLD_KG_M2, structure=CONNECTIVITY)
            areas = []
            for label in range(1, n + 1):
                component = labels == label
                area = int(component.sum())
                if area >= MIN_AREA_KM2 and float(rainfall[component].max()) >= MIN_PEAK_RAIN_MM:
                    areas.append(area)
            counts.append(areas)
        for stage, start, end in STAGES:
            indices = [i for i, t in enumerate(times) if start <= t < end]
            for name, low, high in RANGES:
                values = [sum(low <= area < high for area in counts[i]) for i in indices]
                rows.append({"experiment": experiment, "stage": stage, "area_class": name,
                             "start_utc": start.isoformat(), "end_utc": end.isoformat(),
                             "mean_mce_count": float(np.mean(values)) if values else np.nan,
                             "snapshot_count": len(values),
                             "threshold_kg_m2": THRESHOLD_KG_M2,
                             "minimum_area_km2": MIN_AREA_KM2,
                             "minimum_peak_rain_mm": MIN_PEAK_RAIN_MM})
    output = write_csv(pd.DataFrame(rows), "fig04_mce_counts.csv")
    print(output)
