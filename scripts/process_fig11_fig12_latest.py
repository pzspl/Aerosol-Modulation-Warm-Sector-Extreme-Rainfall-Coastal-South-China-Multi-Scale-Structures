"""Cache the latest 8-5 Figure 11/12 case data and export plotting CSVs.

The supplied v3 script computes both products from the same ten WRF cases.
This adapter runs that data-loading stage once, writes compact per-case NPZ
caches for plotting, and also exports long-form CSVs so the exact pre-plot
fields are inspectable and reproducible.
"""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd

from common import write_csv
from config import FIGURE_DIR, PROJECT_ROOT, PROVINCE_SHP, WRF_ROOT


SOURCE = PROJECT_ROOT / "source_archive" / "Fig14_layout_refined_v3.py"
CACHE_DIR = PROJECT_ROOT / "data" / "cache" / "fig11_fig12"
ARRAY_KEYS = (
    "X", "Z", "x_km", "z_km", "theta_plot", "qr_plot", "ice_plot", "tc_plot",
    "u_plot", "w_plot", "ter_cross_km", "lons_np", "lats_np", "mdbz_np",
    "lons_sub", "lats_sub", "windspd_sub", "u_sub", "v_sub",
)


def source_module():
    spec = importlib.util.spec_from_file_location("latest_fig14_v3", SOURCE)
    if spec is None or spec.loader is None:
        raise ImportError(f"Cannot load latest Figure 11/12 source: {SOURCE}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def json_value(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


def case_metadata(case: dict) -> dict:
    return {key: json_value(value) for key, value in case.items() if key not in ARRAY_KEYS}


def location_rows(case: dict) -> list[dict]:
    rows: list[dict] = []
    base = {"case": case["label"], "group": case.get("group", ""), "period": case.get("period", "")}
    for product, lon_key, lat_key, value_key in (
        ("composite_reflectivity", "lons_np", "lats_np", "mdbz_np"),
        ("wind_speed_0_2km", "lons_sub", "lats_sub", "windspd_sub"),
        ("wind_u_0_2km", "lons_sub", "lats_sub", "u_sub"),
        ("wind_v_0_2km", "lons_sub", "lats_sub", "v_sub"),
    ):
        lon = np.asarray(case[lon_key]).ravel()
        lat = np.asarray(case[lat_key]).ravel()
        values = np.asarray(case[value_key]).ravel()
        rows.extend(
            {**base, "product": product, "row_index": int(index),
             "longitude": float(x), "latitude": float(y), "value": float(value)}
            for index, (x, y, value) in enumerate(zip(lon, lat, values))
        )
    return rows


def section_rows(case: dict) -> list[dict]:
    shape = np.asarray(case["X"]).shape
    x = np.asarray(case["X"]).ravel()
    z = np.asarray(case["Z"]).ravel()
    terrain = np.tile(np.asarray(case["ter_cross_km"]), (shape[0], 1)).ravel()
    fields = {key: np.asarray(case[key]).ravel() for key in
              ("theta_plot", "qr_plot", "ice_plot", "tc_plot", "u_plot", "w_plot")}
    base = {"case": case["label"], "group": case.get("group", ""), "period": case.get("period", "")}
    rows = []
    for index in range(x.size):
        row = {**base, "row_index": int(index), "distance_km": float(x[index]),
               "height_km": float(z[index]), "terrain_km": float(terrain[index])}
        row.update({key: float(values[index]) for key, values in fields.items()})
        rows.append(row)
    return rows


def cache_case(case: dict, cache_path: Path) -> None:
    metadata = case_metadata(case)
    np.savez_compressed(
        cache_path,
        **{key: np.asarray(case[key]) for key in ARRAY_KEYS},
        metadata_json=np.array(json.dumps(metadata, ensure_ascii=False)),
    )


def cached_case(cache_path: Path) -> dict:
    with np.load(cache_path, allow_pickle=False) as cache:
        case = json.loads(str(cache["metadata_json"]))
        case.update({key: cache[key] for key in ARRAY_KEYS})
    return case


if __name__ == "__main__":
    if not SOURCE.exists():
        raise FileNotFoundError(SOURCE)
    module = source_module()
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    loader_settings = {
        "root_dir": str(WRF_ROOT),
        "shp_path": str(PROVINCE_SHP),
        "xlim": (111, 114),
        "ylim": (21.5, 23),
        "height_top_km": 12.0,
        "dz_m": 250,
        "env_rain_threshold": 1.0,
        "focus_main_core": False,
        "vertical_w_scale": 1.0,
        "barb_skip_x": 5,
        "barb_skip_y": 3,
        "map_box_km": 10.0,
        "section_length_km": 90.0,
        "wind_layer_bottom_km": 0.0,
        "wind_layer_top_km": 2.0,
        "wind_quiver_skip": 3,
        "wind_barb_length": 5.6,
    }
    cases = []
    for index, config in enumerate(module.CASE_CONFIGS_5X2, start=1):
        cache_path = CACHE_DIR / f"{config['label'].replace('-', '_')}.npz"
        if cache_path.exists():
            print(f"[{index}/10] Reusing {config['label']}", flush=True)
            cases.append(cached_case(cache_path))
            continue
        print(f"[{index}/10] Loading {config['label']}", flush=True)
        case = module.load_cases([config], **loader_settings)[0]
        cache_case(case, cache_path)
        print(f"[{index}/10] Cached {cache_path.name}", flush=True)
        cases.append(case)
    manifest_rows = []
    map_rows: list[dict] = []
    cross_rows: list[dict] = []
    for case in cases:
        cache_path = CACHE_DIR / f"{case['label'].replace('-', '_')}.npz"
        manifest_rows.append({"case": case["label"], "group": case.get("group", ""),
                              "period": case.get("period", ""), "aerosol": case["aerosol"],
                              "time_str": case["time_str"],
                              "cache_file": f"data/cache/fig11_fig12/{cache_path.name}",
                              "source_script": "source_archive/Fig14_layout_refined_v3.py"})
        map_rows.extend(location_rows(case))
        cross_rows.extend(section_rows(case))

    write_csv(pd.DataFrame(manifest_rows), "fig11_fig12_case_manifest.csv")
    write_csv(pd.DataFrame(map_rows), "fig11_location_maps.csv")
    write_csv(pd.DataFrame(cross_rows), "fig12_cross_sections.csv")
    print(f"Cached {len(cases)} cases in {CACHE_DIR}")
