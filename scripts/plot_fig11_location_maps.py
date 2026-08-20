"""Render Figure 11 from the cached latest v3 case data."""
from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from common import FIGURE_DIR
from config import PROJECT_ROOT, PROVINCE_SHP


SOURCE = PROJECT_ROOT / "source_archive" / "Fig14_layout_refined_v3.py"
MANIFEST = PROJECT_ROOT / "data" / "processed" / "fig11_fig12_case_manifest.csv"


def load_source():
    spec = importlib.util.spec_from_file_location("latest_fig14_v3", SOURCE)
    if spec is None or spec.loader is None:
        raise ImportError(SOURCE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


if __name__ == "__main__":
    import numpy as np
    import pandas as pd

    if not MANIFEST.exists():
        raise FileNotFoundError(f"Run process_fig11_fig12_latest.py first: {MANIFEST}")
    module = load_source()
    cases = []
    for cache_file in pd.read_csv(MANIFEST).cache_file:
        with np.load(cache_file, allow_pickle=False) as cache:
            case = json.loads(str(cache["metadata_json"]))
            case.update({key: cache[key] for key in cache.files if key != "metadata_json"})
        cases.append(case)
    output = FIGURE_DIR / "fig11_location_maps.png"
    module.plot_location_maps_5groups_2periods_with_wind(
        cases, shp_path=str(PROVINCE_SHP), save_path=str(output), show=False,
        fig_dpi=600, suptitle=None,
    )
    print(output)
