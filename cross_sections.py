"""Prepare the ten representative WRF cases used in Figs. 12 and 13."""
from __future__ import annotations

import cross_section_engine as engine

from config import PROVINCE_SHP, WRF_ROOT


def manuscript_cases():
    """Load the five experiments at one development and one adjustment time."""
    cases = engine.load_cases(
        engine.CASE_CONFIGS_5X2,
        root_dir=str(WRF_ROOT),
        shp_path=str(PROVINCE_SHP),
        xlim=(111, 114),
        ylim=(21.5, 23),
        height_top_km=12.0,
        dz_m=250,
        env_rain_threshold=1.0,
        focus_main_core=False,
        vertical_w_scale=1.0,
        barb_skip_x=5,
        barb_skip_y=3,
        map_box_km=10.0,
        section_length_km=90.0,
        wind_layer_bottom_km=0.0,
        wind_layer_top_km=2.0,
        wind_quiver_skip=3,
        wind_barb_length=5.6,
    )
    return cases
