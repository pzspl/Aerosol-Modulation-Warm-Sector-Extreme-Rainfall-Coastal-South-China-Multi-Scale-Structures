"""Reproduce Fig. 12: cross-section locations and 0-2 km wind fields."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cross_section_engine as engine
from config import FIGURE_DIR, PROVINCE_SHP
from cross_sections import manuscript_cases


if __name__ == "__main__":
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    engine.plot_location_maps_5groups_2periods_with_wind(
        manuscript_cases(),
        shp_path=str(PROVINCE_SHP),
        save_path=str(FIGURE_DIR / "figure12_core_locations_and_winds.png"),
        show=False,
        fig_dpi=600,
        suptitle=None,
    )
