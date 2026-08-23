"""Reproduce Fig. 13: thermodynamic-hydrometeor-circulation cross sections."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import cross_section_engine as engine
from config import FIGURE_DIR
from cross_sections import manuscript_cases


if __name__ == "__main__":
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    engine.plot_cross_sections_5groups_2periods(
        manuscript_cases(),
        save_path=str(FIGURE_DIR / "figure13_cross_sections.png"),
        show=False,
        fig_dpi=600,
        suptitle=None,
    )
