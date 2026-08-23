"""Reproduce Fig. S12: buoyancy-component differences relative to MIN."""
from __future__ import annotations
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.pyplot as plt
import numpy as np

from common import apply_manuscript_style, save_figure
from config import EXPERIMENTS, NPY_ROOT


INPUTS = {
    "development": ("100-120aerosol_B.npy", "100-120aerosol_z.npy"),
    "adjustment": ("120-144aerosol_B.npy", "120-144aerosol_z.npy"),
}
COMPONENTS = ("total", "temperature", "water vapor", "hydrometeor loading")


def component_differences(stage, below_5_km):
    buoyancy_name, height_name = INPUTS[stage]
    buoyancy = np.load(NPY_ROOT / buoyancy_name, mmap_mode="r")
    height = np.load(NPY_ROOT / height_name, mmap_mode="r")
    vertical_mask = height < 5000 if below_5_km else height >= 5000
    values = np.nanmean(np.where(vertical_mask[:, :, None], buoyancy, np.nan), axis=(1, 3, 4, 5))
    return values - values[0]


if __name__ == "__main__":
    apply_manuscript_style()
    cases = EXPERIMENTS[1:]
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.2), sharey="row")
    for row, below in enumerate((True, False)):
        for column, stage in enumerate(("development", "adjustment")):
            axis = axes[row, column]
            values = component_differences(stage, below)
            x = np.arange(len(cases))
            width = 0.22
            for component in range(1, 4):
                axis.bar(x + (component - 2) * width, values[1:, component], width=width,
                         label=COMPONENTS[component])
            axis.plot(x, values[1:, 0], color="black", marker="o", label="total")
            axis.axhline(0, color="black", linewidth=0.6)
            axis.set_xticks(x, cases)
            axis.set_title(stage.capitalize())
            if column == 0:
                axis.set_ylabel(("Below 5 km\n" if below else "Above 5 km\n") + "Buoyancy difference (m s$^{-2}$)")
    axes[0, 1].legend(frameon=False, fontsize=7)
    save_figure(fig, "supplement_figure_s12_buoyancy")
