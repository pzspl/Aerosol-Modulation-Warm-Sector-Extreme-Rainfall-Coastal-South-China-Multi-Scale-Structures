"""Plot the time-resolved rain-budget closure audit from generated CSV data."""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pandas as pd

from common import read_csv, save_figure
from config import COLORS, EXPERIMENTS


EXPERIMENT_COLORS = dict(zip(EXPERIMENTS, COLORS))
DEVELOPMENT_START = pd.Timestamp("2022-05-10T21:00:00")
ADJUSTMENT_START = pd.Timestamp("2022-05-11T05:00:00")
AUDIT_END = pd.Timestamp("2022-05-11T12:00:00")
SYSTEM_WIDTH_CM = 15.5
SYSTEM_HEIGHT_CM = 18.5
SYSTEM_FONT_SIZE = 9
SYSTEM_TITLE_SIZE = 10
SYSTEM_LINE_WIDTH = 1.8


def _prepare() -> pd.DataFrame:
    data = read_csv("rain_budget_closure_timeseries.csv")
    data["time_utc"] = pd.to_datetime(data["time_utc"], format="mixed")
    return data[(data["time_utc"] >= DEVELOPMENT_START) & (data["time_utc"] < AUDIT_END)].copy()


def _format_time_axis(ax: plt.Axes, *, show_labels: bool) -> None:
    ax.set_xlim(DEVELOPMENT_START, AUDIT_END)
    ax.xaxis.set_major_locator(mdates.HourLocator(interval=4))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %H"))
    ax.tick_params(
        axis="both",
        labelsize=SYSTEM_FONT_SIZE,
        labelcolor="black",
        color="black",
    )
    ax.tick_params(axis="x", labelrotation=30, labelbottom=show_labels)
    ax.grid(axis="y", color="#d9d9d9", linewidth=0.55, alpha=0.8)


def _stage_guides(ax: plt.Axes) -> None:
    ax.axvspan(DEVELOPMENT_START, ADJUSTMENT_START, color="#d95f02", alpha=0.045, linewidth=0)
    ax.axvspan(ADJUSTMENT_START, AUDIT_END, color="#1b9e77", alpha=0.045, linewidth=0)
    ax.axvline(ADJUSTMENT_START, color="#777777", linewidth=SYSTEM_LINE_WIDTH, linestyle=":")


def plot_system_closure(data: pd.DataFrame) -> plt.Figure:
    system = data[
        (data["source_budget"] == "fig05_system_rain_budget_timeseries")
        & (data["scope"] == "study_area")
    ]
    fig, axes = plt.subplots(
        len(EXPERIMENTS),
        3,
        figsize=(SYSTEM_WIDTH_CM / 2.54, SYSTEM_HEIGHT_CM / 2.54),
        dpi=300,
        sharex=True,
        sharey="col",
        gridspec_kw={"width_ratios": (1.18, 1.0, 1.0), "hspace": 0.10, "wspace": 0.32},
    )

    for row, experiment in enumerate(EXPERIMENTS):
        frame = system[system["experiment"] == experiment].sort_values("time_utc")
        color = EXPERIMENT_COLORS[experiment]
        time = frame["time_utc"]

        axes[row, 0].plot(
            time,
            frame["surface_precipitation_kg_m2_h"],
            color="#202020",
            linewidth=SYSTEM_LINE_WIDTH,
            label="Precipitation",
        )
        axes[row, 0].plot(
            time,
            frame["budget_sum_kg_m2_h"],
            color=color,
            linewidth=SYSTEM_LINE_WIDTH,
            linestyle="--",
            label="Budget sum",
        )
        axes[row, 0].set_ylabel(
            f"{experiment}\nkg m$^{{-2}}$ h$^{{-1}}$",
            color="black",
            fontsize=SYSTEM_FONT_SIZE,
        )

        residual = frame["closure_residual_kg_m2_h"]
        axes[row, 1].axhline(0, color="#444444", linewidth=SYSTEM_LINE_WIDTH)
        axes[row, 1].plot(time, residual, color=color, linewidth=SYSTEM_LINE_WIDTH)
        axes[row, 1].fill_between(time, 0, residual, color=color, alpha=0.20, linewidth=0)

        normalized = frame["normalized_closure_error"]
        axes[row, 2].plot(time, normalized, color=color, linewidth=SYSTEM_LINE_WIDTH)
        axes[row, 2].fill_between(time, 0, normalized, color=color, alpha=0.15, linewidth=0)
        axes[row, 2].axhline(
            float(normalized.mean()),
            color="#444444",
            linewidth=SYSTEM_LINE_WIDTH,
            linestyle=":",
        )
        axes[row, 2].text(
            0.98,
            0.90,
            f"mean = {normalized.mean():.3f}",
            transform=axes[row, 2].transAxes,
            ha="right",
            va="top",
            fontsize=SYSTEM_FONT_SIZE,
            color="black",
        )

        for col in range(3):
            _stage_guides(axes[row, col])
            _format_time_axis(axes[row, col], show_labels=row == len(EXPERIMENTS) - 1)

    axes[0, 0].set_title(
        "Precipitation vs. budget sum", fontsize=SYSTEM_TITLE_SIZE, color="black", pad=30
    )
    axes[0, 1].set_title("Closure residual", fontsize=SYSTEM_TITLE_SIZE, color="black", pad=30)
    axes[0, 2].set_title(
        "Normalized error ($E_{norm}$)", fontsize=SYSTEM_TITLE_SIZE, color="black", pad=30
    )
    axes[0, 0].legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.01),
        ncol=2,
        fontsize=SYSTEM_FONT_SIZE,
        labelcolor="black",
        frameon=False,
        handlelength=1.4,
        handletextpad=0.4,
        columnspacing=0.8,
        borderaxespad=0,
    )
    axes[2, 1].set_ylabel(
        "Residual (kg m$^{-2}$ h$^{-1}$)",
        fontsize=SYSTEM_FONT_SIZE,
        color="black",
        labelpad=2,
    )
    for ax in axes[-1, :]:
        ax.set_xlabel("Time (UTC)", fontsize=SYSTEM_FONT_SIZE, color="black")
    fig.align_ylabels(axes[:, 0])
    fig.subplots_adjust(left=0.12, right=0.985, bottom=0.105, top=0.955, wspace=0.32, hspace=0.10)
    return fig


def plot_core_closure(data: pd.DataFrame) -> plt.Figure:
    core = data[data["source_budget"] == "fig09_convective_rain_budget_timeseries"]
    selections = (
        ("development_core", DEVELOPMENT_START, ADJUSTMENT_START, "Development core\nDevelopment stage"),
        ("adjustment_core", ADJUSTMENT_START, AUDIT_END, "Adjustment core\nAdjustment stage"),
    )
    fig, axes = plt.subplots(
        2,
        3,
        figsize=(18 / 2.54, 10.5 / 2.54),
        dpi=300,
        gridspec_kw={"width_ratios": (1.35, 1.0, 1.0), "hspace": 0.35, "wspace": 0.27},
    )
    fig.suptitle("Representative-core rain-budget closure audit", fontsize=11, y=0.995)

    for row, (scope, start, end, label) in enumerate(selections):
        scope_data = core[(core["scope"] == scope) & (core["time_utc"] >= start) & (core["time_utc"] < end)]
        for experiment in EXPERIMENTS:
            frame = scope_data[scope_data["experiment"] == experiment].sort_values("time_utc")
            color = EXPERIMENT_COLORS[experiment]
            time = frame["time_utc"]
            axes[row, 0].plot(time, frame["surface_precipitation_kg_m2_h"], color=color, linewidth=1.0)
            axes[row, 0].plot(time, frame["budget_sum_kg_m2_h"], color=color, linewidth=1.0, linestyle="--")
            axes[row, 1].plot(time, frame["closure_residual_kg_m2_h"], color=color, linewidth=1.0, label=experiment)
            axes[row, 2].plot(time, frame["normalized_closure_error"], color=color, linewidth=1.0)

        axes[row, 0].set_ylabel("kg m$^{-2}$ h$^{-1}$", fontsize=7.5)
        axes[row, 1].text(
            0.02,
            0.03,
            "kg m$^{-2}$ h$^{-1}$",
            transform=axes[row, 1].transAxes,
            ha="left",
            va="bottom",
            fontsize=6.2,
            color="#444444",
        )
        axes[row, 0].text(
            0.02,
            0.96,
            label,
            transform=axes[row, 0].transAxes,
            ha="left",
            va="top",
            fontsize=6.5,
            color="#222222",
            bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.82, "pad": 1.5},
            zorder=6,
        )
        axes[row, 1].axhline(0, color="#444444", linewidth=0.7)
        for col in range(3):
            axes[row, col].set_xlim(start, end)
            axes[row, col].xaxis.set_major_locator(mdates.HourLocator(interval=2))
            axes[row, col].xaxis.set_major_formatter(mdates.DateFormatter("%d %H:%M"))
            axes[row, col].tick_params(axis="x", labelrotation=30, labelsize=6.5)
            axes[row, col].tick_params(axis="y", labelsize=7)
            axes[row, col].grid(axis="y", color="#d9d9d9", linewidth=0.55, alpha=0.8)

    axes[0, 0].set_title("Precipitation and reconstructed sum", fontsize=8.5)
    axes[0, 1].set_title("Signed closure residual", fontsize=8.5)
    axes[0, 2].set_title("Magnitude-normalized error", fontsize=8.5)
    experiment_handles = [Line2D([0], [0], color=EXPERIMENT_COLORS[name], linewidth=1.4, label=name) for name in EXPERIMENTS]
    style_handles = [
        Line2D([0], [0], color="#333333", linewidth=1.3, label="Surface precipitation"),
        Line2D([0], [0], color="#333333", linewidth=1.3, linestyle="--", label="Reconstructed sum"),
    ]
    fig.legend(
        handles=style_handles,
        loc="upper left",
        bbox_to_anchor=(0.08, 0.91),
        fontsize=6.5,
        ncol=2,
        frameon=False,
    )
    fig.legend(
        handles=experiment_handles,
        loc="upper right",
        bbox_to_anchor=(0.96, 0.91),
        fontsize=6.5,
        ncol=5,
        frameon=False,
    )
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.14, top=0.79, wspace=0.31, hspace=0.47)
    return fig


if __name__ == "__main__":
    closure_data = _prepare()
    system_outputs = save_figure(plot_system_closure(closure_data), "rain_budget_closure_system")
    core_outputs = save_figure(plot_core_closure(closure_data), "rain_budget_closure_core")
    for output in (*system_outputs, *core_outputs):
        print(output)
