"""Shared file, time, plotting, and map helpers for manuscript figures."""
from __future__ import annotations

import re
from datetime import datetime
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from config import FIGURE_DIR


def wrf_time(path: Path) -> datetime:
    """Parse the UTC timestamp in a standard WRF output filename."""
    match = re.search(r"_(\d{4}-\d{2}-\d{2}_\d{2}_\d{2}_\d{2})$", path.name)
    if not match:
        raise ValueError(f"Cannot parse WRF timestamp: {path.name}")
    return datetime.strptime(match.group(1), "%Y-%m-%d_%H_%M_%S")


def wrf_files(folder: Path, domain: str = "d03") -> list[Path]:
    """Return WRF files for a domain in timestamp order."""
    pattern = re.compile(
        rf"wrfout_{domain}_\d{{4}}-\d{{2}}-\d{{2}}_\d{{2}}_\d{{2}}_\d{{2}}$"
    )
    return sorted(
        (path for path in folder.iterdir() if path.is_file() and pattern.match(path.name)),
        key=wrf_time,
    )


def select_wrf_file(
    paths: Iterable[Path], target: datetime, *, tolerance_minutes: float = 1.0
) -> Path:
    """Select the file nearest a requested UTC time within a stated tolerance."""
    candidates = list(paths)
    if not candidates:
        raise FileNotFoundError(f"No WRF files are available for {target:%Y-%m-%d %H:%M UTC}")
    selected = min(candidates, key=lambda path: abs(wrf_time(path) - target))
    offset = abs((wrf_time(selected) - target).total_seconds()) / 60.0
    if offset > tolerance_minutes:
        raise FileNotFoundError(
            f"No WRF output within {tolerance_minutes:g} min of {target}; "
            f"nearest is {wrf_time(selected)}"
        )
    return selected


def save_figure(fig: plt.Figure, stem: str, dpi: int = 300) -> tuple[Path, Path]:
    """Save a manuscript figure as PNG and PDF with the same paper stem."""
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    png = FIGURE_DIR / f"{stem}.png"
    pdf = FIGURE_DIR / f"{stem}.pdf"
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png, pdf


def apply_manuscript_style() -> None:
    """Apply the restrained sans-serif style used in the submitted figures."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "DejaVu Sans"],
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "font.size": 9,
        }
    )
