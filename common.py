"""Small shared helpers used by process and plot scripts."""
from __future__ import annotations

import re
from datetime import datetime, timedelta
from pathlib import Path
from typing import Iterable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from config import FIGURE_DIR, PROCESSED_DIR


def wrf_files(folder: Path, domain: str = "d03") -> list[Path]:
    """Return WRF files in timestamp order, without relying on directory order."""
    pattern = re.compile(rf"wrfout_{domain}_\d{{4}}-\d{{2}}-\d{{2}}_\d{{2}}_\d{{2}}_\d{{2}}$")

    def key(path: Path) -> datetime:
        return wrf_time(path)

    return sorted((p for p in folder.iterdir() if p.is_file() and pattern.match(p.name)), key=key)


def wrf_time(path: Path) -> datetime:
    match = re.search(r"_(\d{4}-\d{2}-\d{2}_\d{2}_\d{2}_\d{2})$", path.name)
    if not match:
        raise ValueError(f"Cannot parse WRF timestamp: {path.name}")
    return datetime.strptime(match.group(1), "%Y-%m-%d_%H_%M_%S")


def time_grid(start: datetime, count: int, minutes: int = 20) -> list[datetime]:
    return [start + timedelta(minutes=minutes * i) for i in range(count)]


def write_csv(frame: pd.DataFrame, name: str) -> Path:
    """Write a reproducible, Excel-friendly CSV below ``data/processed``."""
    out = PROCESSED_DIR / name
    out.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(out, index=False, encoding="utf-8-sig")
    return out


def read_csv(name: str) -> pd.DataFrame:
    """Read a generated plot-data CSV without reaching back to raw inputs."""
    # Long map CSVs mix model grid indices with observation NaNs; disabling
    # chunked dtype inference prevents pandas from silently coercing a column
    # differently between chunks.
    return pd.read_csv(PROCESSED_DIR / name, low_memory=False)


def save_figure(fig: plt.Figure, stem: str, dpi: int = 300) -> tuple[Path, Path]:
    """Save each regenerated figure in portable raster and vector formats."""
    FIGURE_DIR.mkdir(parents=True, exist_ok=True)
    png = FIGURE_DIR / f"{stem}.png"
    pdf = FIGURE_DIR / f"{stem}.pdf"
    fig.savefig(png, dpi=dpi, bbox_inches="tight", facecolor="white")
    fig.savefig(pdf, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return png, pdf
