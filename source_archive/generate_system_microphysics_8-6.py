from __future__ import annotations

from pathlib import Path

import csv
import math

import matplotlib.pyplot as plt
import numpy as np


BASE_DIR = Path(r"<WRF_ROOT>")
SCRIPT_DIR = Path(__file__).resolve().parent
OUT_DIR = SCRIPT_DIR
CSV_PATH = SCRIPT_DIR / "system_microphysics_conversion_rates.csv"
CASES = ["MIN", "025", "AVE", "075", "MAX"]

FIGURE_WIDTH_CM = 16.0
FIGURE_HEIGHT_CM = 5.35 * 2.54
BAR_WIDTH = 0.21
GROUP_GAP_BAR_WIDTHS = 1.5

Y0, YN = 40, 40 + 110
X0, XN = 150, 150 + 175

PERIODS = {
    "Period 1\n21:00-05:00": (99, 123),
    "Period 2\n05:00-12:00": (123, 144),
}

PROCESS_GROUPS = {
    "Warm rain": [
        ("VCD+", "PRW_VCD_P3C", 1.0),
        ("VCD-", "PRW_VCD_N3C", -1.0),
        ("REV+", "PRV_REV_P3C", 1.0),
        ("REV-", "PRV_REV_N3C", -1.0),
        ("WAU", "PRR_WAU3C", 1.0),
        ("RCW", "PRR_RCW3C", 1.0),
    ],
    "Snow": [
        ("IAU", "PRS_IAU3C", 1.0),
        ("IDE-S", "PRS_IDE3C", 1.0),
        ("SDE+", "PRS_SDE_P3C", 1.0),
        ("SDE-", "PRS_SDE_N3C", -1.0),
        ("SCI", "PRS_SCI3C", 1.0),
        ("SCW-S", "PRS_SCW3C", 1.0),
        ("RCS-S", ("PRS_RCS_P3C", "PRS_RCS_N3C"), 1.0),
        ("SML", "PRR_SML3C", 1.0),
    ],
    "Graupel": [
        ("GDE+", "PRG_GDE_P3C", 1.0),
        ("GDE-", "PRG_GDE_N3C", -1.0),
        ("GCW", "PRG_GCW3C", 1.0),
        ("SCW-G", "PRG_SCW3C", 1.0),
        ("RCI-G", "PRG_RCI3C", 1.0),
        ("RCS-G", "PRG_RCS3C", 1.0),
        ("RCG", ("PRG_RCG_P3C", "PRG_RCG_N3C"), 1.0),
        ("GML", "PRR_GML3C", 1.0),
    ],
}

# Keep the CSV and recomputation scientifically complete, but limit the figure
# to processes that are discussed in the paper and visually distinguishable.
PLOT_PROCESS_LABELS = {
    "Warm rain": {"VCD+", "VCD-", "REV+", "WAU", "RCW"},
    "Snow": {"SDE+", "SDE-", "SCW-S", "RCS-S", "SML"},
    "Graupel": {"GCW", "SCW-G", "RCI-G", "RCS-G", "RCG", "GML"},
}


def wrfout_files(case: str) -> list[Path]:
    folder = BASE_DIR / f"aerosol{case}"
    files = sorted(folder.glob("wrfout_d03_2022*"))
    if not files:
        raise FileNotFoundError(f"No d03 wrfout files found for {case}: {folder}")
    return files


def decode_time(ds: xr.Dataset) -> str:
    value = ds["Times"].values[0]
    if isinstance(value, bytes):
        return value.decode("ascii")
    if getattr(value, "shape", None):
        return b"".join(value.astype("S1").tolist()).decode("ascii")
    return str(value)


def layer_mass(ds: xr.Dataset) -> np.ndarray:
    g = 9.81
    rd = 287.0
    cp = 1004.0

    p = (ds["P"].isel(Time=0) + ds["PB"].isel(Time=0)).values[:, Y0:YN, X0:XN]
    theta = ds["T"].isel(Time=0).values[:, Y0:YN, X0:XN] + 300.0
    qv = ds["QVAPOR"].isel(Time=0).values[:, Y0:YN, X0:XN]
    temp = theta * np.power(p / 100000.0, rd / cp)
    tv = temp * (1.0 + 0.61 * qv)
    rho = p / (rd * tv)

    z_stag = (
        ds["PH"].isel(Time=0).values[:, Y0:YN, X0:XN]
        + ds["PHB"].isel(Time=0).values[:, Y0:YN, X0:XN]
    ) / g
    dz = np.diff(z_stag, axis=0)
    return rho * dz


def process_increment(ds0: xr.Dataset, ds1: xr.Dataset, names: str | tuple[str, ...]) -> np.ndarray:
    if isinstance(names, str):
        names = (names,)
    out = None
    for name in names:
        if name not in ds0 or name not in ds1:
            continue
        inc = (
            ds1[name].isel(Time=0).values[:, Y0:YN, X0:XN]
            - ds0[name].isel(Time=0).values[:, Y0:YN, X0:XN]
        )
        out = inc if out is None else out + inc
    if out is None:
        shape = (ds0.sizes["bottom_top"], YN - Y0, XN - X0)
        out = np.zeros(shape, dtype=float)
    return out


def area_weight(ds: xr.Dataset) -> np.ndarray:
    if "MAPFAC_M" in ds:
        mf = ds["MAPFAC_M"].isel(Time=0).values[Y0:YN, X0:XN]
        return 1.0 / np.square(mf)
    return np.ones((YN - Y0, XN - X0), dtype=float)


def conversion_rate(ds0: xr.Dataset, ds1: xr.Dataset, names: str | tuple[str, ...], sign: float) -> float:
    t0 = np.datetime64(decode_time(ds0).replace("_", "T"))
    t1 = np.datetime64(decode_time(ds1).replace("_", "T"))
    hours = (t1 - t0) / np.timedelta64(1, "h")
    if hours <= 0:
        raise ValueError(f"Non-positive interval: {decode_time(ds0)} to {decode_time(ds1)}")

    mass = 0.5 * (layer_mass(ds0) + layer_mass(ds1))
    inc = process_increment(ds0, ds1, names) * sign
    column = np.nansum(inc * mass, axis=0) / float(hours)
    weight = area_weight(ds1)
    return float(np.nansum(column * weight) / np.nansum(weight))


def compute() -> tuple[dict, dict]:
    import xarray as xr

    files_by_case = {case: wrfout_files(case) for case in CASES}
    meta = {}
    values = {}

    for period_name, (start_idx, end_idx) in PERIODS.items():
        values[period_name] = {}
        meta[period_name] = {}
        for case in CASES:
            start_path = files_by_case[case][start_idx]
            end_path = files_by_case[case][end_idx]
            with xr.open_dataset(start_path, engine="netcdf4") as ds0, xr.open_dataset(
                end_path, engine="netcdf4"
            ) as ds1:
                meta[period_name][case] = (decode_time(ds0), decode_time(ds1))
                case_values = {}
                for group, processes in PROCESS_GROUPS.items():
                    for label, varnames, sign in processes:
                        case_values[(group, label)] = conversion_rate(ds0, ds1, varnames, sign)
                values[period_name][case] = case_values

    return values, meta


def write_csv(values: dict, meta: dict, out_path: Path) -> None:
    rows = []
    for period, cases in values.items():
        for case, process_values in cases.items():
            for (group, process), value in process_values.items():
                rows.append(
                    {
                        "period": period.replace("\n", " "),
                        "case": case,
                        "start_time": meta[period][case][0],
                        "end_time": meta[period][case][1],
                        "group": group,
                        "process": process,
                        "kg_m-2_h-1": f"{value:.8g}",
                        "delta_vs_MIN": f"{(value - cases['MIN'][(group, process)]):.8g}",
                    }
                )
    with out_path.open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_csv_values(csv_path: Path) -> dict:
    period_lookup = {period.replace("\n", " "): period for period in PERIODS}
    process_lookup = {
        (group, label)
        for group, processes in PROCESS_GROUPS.items()
        for label, _, _ in processes
    }
    values = {period: {case: {} for case in CASES} for period in PERIODS}

    with csv_path.open("r", newline="", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            period = period_lookup.get(row["period"], row["period"])
            case = row["case"]
            key = (row["group"], row["process"])
            if period not in values or case not in values[period] or key not in process_lookup:
                continue
            values[period][case][key] = float(row["kg_m-2_h-1"])

    missing = []
    for period in PERIODS:
        for case in CASES:
            for group, processes in PROCESS_GROUPS.items():
                for label, _, _ in processes:
                    key = (group, label)
                    if key not in values[period][case]:
                        missing.append(f"{period.replace(chr(10), ' ')} / {case} / {group} / {label}")
    if missing:
        preview = "\n".join(missing[:10])
        extra = "" if len(missing) <= 10 else f"\n... and {len(missing) - 10} more"
        raise ValueError(f"CSV is missing required values:\n{preview}{extra}")

    return values


def plot(values: dict, out_path: Path) -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "axes.unicode_minus": False,
            "font.size": 10,
            "axes.linewidth": 0.6,
        }
    )

    # Reference palette in MIN-to-MAX order.
    colors = {
        "MIN": "#f6e61f",
        "025": "#72d054",
        "AVE": "#23a684",
        "075": "#2b758e",
        "MAX": "#414187",
    }
    compare_cases = ["025", "AVE", "075", "MAX"]
    fig, axes = plt.subplots(
        nrows=len(PERIODS),
        ncols=len(PROCESS_GROUPS),
        figsize=(
            FIGURE_WIDTH_CM / 2.54,
            FIGURE_HEIGHT_CM / 2.54,
        ),
        dpi=300,
        constrained_layout=False,
    )

    for row, period in enumerate(PERIODS):
        for col, (group, processes) in enumerate(PROCESS_GROUPS.items()):
            ax = axes[row, col]
            panel_label = chr(ord("a") + row * len(PROCESS_GROUPS) + col)
            labels = [
                label
                for label, _, _ in processes
                if label in PLOT_PROCESS_LABELS[group]
            ]
            group_step = BAR_WIDTH * (
                len(compare_cases) + GROUP_GAP_BAR_WIDTHS
            )
            x = np.arange(len(labels), dtype=float) * group_step
            offsets = (
                np.arange(len(compare_cases)) - (len(compare_cases) - 1) / 2
            ) * BAR_WIDTH

            all_vals = []
            for idx, case in enumerate(compare_cases):
                vals = np.array(
                    [
                        values[period][case][(group, label)]
                        - values[period]["MIN"][(group, label)]
                        for label in labels
                    ]
                )
                all_vals.extend(vals.tolist())
                ax.bar(
                    x + offsets[idx],
                    vals,
                    width=BAR_WIDTH,
                    label=case if row == 0 and col == 0 else None,
                    color=colors[case],
                    edgecolor="black",
                    linewidth=0.25,
                )

            ymax = max(abs(v) for v in all_vals if math.isfinite(v))
            if ymax == 0:
                ymax = 1.0
            ax.set_ylim(-1.18 * ymax, 1.18 * ymax)
            ax.axhline(0, color="0.2", linewidth=0.55)
            ax.set_xticks(x)
            ax.set_xticklabels(labels, rotation=45, ha="right", rotation_mode="anchor")
            ax.tick_params(length=2.4, width=0.5, pad=1.5)
            ax.grid(axis="y", color="0.88", linewidth=0.45)
            ax.set_title(f"{period}  {group}", fontsize=10, pad=1.5)
            ax.text(
                0.02,
                0.96,
                f"({panel_label})",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=10,
                fontweight="bold",
            )
            if col == 0:
                ax.set_ylabel("Delta rate\n(kg m$^{-2}$ h$^{-1}$)")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.subplots_adjust(left=0.09, right=0.995, bottom=0.19, top=0.86, hspace=0.66, wspace=0.28)
    fig.legend(
        handles,
        labels,
        ncol=4,
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.015),
        handlelength=1.2,
        columnspacing=1.2,
        fontsize=10,
    )
    # Do not use bbox_inches="tight": it changes the exported physical width.
    fig.savefig(out_path, dpi=600)


def main() -> None:
    values = read_csv_values(CSV_PATH)
    png_path = OUT_DIR / "system_microphysics_conversion_rates.png"
    plot(values, png_path)

    print(f"Read: {CSV_PATH}")
    print(f"Wrote: {png_path}")


if __name__ == "__main__":
    main()
