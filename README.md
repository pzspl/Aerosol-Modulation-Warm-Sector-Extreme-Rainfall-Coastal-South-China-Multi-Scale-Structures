# Aerosol-MCS Reproducibility Package

This repository provides the computational workflow used to reproduce the
quantitative figures in an aerosol-sensitivity study of a mesoscale convective
system. It separates numerical processing from rendering: each maintained
figure has a `process_*.py` script that writes its complete pre-plot CSV data
and a `plot_*.py` script that reads only that CSV to create PNG and PDF output.

The package is designed for scientific review. Processing choices that affect
diagnostic values are named in code, included in CSV metadata where practical,
and summarized in [docs/methods.md](docs/methods.md). The historical notebook
exports are retained only for provenance and are not supported entry points.

## Repository layout

```text
.
|-- config.py                 portable data configuration and study constants
|-- common.py                  CSV, WRF-time, and output helpers
|-- diagnostics.py             archived diagnostic-array readers and budgets
|-- scripts/                   processing and independent plotting scripts
|-- data/
|   |-- raw/                   external inputs (not distributed)
|   |-- reference/             small versioned reference inputs
|   |-- processed/             generated CSV data used for plotting
|   `-- cache/                 regenerable Figure 11-12 array caches
|-- outputs/figures/           generated figures
|-- docs/                      methods, figure map, and known limitations
`-- source_archive/            non-runnable historical Python snapshots
```

## Software environment

Use Python 3.11 or later and install the dependencies listed in
`requirements.txt`. WRF-based processing additionally requires `wrf-python`
and a compatible NetCDF installation.

```powershell
conda activate akshare
python -m pip install -r requirements.txt
python -m pip install wrf-python
```

`wrf-python` is required for the direct WRF readers, including Figures 3, 6,
8, 11, and 12. CSV-only plotting scripts do not require access to WRF output.

## Data configuration

Large WRF files, diagnostic arrays, observations, and boundary shapefiles are
not redistributed. By default, the package looks under `data/raw/`. Set the
following optional environment variables to point at a local data mirror:

| Variable | Expected content | Default |
| --- | --- | --- |
| `AEROSOL_MCS_WRF_ROOT` | Experiment folders `aerosolMIN` through `aerosolMAX` | `data/raw/wrfout` |
| `AEROSOL_MCS_NPY_ROOT` | Archived diagnostic `.npy` files | `data/raw/diagnostics` |
| `AEROSOL_MCS_OBS_RAIN_FILE` | Station precipitation text input | `data/raw/observations/rain.txt` |
| `AEROSOL_MCS_OBS_SURFACE_ROOT` | Hourly surface-station files | `data/raw/observations/surface` |
| `AEROSOL_MCS_PROVINCE_SHP` | Provincial boundary shapefile | `data/raw/boundaries/province.shp` |

For example:

```powershell
$env:AEROSOL_MCS_WRF_ROOT = 'D:\research-data\wrfout'
$env:AEROSOL_MCS_NPY_ROOT = 'D:\research-data\diagnostics'
```

No maintained script writes to an input location.

## Reproduction workflow

Run the processor before its paired plotter. For example:

```powershell
python scripts/process_fig05_system_rain_budget.py
python scripts/plot_fig05_system_rain_budget.py
```

The processor writes `data/processed/<figure>.csv`; the plotter writes
`outputs/figures/<figure>.png` and `.pdf`. This separation lets reviewers
inspect numerical inputs independently from plotting choices.

Figure 2 uses archived 20-minute rain maps when available, then adds the
separately labelled station series. Figure 7 uses the versioned input table in
`data/reference/`. Figures 11 and 12 share one WRF-processing step that
creates compact caches and long-form CSV files before either figure is drawn.
Supplementary Figure 5 uses the deterministic score-based MCE tracker in
`tracking.py`.

## Audit conventions

- CSV files use UTF-8 with BOM, ISO 8601 UTC timestamps, and physical units in
  column names where applicable.
- Archived budget arrays are 20-minute increments. Budget scripts multiply
  them by 3 to report `kg m-2 h-1`.
- Baseline-relative budget CSVs retain both the experiment value and the MIN
  baseline value.
- Figure 6 records FFT radial-band bounds, endpoint treatment, and its
  post-reconstruction amplitude floor in each generated row.
- Figure 2 records `observation_adjustment_factor = 1.0` in each generated row;
  the station curve is not multiplied by an empirical adjustment factor.

Rain-budget closure can be audited from the generated Figure 5 and Figure 9
time-series CSV files without the original WRF files:

```powershell
python scripts/check_rain_budget_closure.py
python scripts/plot_rain_budget_closure.py
```

The audit writes signed residuals, magnitude-normalized errors, and
trend/magnitude agreement statistics to
`data/processed/rain_budget_closure_*.csv`. The plotting command writes
study-area and representative-core closure-audit figures to
`outputs/figures/rain_budget_closure_*.png` and `.pdf`.

See [docs/methods.md](docs/methods.md) for definitions and limitations, and
[docs/figure_inventory.md](docs/figure_inventory.md) for coverage by figure.

## Scope

Maintained workflows cover main Figures 1-12 and Supplementary Figures 5-7,
subject to availability of their stated inputs. Figure 13 and several
supplementary figures require original artwork, data, or a final rendering
contract that is not distributed with this repository. These limitations are
listed precisely in [docs/missing_code.md](docs/missing_code.md); no missing
workflow is silently approximated.
