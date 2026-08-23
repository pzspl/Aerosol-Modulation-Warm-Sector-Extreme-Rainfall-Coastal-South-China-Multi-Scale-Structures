# Aerosol–MCS 论文复现代码

本项目对应论文：

> Aerosol Modulation of Warm Sector Extreme Rainfall over Coastal South China
> in Its Multi-Scale Structures: Progressive Impact Chain Extension from
> Microphysics to Convective Organization

维护代码严格使用论文中的 Fig. 1–14 和 Fig. S1–S12 编号、时间窗口、尺度阈值、
MCE 定义及预算公式。`source_archive/` 中的文件仅保留历史来源，不是论文复现入口。

## 项目结构

```text
.
|-- config.py                  论文实验、时间、空间和阈值的唯一配置
|-- common.py                  WRF 文件和图件输出公共函数
|-- scale_separation.py        柱积分水凝物和二维 DCT 尺度分离
|-- tracking.py                中尺度对流单体识别和跟踪
|-- mce_analysis.py            Fig. 7 和 Fig. S2 的 MCE 数据准备
|-- diagnostics.py             Figs. 8–11 和 Fig. S8 的质量预算
|-- cross_section_engine.py    Figs. 12–13 的十个代表个例和剖面绘制
|-- scripts/                   与论文图号一一对应的执行入口
|-- data/raw/                  WRF、观测、诊断数组和边界数据
|-- data/reference/            不可再生的小型原始参考输入
|-- outputs/figures/           PNG/PDF 图件输出
|-- docs/                      方法、图号映射和输入要求
`-- source_archive/            不参与复现流程的历史脚本
```

## 数据传递方式

所有维护入口均在内存中完成“读取原始数据 → 诊断计算 → 绘图”。项目不再生成、读取
或依赖 `data/processed/*.csv`。唯一保留的 CSV 是
`data/reference/system_microphysics_conversion_rates.csv`，它是 Fig. S10 的原始输入
表，不是中间文件。

## 软件环境

本地 Python 环境按项目约定使用：

```powershell
conda activate akshare
python -m pip install -r requirements.txt
```

需要 Python 3.11 或更高版本。直接读取 WRF 的图件需要 `wrf-python`、NetCDF 和
Cartopy 运行环境。

## 外部数据位置

默认输入位于 `data/raw/`，也可用环境变量覆盖：

| 环境变量 | 内容 | 默认位置 |
| --- | --- | --- |
| `AEROSOL_MCS_WRF_ROOT` | `aerosolMIN`–`aerosolMAX` 的 WRF 输出 | `data/raw/wrfout` |
| `AEROSOL_MCS_GEO_ROOT` | `geo_em.d01.nc`–`geo_em.d03.nc` | `data/raw/wps` |
| `AEROSOL_MCS_NPY_ROOT` | 论文质量预算和微物理诊断数组 | `data/raw/diagnostics` |
| `AEROSOL_MCS_OBS_RAIN_FILE` | 24 h 站点累积降水 | `data/raw/observations/rain.txt` |
| `AEROSOL_MCS_OBS_SURFACE_ROOT` | 逐小时地面站资料 | `data/raw/observations/surface` |
| `AEROSOL_MCS_PROVINCE_SHP` | 省界矢量数据 | `data/raw/boundaries/province.shp` |
| `AEROSOL_MCS_FIGURE14_ARTWORK` | 作者确认的 Fig. 14 概念图 | `data/raw/artwork/figure14_conceptual_model.png` |

## 论文关键定义

- 五组实验依次为 `MIN`、`025`、`AVE`、`075`、`MAX`。
- 主雨带发展阶段为 21:00 UTC 10 May–05:00 UTC 11 May；后期组织调整阶段为
  05:00–12:00 UTC 11 May。
- 二维 DCT 尺度为系统尺度 `λ > 150 km`、中尺度 `50 km ≤ λ ≤ 150 km`、
  对流尺度 `λ < 50 km`。
- MCE 候选区域由原始柱积分总水凝物 `≥ 1 kg m⁻²` 的八邻域连通区域确定；
  DCT 中尺度分量用于强度权重和跟踪。
- MCE 匹配分数为 `0.50 O + 0.30 exp[-d²/(2σ²)] + 0.20 Q`，其中
  `σ = 20 km`，仅保留 `d ≤ 40 km` 且 `O ≥ 0.05` 的候选配对。
- 雨水生成严格使用论文恒等式 `Rgen = Rwarm + Rcold`。
- Fig. S9 中 `S > 0` 为凝结区，`S < 0` 为蒸发区；`Nc` 在用空气密度把
  `kg⁻¹` 转换后以 `m⁻³` 绘制。

完整定义见 [docs/methods.md](docs/methods.md)，图号与脚本对应关系见
[docs/figure_inventory.md](docs/figure_inventory.md)，所需外部输入见
[docs/input_requirements.md](docs/input_requirements.md)。

## 图件入口

主文图入口为 `scripts/figure01_*.py` 至 `scripts/figure14_*.py`；补充图入口为
`scripts/supplement_figure_s01_*.py` 至 `scripts/supplement_figure_s12_*.py`。
每个入口只写 `outputs/figures/` 下与论文图号一致的 PNG/PDF，不写中间 CSV。

## 当前输出说明

本轮只修改代码、注释和文档，没有执行任何图件入口。`outputs/figures/` 中原有文件
因此仍是修改前的历史产物，不能据此判断新代码结果；需要作者后续按论文数据环境
自行运行相应入口后再替换。
