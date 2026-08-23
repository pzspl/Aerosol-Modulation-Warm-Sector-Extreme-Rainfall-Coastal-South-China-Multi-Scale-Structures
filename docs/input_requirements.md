# 外部输入要求

维护代码不把缺失输入替换为推测值。以下文件必须由论文数据归档或作者的数据镜像提供。

## WRF 和 WPS

- `data/raw/wps/geo_em.d01.nc`、`geo_em.d02.nc`、`geo_em.d03.nc`：Fig. 1。
- `data/raw/wrfout/aerosol{MIN,025,AVE,075,MAX}/wrfout_d02_*`：Figs. 2–3。
- 同一实验目录的 `wrfout_d03_*`：Figs. 4–7、12–13 和 Figs. S1–S7、S11。
- WRF 输出必须包含论文使用的 `QNWFA2D`、`QNWFA`、五类水凝物、压力、
  累积降水、三维风场、温度/水汽和组合反射率诊断。

## 观测与边界

- `data/raw/observations/rain.txt`：Fig. 3 的站点 24 h 累积降水。
- `data/raw/observations/surface/METEO_SURF_2022*.dat`：Fig. 4 的逐小时站点降水。
- `data/raw/boundaries/province.shp` 及其配套文件：地图省界。
- 所有地图边界数据应在论文或图注中给出来源和许可说明。

## 质量预算诊断数组

`config.py` 中的 `SYSTEM_DIAGNOSTIC_FILES` 和 `CORE_DIAGNOSTIC_PREFIXES` 定义
Figs. 8–11、Fig. S8 所需数组。数组维度必须为 experiment × time × channel，
channel 顺序必须与 `diagnostics.paper_terms` 一致。

Fig. S9 需要 condensation 和 evaporation 两套：

- `aerosol_Dm_*.npy`：平均云滴直径，输入单位 m；
- `aerosol_sw_*.npy`：相对过饱和度，输入为无量纲；
- `aerosol_Nw_*.npy`：云滴数混合比，单位 kg⁻¹；
- `aerosol_rho_*.npy`：同一采样点空气密度，单位 kg m⁻³。

Fig. S12 使用 `100-120aerosol_B.npy`、`120-144aerosol_B.npy` 及对应高度数组。

## 参考表与作者图件

- `data/reference/system_microphysics_conversion_rates.csv` 是 Fig. S10 的版本化
  原始输入；它必须与论文数字来自同一冻结版本。
- Fig. 14 需要作者确认的概念图源文件，由环境变量
  `AEROSOL_MCS_FIGURE14_ARTWORK` 指定。

## 不参与维护流程的内容

`source_archive/` 只用于追溯早期 notebook。维护代码不导入其中的脚本，也不将
其中的 FFT、旧阈值、绝对路径或旧图号视为论文方法。
