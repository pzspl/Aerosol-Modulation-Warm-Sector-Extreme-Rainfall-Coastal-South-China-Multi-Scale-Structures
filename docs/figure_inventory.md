# 论文图号与代码入口

| 论文图号 | 内容 | 维护入口 |
| --- | --- | --- |
| Fig. 1 | 三重嵌套区域和地形 | `scripts/figure01_domains_and_terrain.py` |
| Fig. 2 | 五组 NWFA 初始场/通量与垂直廓线 | `scripts/figure02_aerosol_initial_fields.py` |
| Fig. 3 | 24 h 模拟与观测累积降水 | `scripts/figure03_accumulated_precipitation.py` |
| Fig. 4 | 研究区平均降水率 | `scripts/figure04_rainfall_rate.py` |
| Fig. 5 | AVE 的二维 DCT 尺度分离示例 | `scripts/figure05_dct_scale_separation.py` |
| Fig. 6 | 三个尺度的谱功率时间序列 | `scripts/figure06_spectral_power.py` |
| Fig. 7 | 五阶段 MCE 数量与面积分类 | `scripts/figure07_mce_counts.py` |
| Fig. 8 | 研究区雨水质量预算 | `scripts/figure08_study_area_rain_budget.py` |
| Fig. 9 | 研究区冷雨源预算 | `scripts/figure09_study_area_cold_rain_budget.py` |
| Fig. 10 | 代表对流核心雨水预算 | `scripts/figure10_core_rain_budget.py` |
| Fig. 11 | 代表对流核心冷雨源预算 | `scripts/figure11_core_cold_rain_budget.py` |
| Fig. 12 | 核心位置与 0–2 km 风场 | `scripts/figure12_core_locations_and_winds.py` |
| Fig. 13 | 热动力–水凝物–环流剖面 | `scripts/figure13_cross_sections.py` |
| Fig. 14 | 概念模型 | `scripts/figure14_conceptual_model.py` |
| Fig. S1 | 850/925 hPa 背景场 | `scripts/supplement_figure_s01_background_fields.py` |
| Fig. S2 | MCE 质心轨迹 | `scripts/supplement_figure_s02_mce_tracks.py` |
| Fig. S3 | MIN 组合反射率演变 | `scripts/supplement_figure_s03_min_reflectivity.py` |
| Fig. S4 | 025 组合反射率演变 | `scripts/supplement_figure_s04_025_reflectivity.py` |
| Fig. S5 | AVE 组合反射率演变 | `scripts/supplement_figure_s05_ave_reflectivity.py` |
| Fig. S6 | 075 组合反射率演变 | `scripts/supplement_figure_s06_075_reflectivity.py` |
| Fig. S7 | MAX 组合反射率演变 | `scripts/supplement_figure_s07_max_reflectivity.py` |
| Fig. S8 | 雨水预算闭合 | `scripts/supplement_figure_s08_budget_closure.py` |
| Fig. S9 | 凝结/蒸发区云微物理统计 | `scripts/supplement_figure_s09_cloud_microphysics.py` |
| Fig. S10 | 微物理过程转换率 | `scripts/supplement_figure_s10_process_rates.py` |
| Fig. S11 | 对流尺度功率和核心框 | `scripts/supplement_figure_s11_convective_psd.py` |
| Fig. S12 | 浮力分量差异 | `scripts/supplement_figure_s12_buoyancy.py` |

上述入口均直接读取原始/参考输入并绘图，不经过中间 CSV。历史脚本不属于此表。
