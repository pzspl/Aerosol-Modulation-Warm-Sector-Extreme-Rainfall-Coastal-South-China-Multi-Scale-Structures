# 论文方法与代码定义

本文档是维护代码的定义依据。历史脚本中的 FFT、3 kg m⁻² 阈值、100 km²
最小面积、5 mm 降水筛选和观测 1.1 倍调整均不属于论文方法，维护入口不使用这些设置。

## 1. 模式与实验

论文使用 WRF v4.3.3 的 9、3 和 1 km 三重双向嵌套，57 层，模式顶 50 hPa。
五组实验 `MIN`、`025`、`AVE`、`075`、`MAX` 仅改变 Thompson aerosol-aware
方案的 water-friendly aerosol 输入；气象初始场、气象边界场和其他物理配置相同。
积分时段为 12:00 UTC 9 May–12:00 UTC 11 May 2022。

Fig. 2 使用 `QNWFA2D` 表示最低模式层的 NWFA 数通量，使用 `QNWFA` 表示数混合比。
图轴分别为 `10^6 kg⁻¹ s⁻¹` 和 `10^6 kg⁻¹`。

## 2. 柱积分总水凝物

总水凝物包括 cloud water、rain、ice、snow 和 graupel。代码在压力坐标中使用
梯形积分：

```text
Htot = -(1/g) integral(qc + qr + qi + qs + qg) dp
```

其中 `g = 9.81 m s⁻²`，顶部在 `P_TOP` 处取零水凝物混合比。代码不使用历史
FFT 脚本中把首末模式层强制清零的处理。

## 3. 二维 DCT 尺度分离

`scale_separation.py` 对柱积分总水凝物应用正交归一化二维 DCT-II。对模式
`(m,n)`，有效水平波长为：

```text
lambda(m,n) = 2 / sqrt[(m/Lx)^2 + (n/Ly)^2]
```

零模态波长为无穷大。尺度掩膜为：

- system: `λ > 150 km`；
- intermediate: `50 km ≤ λ ≤ 150 km`；
- convective: `λ < 50 km`。

空间分量由对应系数逆 DCT 得到；谱功率是尺度掩膜内 `F(m,n)^2` 的总和。
Fig. 5 是 AVE 在 02:00 UTC 11 May 的原场和三个尺度分量；Fig. 6 是三个尺度
谱功率的时间演变。维护代码中没有 FFT 尺度替代实现。

## 4. MCE 识别与跟踪

每 20 min 处理一次。原始柱积分总水凝物 `Htot ≥ 1 kg m⁻²` 的格点按八邻域
连通性标记为候选对象；对象强度和强度平方权重来自二维 DCT 的中尺度分量。
代码不增加论文未声明的最小面积或最低降水率筛选。

对象面积和强度平方加权质心对应 Eq. (13)。相邻时次匹配分数对应 Eq. (14)：

```text
score = 0.50 O + 0.30 exp[-d^2/(2 sigma^2)] + 0.20 Q
sigma = 20 km
```

`O` 为强度平方加权交并比，`d` 使用线性外推质心，`Q` 为面积相似度。仅将
`d ≤ 40 km` 且 `O ≥ 0.05` 的对象对送入全局最大分数匹配。合并或分裂时，
最高分支保留为主轨迹。至少连续 3 个时次的轨迹进入统计；Fig. S2 进一步只显示
寿命严格超过 1 h 的轨迹。

Fig. 7 的五个统计阶段为 initiation 19:00–22:00、development 22:00–01:00、
peak 01:00–04:00、maintenance 04:00–08:00 和 decay 08:00–12:00 UTC。

## 5. 水凝物质量预算

维护代码按论文 Eqs. (5)–(11)使用带符号项。雨水预算为：

```text
P = Radv - dRcol/dt + Rgen - Rloss
Rgen = Rwarm + Rcold
Rwarm = RCcond - Cevap - Crim + Cadv - dCcol/dt
Rcold = Rice + Rsnow + Rgrap
```

`diagnostics.py` 中 `rain_loss`、`rain_storage` 等字段已经包含绘图符号。
`rain_generation` 不从另一组独立通道求和，而是直接由 `warm_rain + cold_rain`
构造，保证 Fig. 8 和 Fig. 10 的源项分解遵守论文恒等式。

Fig. 8–9 使用 1 km d03 上的 200 km × 170 km 固定研究区；Fig. 10–11 使用
Fig. S11 中每个实验、每个阶段的 10 km × 10 km 最大对流尺度功率方框。

## 6. 预算闭合

Fig. S8 使用：

```text
C = P - (Rgen + signed_Rloss + Radv + signed_storage)
E_norm = |C| / (|P| + |Rgen| + |Rloss| + |Radv| + |storage|)
```

图中 residual 为带符号残差，`E_norm` 无量纲。闭合图直接从内存中的逐时预算
计算，不写 closure CSV。

## 7. 云微物理统计

Fig. S9 的相对过饱和度定义为 `S = qv/qvs - 1`。`S > 0` 对应 condensation
文件，`S < 0` 对应 evaporation 文件。每个时次先对有效样本格点求空间平均，
再在论文两个阶段统计均值和 20th–80th percentile。

Thompson 数浓度输入若为 number mixing ratio (`kg⁻¹`)，必须逐格乘空气密度
`rho (kg m⁻³)` 后得到论文正文和图注使用的 `Nc (m⁻³)`。因此 Fig. S9 入口明确
要求 condensation/evaporation 对应的空气密度数组，不能只修改图轴单位。

## 8. 代表核心、低层风和剖面

Fig. S11 的蓝框为每个实验、每个阶段累积对流尺度功率最大的 10 km × 10 km
区域；绿色等值线为相应阶段的 100 mm 累积降水。Figs. 12–13 使用同一组核心，
低层风取 0–2 km 平均，剖面长度 90 km，垂直显示至 12 km。Fig. 13 阴影为
density potential-temperature perturbation，蓝色等值线为 rainwater，紫色等值线
为 ice + snow + graupel。

## 9. 数据传递与输出

维护脚本不创建 `data/processed` 表。计算函数返回 NumPy 数组或内存中的
`pandas.DataFrame`，随后立即绘图。图件只保存到 `outputs/figures/`。Fig. S10
读取的 `data/reference/system_microphysics_conversion_rates.csv` 是版本化原始输入，
不是计算过程生成的中间 CSV。
