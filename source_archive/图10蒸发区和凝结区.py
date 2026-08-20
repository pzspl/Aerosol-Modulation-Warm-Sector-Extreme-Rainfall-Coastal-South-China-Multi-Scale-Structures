#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import re
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import cartopy.crs as ccrs
from cartopy.feature import NaturalEarthFeature, ShapelyFeature
from cartopy.io.shapereader import Reader
from cartopy.mpl.gridliner import LATITUDE_FORMATTER, LONGITUDE_FORMATTER
import cmaps
from matplotlib.cm import get_cmap
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Polygon
import matplotlib.ticker as mticker
from matplotlib.ticker import MultipleLocator, FixedLocator
from netCDF4 import Dataset
from scipy.ndimage import gaussian_filter

import wrf
from wrf import (to_np, getvar, smooth2d, get_cartopy, cartopy_xlim,
                 cartopy_ylim, latlon_coords, interplevel)
import matplotlib.dates as mdates
from metpy.calc import saturation_mixing_ratio
from metpy.units import units
import scipy.stats as stats

wrf.omp_set_num_threads(8)


# # 饱和水汽压
# $$
# e = e_{\rm s0} \left( \frac{T_0}{T} \right)^{(c_{p^\prime} - c_{po})/R_v} \exp\left( \frac{L_0}{R_v T_0} - \frac{L}{R_v T} \right)
# $$
# | 符号 | 含义 | 典型值/单位 |
# |------|------|-------------|
# | $e$ | 在温度 $T$ 时的**饱和水汽压** | hPa |
# | $e_{\rm s0}$ | 在参考温度 $T_0$ 时的**参考饱和水汽压** | 6.11 hPa (在 0°C) |
# | $T$ | 当前的**绝对温度** | K |
# | $T_0$ | **参考温度** | 273.15 K |
# | $c_{p^\prime}$ | **水汽的定压比热** | J·kg⁻¹·K⁻¹ |
# | $c_{po}$ | **液态水的定压比热** | J·kg⁻¹·K⁻¹ |
# | $R_v$ | **水汽的比气体常数** | 461.5 J·kg⁻¹·K⁻¹ |
# | $L$ | 在当前温度 $T$ 下的**蒸发潜热** | J·kg⁻¹ |
# | $L_0$ | 在参考温度 $T_0$ 下的**参考蒸发潜热** | 2.501 × 10⁶ J·kg⁻¹ (在 0°C) |
# 
# 
# # 饱和混合比
# $$
# \tau_s = \epsilon \frac{e_s}{p - e_s}
# $$
# | 符号 | 含义 | 单位 |
# |------|------|------|
# | $\tau_s$ | **饱和混合比** | kg/kg 或 g/kg |
# | $\epsilon$ | **水汽与干空气的分子量之比** | 无量纲 |
# | $e_s$ | **饱和水汽压** | 与气压 $p$ 单位相同 |
# | $p$ | **总气压** | hPa 或 Pa |

# In[2]:


aerosol_Dm_evap = np.load(r"<NPY_ROOT>\诊断\aerosol_Dm_evap.npy")
aerosol_Dm_cond = np.load(r"<NPY_ROOT>\诊断\aerosol_Dm_cond.npy")
aerosol_sw_evap = np.load(r"<NPY_ROOT>\诊断\aerosol_sw_evap.npy")*100
aerosol_sw_cond = np.load(r"<NPY_ROOT>\诊断\aerosol_sw_cond.npy")*100
aerosol_Nw_evap = np.load(r"<NPY_ROOT>\诊断\aerosol_Nw_evap.npy")
aerosol_Nw_cond = np.load(r"<NPY_ROOT>\诊断\aerosol_Nw_cond.npy")


# In[ ]:





# In[3]:


aerosol_Dm_evap[:,10:30].shape


# In[4]:


import matplotlib.pyplot as plt

# 设置全局字体大小和粗细
plt.rcParams['font.size'] = 10
plt.rcParams['font.weight'] = 'normal'
# 全局设置科学计数法
plt.rcParams['axes.formatter.use_mathtext'] = True
plt.rcParams['axes.formatter.limits'] = [-3, 3]  # 当数值小于10^-3或大于10^3时使用科学计数法
plt.rcParams['axes.formatter.useoffset'] = True

import numpy as np
import matplotlib.pyplot as plt

def plot_bar(ax, y1, y2):
    """
    y1, y2: shape (5, N_time, N_lev, N_y, N_x)
    Masked regions have value = 0; they are excluded from statistics.
    """
    # --- spatial mean EXCLUDING masked (zero) grid points ----------
    y1_mask = (y1 != 0)
    y2_mask = (y2 != 0)

    y1_sum = np.sum(y1, axis=(2, 3, 4))          # (5, N_time)
    y1_cnt = np.sum(y1_mask, axis=(2, 3, 4))
    y2_sum = np.sum(y2, axis=(2, 3, 4))
    y2_cnt = np.sum(y2_mask, axis=(2, 3, 4))

    # 用 NaN 填充，避免污染统计
    y1_flat = np.divide(y1_sum, y1_cnt, where=(y1_cnt > 0), out=np.full_like(y1_sum, np.nan, dtype=float))
    y2_flat = np.divide(y2_sum, y2_cnt, where=(y2_cnt > 0), out=np.full_like(y2_sum, np.nan, dtype=float))

    # --- statistics over time dimension (exclude zero entries) -----
    def compute_stats(arr):
        means, p25s, p75s = [], [], []
        for i in range(arr.shape[0]):
            data = arr[i]
            data_nz = data[data != 0]
            if len(data_nz) > 0:
                means.append(np.mean(data_nz))
                p25s.append(np.percentile(data_nz, 10))
                p75s.append(np.percentile(data_nz, 80))
            else:
                means.append(0)
                p25s.append(0)
                p75s.append(0)
        return np.array(means), np.array(p25s), np.array(p75s)

    y1_mean, y1_25, y1_75 = compute_stats(y1_flat)
    y2_mean, y2_25, y2_75 = compute_stats(y2_flat)


    width = 0.25
    XX = [-2, -1, 0, 1, 2]
    colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]
    labels = ['MIN', '25%', 'AVE', '75%', 'MAX']

    bar_positions = []

    for i in range(5):
        pos1 = 0 + XX[i] * width
        ax.bar(pos1, y1_mean[i], width=width, color=colors[i], edgecolor='k', linewidth=0.5)
        bar_positions.append((pos1, y1_mean[i], y1_25[i], y1_75[i]))

        pos2 = 1.5 + XX[i] * width
        ax.bar(pos2, y2_mean[i], width=width, color=colors[i], edgecolor='k', linewidth=0.5)
        bar_positions.append((pos2, y2_mean[i], y2_25[i], y2_75[i]))

    for x, y, y25, y75 in bar_positions:
        print(y,y25,y75)
        lower_err = y - y25
        upper_err = y75 - y

        print(y,y25,y75)
        ax.errorbar(x, y, 
                   yerr=[[lower_err], [upper_err]], 
                   fmt='none', 
                   ecolor='k', 
                   capsize=4, 
                   capthick=1.2, 
                   elinewidth=1.2, 
                   zorder=3)

    ax.set_xlim(-0.8, 2.3)
    ax.set_xticks([0, 1.5])
    ax.set_ylim(ax.get_ylim()[0]*1.2, ax.get_ylim()[1]*1.2)
    ax.set_xticklabels([])


# 创建图形
cm = 1/2.54
fig, axs = plt.subplots(3, 2, figsize=(15*cm, 12*cm), dpi=300)

# 绘制各个子图 — Dm 现在以 m 为单位存储，乘以 1e6 转换为 μm
plot_bar(axs[0, 0], aerosol_Dm_evap[:, 10:30]*1e6, aerosol_Dm_evap[:, 30:50]*1e6)
plot_bar(axs[0, 1], aerosol_Dm_cond[:, 10:30]*1e6, aerosol_Dm_cond[:, 30:50]*1e6)
plot_bar(axs[1, 0], aerosol_sw_evap[:, 10:30], aerosol_sw_evap[:, 30:50])
plot_bar(axs[1, 1], aerosol_sw_cond[:, 10:30], aerosol_sw_cond[:, 30:50])
axs[1, 1].invert_yaxis()
plot_bar(axs[2, 0], aerosol_Nw_evap[:, 10:30], aerosol_Nw_evap[:, 30:50])
axs[2, 0].set_xticklabels(['21:00-05:00', '05:00-12:00'], rotation=0, ha='center')
plot_bar(axs[2, 1], aerosol_Nw_cond[:, 10:30], aerosol_Nw_cond[:, 30:50])
axs[2, 1].set_xticklabels(['21:00-05:00', '05:00-12:00'], rotation=0, ha='center')


axs[0,0].set_ylabel(r"D$_{c}$ ($\mu$m)", 
                    fontsize=10, fontweight='normal')
axs[1,0].set_ylabel("S (%)", 
                    fontsize=10, fontweight='normal')
axs[2,0].set_ylabel(r"N$_c$ (kg$^{-1}$)", 
                    fontsize=10, fontweight='normal')

axs[2,0].set_xlabel("S>0", 
                    fontsize=10, fontweight='normal')
axs[2,1].set_xlabel("S<0", 
                    fontsize=10, fontweight='normal')

# 手动创建图例
from matplotlib.patches import Patch
colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]
labels = ['MIN', '25%', 'AVE', '75%', 'MAX']
legend_elements = [Patch(facecolor=colors[i], label=labels[i]) for i in range(5)]
fig.legend(handles=legend_elements, loc='upper center', bbox_to_anchor=(0.5, 0.01), 
           ncol=5, frameon=True, fontsize=10)

plt.tight_layout()
plt.subplots_adjust(bottom=0.1)

labels = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']
for i in range(3):
    for j in range(2):
        idx = i * 2 + j   # 正确索引
        axs[i, j].text(0.02, 0.95, labels[idx],
                       transform=axs[i, j].transAxes,  # 使用轴坐标
                       fontsize=10, fontweight='normal',
                       va='top', ha='left',
                       bbox=dict(boxstyle='round,pad=0.3',
                                 facecolor='white', alpha=0.8,
                                 edgecolor='none'))

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图10.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图10.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距

plt.show()


# In[6]:


import numpy as np

def compute_plot_bar_means(y1, y2):
    """
    完全复现 plot_bar 内部的均值计算过程：
    - 对空间维度 (lev, y, x) 求有效点的平均值（排除 0 值）
    - 再对时间维度求平均（同样排除 0 值，使用 mask 后的 NaN 处理）
    返回：(y1_mean, y2_mean)，形状均为 (5,)
    """
    # 空间掩膜：非零为有效
    y1_mask = (y1 != 0)
    y2_mask = (y2 != 0)

    # 空间求和 & 计数 (axis 对应 lev, y, x)
    y1_sum = np.sum(y1, axis=(2, 3, 4))      # (5, N_time)
    y1_cnt = np.sum(y1_mask, axis=(2, 3, 4))
    y2_sum = np.sum(y2, axis=(2, 3, 4))
    y2_cnt = np.sum(y2_mask, axis=(2, 3, 4))

    # 空间平均，用 NaN 填充无效区域
    y1_flat = np.divide(y1_sum, y1_cnt,
                        where=(y1_cnt > 0),
                        out=np.full_like(y1_sum, np.nan, dtype=float))
    y2_flat = np.divide(y2_sum, y2_cnt,
                        where=(y2_cnt > 0),
                        out=np.full_like(y2_sum, np.nan, dtype=float))

    # 时间维度统计：排除 0 和 NaN
    def time_mean(arr_flat):
        means = np.full(5, np.nan)
        for i in range(5):
            data = arr_flat[i]
            valid = data[(data != 0) & (~np.isnan(data))]
            if len(valid) > 0:
                means[i] = np.mean(valid)
            else:
                means[i] = np.nan
        return means

    return time_mean(y1_flat), time_mean(y2_flat)


# ========== 计算各子图 plot_bar 内部的均值 ==========

# 子图 (0,0): Dm 蒸发区 (m -> μm)
Dm_evap_t1_mean, Dm_evap_t2_mean = compute_plot_bar_means(
    aerosol_Dm_evap[:, 10:30] * 1e6,
    aerosol_Dm_evap[:, 30:50] * 1e6
)

# 子图 (0,1): Dm 凝结区
Dm_cond_t1_mean, Dm_cond_t2_mean = compute_plot_bar_means(
    aerosol_Dm_cond[:, 10:30] * 1e6,
    aerosol_Dm_cond[:, 30:50] * 1e6
)

# 子图 (1,0): Sw 蒸发区
Sw_evap_t1_mean, Sw_evap_t2_mean = compute_plot_bar_means(
    aerosol_sw_evap[:, 10:30],
    aerosol_sw_evap[:, 30:50]
)

# 子图 (1,1): Sw 凝结区
Sw_cond_t1_mean, Sw_cond_t2_mean = compute_plot_bar_means(
    aerosol_sw_cond[:, 10:30],
    aerosol_sw_cond[:, 30:50]
)

# 子图 (2,0): Nw 蒸发区
Nw_evap_t1_mean, Nw_evap_t2_mean = compute_plot_bar_means(
    aerosol_Nw_evap[:, 10:30],
    aerosol_Nw_evap[:, 30:50]
)

# 子图 (2,1): Nw 凝结区
Nw_cond_t1_mean, Nw_cond_t2_mean = compute_plot_bar_means(
    aerosol_Nw_cond[:, 10:30],
    aerosol_Nw_cond[:, 30:50]
)


# ========== 按要求的格式打印 ==========
aerosol = ['MIN', '025', 'AVE', '075', 'MAX']

for i in range(5):
    print(aerosol[i], ':')
    print('21:00-05:00')
    print('蒸发区平均云粒子直径:', Dm_evap_t1_mean[i])
    print('凝结区平均云粒子直径:', Dm_cond_t1_mean[i])
    print('蒸发区水汽饱和度之差:', Sw_evap_t1_mean[i])
    print('凝结区水汽饱和度之差:', Sw_cond_t1_mean[i])
    print('蒸发区平均云粒子数浓度:', Nw_evap_t1_mean[i])
    print('凝结区平均云粒子数浓度:', Nw_cond_t1_mean[i])
    print('05:00-12:00')
    print('蒸发区平均云粒子直径:', Dm_evap_t2_mean[i])
    print('凝结区平均云粒子直径:', Dm_cond_t2_mean[i])
    print('蒸发区水汽饱和度之差:', Sw_evap_t2_mean[i])
    print('凝结区水汽饱和度之差:', Sw_cond_t2_mean[i])
    print('蒸发区平均云粒子数浓度:', Nw_evap_t2_mean[i])
    print('凝结区平均云粒子数浓度:', Nw_cond_t2_mean[i])


# In[ ]:





# In[ ]:




