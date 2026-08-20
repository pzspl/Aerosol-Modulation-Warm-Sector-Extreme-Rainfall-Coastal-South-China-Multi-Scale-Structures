#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import re

import cartopy.crs         as ccrs
import cartopy.feature     as cfeature
import matplotlib
import matplotlib.gridspec as gridspec
import matplotlib.patches  as mpatches
import matplotlib.pyplot   as plt
import numpy               as np
import shapely.geometry    as sgeom
from scipy.ndimage import gaussian_filter

from cartopy.feature        import NaturalEarthFeature
from matplotlib             import colors
from matplotlib.cm          import get_cmap
from netCDF4                import Dataset
from cartopy.mpl.gridliner  import LATITUDE_FORMATTER, LONGITUDE_FORMATTER
from copy                   import copy
from shapely.geometry       import LineString
from copy                   import copy
from cartopy.io.shapereader import Reader
from cartopy.feature        import ShapelyFeature
from wrf                    import (to_np, getvar, smooth2d, get_cartopy, cartopy_xlim,
                                    cartopy_ylim, latlon_coords, interplevel)
from matplotlib.colors import BoundaryNorm
from matplotlib.colors import ListedColormap, BoundaryNorm
import matplotlib.ticker as mticker
import cmaps


# In[2]:


def find_file(name):
    # 指定文件夹路径
    folder_path = 'E:\\wrfout\\aerosol%s\\'%(name)

    # 正则表达式匹配模式
    pattern = re.compile(r'wrfout_d02_2022.*')

    # 列出文件夹中的所有文件和文件夹
    files_and_dirs = os.listdir(folder_path)

    # 筛选出符合正则表达式模式的文件名
    matching_files = [file for file in files_and_dirs if pattern.match(file)]

    return matching_files
    # # 打印出筛选出的文件名
    # for file in matching_files:
    #     print(file)


# In[20]:


def add_shp(ax):
    # 添加中国省界
    shp_path = r'<LOCAL_DATA_ROOT>\china_SHP\省界_Project.shp'
    shape_feature = ShapelyFeature(
            Reader(shp_path).geometries(),
            ccrs.PlateCarree(),
            facecolor='none',
            edgecolor='black',
            linewidth=0.5,
            zorder=1
        )
    ax.add_feature(shape_feature)

    return ax


# In[21]:


def add_contour(ax, z, pa, Pa_high):
    z = interplevel(z, pa, Pa_high)
    z_smooth = gaussian_filter(z, sigma=2)
    contour = ax.contour(to_np(lons), to_np(lats), to_np(z_smooth), 
                 levels=np.arange(0, 10000, 20),
                 transform=ccrs.PlateCarree(),
                 extend='both',   
                 colors='yellow',
                 algorithm='threaded',
                 zorder=1)

    # 减小 inline_spacing 值（如改为 5 或 10），让空隙变小
    ax.clabel(contour, inline=True, fontsize=10, inline_spacing=12, fmt="%.0f")

    return ax


# In[22]:


def add_barbs(ax,ua,va,pa,Pa_high,step=22):

    ua  = interplevel(ua, pa, Pa_high)
    va  = interplevel(va, pa, Pa_high)
    ax.barbs(lons[::step,::step], 
             lats[::step,::step], 
             ua  [::step,::step]  , 
             va  [::step,::step]  ,
             length = 2,
             linewidth=0.8)

    return ax


# In[ ]:





# In[19]:


def add_contourf(ax,z,pa,Pa_high,colors,levels=np.arange(0,25,2)):

    # levels=[0,3,6,9,12,15,18,21,60]
    # cmap_colors = ['#FFFFFF','#7E75FF','#0000FF','#00C203','#00FF00','#FFFF00','#FF9500','#FF0000']
    # norm = BoundaryNorm(levels, ncolors=len(cmap_colors))
    # cmap = ListedColormap(cmap_colors) 

    z = interplevel(z, pa, Pa_high)

    contourf = ax.contourf(lons,lats,z, 
                           levels=levels,
                           cmap=colors,
                           extend='neither',
                           zorder=0)
    # cbar = plt.colorbar(contourf,ax=ax,fraction=0.046, pad=0.06,orientation='horizontal',)  # 设置colorbar长度
    # cbar.set_ticks(levels[1:-1])

    return ax,contourf


# In[7]:


def add_gridLine(ax):

    x = np.arange(70, 140, 3)
    y = np.arange(16, 55, 3)
    # 设置刻度参数 - 确保刻度线可见
    ax.set_xticks(x)#指定要显示的经纬度                      
    ax.set_yticks(y) 

    gl = ax.gridlines(
        crs=ccrs.PlateCarree(),
        draw_labels=True,
        linewidth=1,
        color='gray',
        alpha=0.2,
        linestyle='--',
        xlocs=mticker.FixedLocator(x),  # 经度刻度
        ylocs=mticker.FixedLocator(y),   # 纬度刻度
        x_inline=False,  # 确保标签在坐标轴上
        y_inline=False   # 确保标签在坐标轴上
    )

    # 配置网格线标签位置
    gl.top_labels = False
    gl.right_labels = False
    gl.left_labels = True
    gl.bottom_labels = True

    # 设置标签格式
    gl.xformatter = LONGITUDE_FORMATTER
    gl.yformatter = LATITUDE_FORMATTER
    gl.xlabel_style = {'size': 9, 'weight': 'normal'}
    gl.ylabel_style = {'size': 9, 'weight': 'normal'}

    ax.tick_params(
    axis='both',
    which='major',
    direction='out',
    length=3,
    width=1,
    pad=0.2,
    top=False,
    right=False,
    labelbottom=False,  # 不显示底部刻度标签
    labelleft=False,    # 不显示左侧刻度标签
    labeltop=False,     # 不显示顶部刻度标签
    labelright=False    # 不显示右侧刻度标签
    )

    ax.minorticks_on()

    # 设置次刻度参数 - 同样只显示刻度线，不显示标签
    ax.tick_params(
        axis='both',
        which='minor',
        direction='out',
        width=0.3,
        top=False,
        right=False
    )

    return ax



# In[8]:


import numpy as np
from netCDF4 import Dataset
from wrf import getvar, latlon_coords
import os

# ===== 配置 =====
aerosol = 'AVE'
# 需要绘制的时刻索引（对应第一行和第二行的4个子图）
time_indices = [90, 105, 115, 131]

# 初始化数据存储容器
data_850 = []  # 存储850hPa数据：(eth, z, ua, va, lats, lons)
data_925 = []  # 存储925hPa数据：(ws, ua, va, lats, lons)

print("开始提取 850 hPa 数据...")
for i in time_indices:
    folder_path = 'E:\\wrfout\\aerosol%s\\' % aerosol
    # 注意：这里需要确保 find_file 函数已定义或改为实际的文件查找逻辑
    matching_files = find_file(aerosol)  # 如果你之前有定义这个函数，否则需要修改为实际文件列表
    ncfile_path = folder_path + matching_files[i]

    ncfile = Dataset(ncfile_path)

    # 提取变量
    ua = getvar(ncfile, 'ua')
    va = getvar(ncfile, 'va')
    pa = getvar(ncfile, 'P_HYD')
    z = getvar(ncfile, 'z')
    eth = getvar(ncfile, 'eth')
    lats, lons = latlon_coords(pa)

    # 存储数据（不进行插值，保持原始数据）
    data_850.append({
        'eth': eth,
        'z': z,
        'ua': ua,
        'va': va,
        'pa': pa,
        'lats': lats,
        'lons': lons,
        'time_index': i
    })
    print(f"  完成时刻 {i}")

print("开始提取 925 hPa 数据...")
for i in time_indices:
    folder_path = 'E:\\wrfout\\aerosol%s\\' % aerosol
    matching_files = find_file(aerosol)
    ncfile_path = folder_path + matching_files[i]

    ncfile = Dataset(ncfile_path)

    ua = getvar(ncfile, 'ua')
    va = getvar(ncfile, 'va')
    pa = getvar(ncfile, 'P_HYD')
    z = getvar(ncfile, 'z')
    lats, lons = latlon_coords(pa)

    # 计算风速
    ws = np.sqrt(ua**2 + va**2)

    data_925.append({
        'ws': ws,
        'ua': ua,
        'va': va,
        'z': z,
        'pa': pa,
        'lats': lats,
        'lons': lons,
        'time_index': i
    })
    print(f"  完成时刻 {i}")


# In[23]:


import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import numpy as np

# ===== 期刊格式设置 =====
plt.rcParams['font.family'] = ['Arial']  # 或Times New Roman'
plt.rcParams['axes.unicode_minus'] = False
plt.rcParams['pdf.fonttype'] = 42
plt.rcParams['ps.fonttype'] = 42

labels = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)', '(g)', '(h)']

# 画布设置
cm = 1/2.54
fig = plt.figure(figsize=(18.5*cm, 12*cm), dpi=300)

# ========== 第一行：850 hPa 等熵图 ==========
pa_high_850 = 85000
contourf_eth_list = []

for ii, data in enumerate(data_850):
    ax = fig.add_subplot(2, 4, ii+1, projection=ccrs.PlateCarree())

    # 提取数据
    eth = data['eth']
    z = data['z']
    ua = data['ua']
    va = data['va']
    pa = data['pa']
    lats = data['lats']
    lons = data['lons']

    # 添加地图要素（假设你之前有定义 add_shp 等函数）
    ax = add_shp(ax)

    # 绘制填充等值线（等熵）
    ax, contourf_eth = add_contourf(ax, eth, pa, pa_high_850,cmaps.MPL_YlOrBr, levels=np.arange(325, 365, 4))
    contourf_eth_list.append(contourf_eth)

    # 绘制等高线（高度）
    add_contour(ax, z, pa, pa_high_850)

    # 添加风羽
    ax = add_barbs(ax, ua, va, pa, pa_high_850)
    ax = add_gridLine(ax)

    # 设置范围
    ax.set_xlim(107, 117)
    ax.set_ylim(18, 27.4)

    ax.set_rasterization_zorder(1)

    # 子图标签
    ax.text(0.03, 0.97, labels[ii], transform=ax.transAxes, 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                     alpha=0.8, edgecolor='none'))

# 第一行 colorbar（使用最后一个contourf）
cbar_ax1 = fig.add_axes([0.15, 0.57, 0.7, 0.02])
cbar1 = fig.colorbar(contourf_eth_list[-1], cax=cbar_ax1, orientation='horizontal')
cbar1.set_ticks(np.arange(325, 365, 4))
cbar1.set_label('Equivalent potential temperature (K)', fontsize=10)
cbar1.ax.tick_params(labelsize=10)

# ========== 第二行：925 hPa 风速图 ==========
pa_high_925 = 92500
contourf_ws_list = []

for ii, data in enumerate(data_925):
    ax = fig.add_subplot(2, 4, ii+5, projection=ccrs.PlateCarree())

    # 提取数据
    ws = data['ws']
    ua = data['ua']
    va = data['va']
    pa = data['pa']
    lats = data['lats']
    lons = data['lons']

    ax = add_shp(ax)

    # 绘制风速填充
    ax, contourf_ws = add_contourf(ax, ws, pa, pa_high_925,cmaps.MPL_BuGn, levels=np.arange(0, 25, 2))
    contourf_ws_list.append(contourf_ws)

    # 添加风羽
    ax = add_barbs(ax, ua, va, pa, pa_high_925)
    ax = add_gridLine(ax)

    # 设置范围
    ax.set_xlim(107, 117)
    ax.set_ylim(18, 27.4)

    ax.set_rasterization_zorder(1.1)
    # 子图标签 (e)-(h)
    ax.text(0.03, 0.97, labels[ii+4], transform=ax.transAxes, 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                     alpha=0.8, edgecolor='none'),
            fontfamily='sans-serif')



# 第二行 colorbar
cbar_ax2 = fig.add_axes([0.15, 0.12, 0.7, 0.02])
cbar2 = fig.colorbar(contourf_ws_list[-1], cax=cbar_ax2, orientation='horizontal')
cbar2.set_ticks(np.arange(0, 25, 2))
cbar2.set_label('Wind speed (m s$^{-1}$)', fontsize=10, fontfamily='sans-serif')
cbar2.ax.tick_params(labelsize=10)

# 调整布局
plt.subplots_adjust(
    left=0.05,
    right=0.98,
    bottom=0.12,
    top=0.99,
    wspace=0.25,
    hspace=0.08
)
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图1.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.05)           # 关键：边距设为0
# 方法B：强制使用标准字体，避免嵌入自定义字体


# 绘图后保存
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图1.pdf',
            bbox_inches='tight',
            dpi=300,
            pad_inches=0.01,
            metadata={'CreationDate': None})  # 移除元数据
plt.show()
plt.close()


# In[ ]:




