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
from matplotlib.patches import Polygon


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


# In[3]:


def add_shp(ax):
    # 添加中国省界
    shp_path = r'<LOCAL_DATA_ROOT>\china_SHP\省界_Project.shp'
    shape_feature = ShapelyFeature(
            Reader(shp_path).geometries(),
            ccrs.PlateCarree(),
            facecolor='none',
            edgecolor='black',
            linewidth=0.4
        )
    ax.add_feature(shape_feature)

    return ax


# In[4]:


def add_contourf(ax,RAINNC):

    levels=[0,1,10,25,50,100,250,5000]
    norm = BoundaryNorm(levels, ncolors=8)
    cmap_colors = [
    '#ffffff',
    '#edfac2',  # 黄绿
    '#99f0b2',  # 青绿
    '#53bd9f',  # 青蓝
    '#3296b4',  # 浅蓝
    '#0570b0',  # 蓝
    '#0a1f96',  # 暗蓝（比 #071e46 更偏蓝，不黑）

]
    cmap = ListedColormap(cmap_colors) 

    contourf = ax.contourf(lons,lats,RAINNC, 
                           levels=levels   ,
                           cmap=cmap       ,
                           norm=norm       ,
                           extend='neither', )
    # cbar = plt.colorbar(contourf,ax=ax,fraction=0.046, pad=0.06,orientation='horizontal',)  # 设置colorbar长度
    # cbar.set_ticks(levels[1:-1])

    return ax,contourf


# In[5]:


def add_gridLine(ax):

    x = np.arange(70, 140, 2)
    y = np.arange(16, 55, 2)
    # 设置刻度参数 - 确保刻度线可见
    ax.set_xticks(x)#指定要显示的经纬度                      
    ax.set_yticks(y) 

    gl = ax.gridlines(
        crs=ccrs.PlateCarree(),
        draw_labels=True,
        linewidth=1,
        color='gray',
        alpha=0.1,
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
    gl.xlabel_style = {'size': 10, 'weight': 'normal'}
    gl.ylabel_style = {'size': 10, 'weight': 'normal'}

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



# In[6]:


def add_scatter(ax):
    levels=[0,1,10,25,50,100,250,5000]
    norm = BoundaryNorm(levels, ncolors=8)
    cmap_colors = [
    '#ffffff',
    '#edfac2',  # 黄绿
    '#99f0b2',  # 青绿
    '#53bd9f',  # 青蓝
    '#3296b4',  # 浅蓝
    '#0570b0',  # 蓝
    '#0a1f96',  # 暗蓝（比 #071e46 更偏蓝，不黑）

]
    cmap = ListedColormap(cmap_colors) 
    ax.scatter(
    lons, lats, 
    s=2.5,          # 点的大小
    c=rain,         # 点的颜色
    alpha=1,        # 透明度
    cmap=cmap,   # 颜色映射
    linewidths=0,     # 边缘线宽
    norm   = norm
                    )
    return ax


# In[7]:


    # rect_lats = lats[40:150,150:325]
    # rect_lons = lons[40:150,150:325]
def add_domain(ax):

    ncfile_path = r'<WRF_ROOT>\aerosolMAX\wrfout_d03_2022-05-10_03_40_00'
    ncfile = Dataset(ncfile_path)
    pa     = getvar(ncfile,'P_HYD')
    lats, lons = latlon_coords(pa)
    rect_lats = lats[40:150,150:310]
    rect_lons = lons[40:150,150:310]
    polygon_points = [
        (rect_lons[ 0, 0], rect_lats[ 0,0]),  # 点1
        (rect_lons[-1, 0], rect_lats[-1, 0]),  # 点2
        (rect_lons[-1,-1], rect_lats[-1,-1]),  # 点3
        (rect_lons[ 0,-1], rect_lats[ 0,-1])   # 点4
    ]
    polygon = Polygon(polygon_points, closed=True, 
                  edgecolor='black', facecolor='none', linewidth=1.5, 
                  transform=ccrs.PlateCarree())
    ax.add_patch(polygon)

    return ax


# In[8]:


aerosol_name = ['MIN','025','AVE','075','MAX']
labels = ['(a)', '(b)', '(c)', '(d)','(e)']
plot_len = len(aerosol_name)
cm = 1/2.54
fig = plt.figure(figsize=(16*cm, 10*cm), dpi=300)
for j,aerosol in enumerate(aerosol_name):
    ax = fig.add_subplot(2, 3, j+1, projection=ccrs.PlateCarree())
    folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol)
    matching_files = find_file(aerosol)
    ncfile_path = folder_path+matching_files[144]
    ncfile = Dataset(ncfile_path)
    rain   = getvar(ncfile,'RAINNC')
    pa     = getvar(ncfile,'P_HYD')
    Time   = to_np(getvar(ncfile,'Times'))
    lats, lons = latlon_coords(pa)

    ncfile_path = folder_path+matching_files[90]
    ncfile = Dataset(ncfile_path)
    rain   = rain-getvar(ncfile,'RAINNC')

    ax = add_shp(ax)
    ax,contourf = add_contourf(ax,rain)
    ax = add_gridLine(ax)
    ax = add_domain(ax)

    xlim = (111,115.2)
    ylim = (21,25)
    ax.set_xlim(xlim)  # 设置经度范围
    ax.set_ylim(ylim)  # 设置纬度范围

    ax.text(0.05, 0.96, labels[j], transform=ax.transAxes, 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))


lons = []
lats = []
rain = []
with open(r'<LOCAL_DATA_ROOT>\个例分析\OLD\R24H_2022051012.TXT', 'r', encoding='utf-8') as file:
    for line in file:
        # 移除行尾换行符并分割数据
        data_parts = line.strip().split()
        lons.append(float(data_parts[1]))
        lats.append(float(data_parts[2]))
        rain.append(float(data_parts[3]))
ax    = fig.add_subplot(2, 3, 6, projection=ccrs.PlateCarree())
ax    = add_shp(ax)
ax    = add_scatter(ax)
ax = add_domain(ax)                              

ax = add_gridLine(ax)
xlim = (111,115.2)
ylim = (21,25)
ax.set_xlim(xlim)  # 设置经度范围
ax.set_ylim(ylim)  # 设置纬度范围
ax.text(0.05, 0.96, '(f)', transform=ax.transAxes, 
        fontsize=10, fontweight='normal', va='top', ha='left',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))
# 添加统一的colorbar
cbar_ax = fig.add_axes([0.15, 0.05, 0.7, 0.03])  # [left, bottom, width, height]
cbar = fig.colorbar(contourf, cax=cbar_ax, orientation='horizontal')
cbar.set_label('Accumulated precipitation (mm)', fontsize=10, fontfamily='sans-serif')
cbar.set_ticks([1,10,25,50,100,250])

plt.subplots_adjust(
    left=0.05,      # 较小左边距
    right=0.98,     # 为colorbar留出空间
    bottom=0.15,    # 为底部colorbar留出空间
    top=0.99,       # 较小顶边距
    wspace=0.15,    # 适中的水平间距
    hspace=0.23     # 较小的垂直间距
)

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图3.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.05)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图3.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距
plt.show()


# In[ ]:





# In[ ]:




