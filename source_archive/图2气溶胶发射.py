#!/usr/bin/env python
# coding: utf-8

# In[6]:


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


# In[7]:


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


# In[8]:


def add_contourf(ax,RAINNC):

    contourf = ax.contourf(lons,lats,RAINNC, 
                           levels=np.arange(0,3.01,0.2),
                           cmap=cmaps.MPL_RdYlBu_r,   
                           extend='neither', )
    # cbar = plt.colorbar(contourf,ax=ax,fraction=0.046, pad=0.06,orientation='horizontal',)  # 设置colorbar长度
    # cbar.set_ticks(levels[1:-1])

    return ax,contourf


# In[9]:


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

    if i!=0 and i!=3:
        gl.top_labels = False
        gl.right_labels = False
        gl.left_labels = False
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



# In[11]:


plt.rcParams['font.weight'] = 'normal'
aerosol_list = ['MIN','025','AVE','075','MAX']
labels = ['(a)', '(b)', '(c)', '(d)','(e)']
cmap = cmaps.radar_1[8:-1:] #雷达
l = len(aerosol_list)

QNWFA_l = []
z_l = []

cm = 1/2.54
fig = plt.figure(figsize=(14*cm, 11*cm), dpi=300)
for i,aerosol in enumerate(aerosol_list):

    ncfile_path = 'E:\\wrfout\\aerosol%s\\wrfout_d02_2022-05-09_13_00_00'%(aerosol)
    ncfile = Dataset(ncfile_path)
    QNWFA2D = getvar(ncfile, "QNWFA2D")
    pa     = getvar(ncfile,'P_HYD')
    lats, lons = latlon_coords(pa)

    QNWFA = getvar(ncfile, "QNWFA")
    z     = getvar(ncfile, "z")
    QNWFA = np.mean(QNWFA,axis=(1,2))
    z     = np.mean(z,axis=(1,2))
    QNWFA_l.append(QNWFA)
    z_l.append(z)

    ax = fig.add_subplot(2, 3, i+1, projection=ccrs.PlateCarree())
    ax = add_shp(ax)
    ax,contourf = add_contourf(ax,QNWFA2D/1000000)
    ax = add_gridLine(ax)

    xlim = (111,115.2)
    ylim = (21,25)
    ax.set_xlim(xlim)  # 设置经度范围
    ax.set_ylim(ylim)  # 设置纬度范围

    ax.text(0.05, 0.96, labels[i], transform=ax.transAxes, 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))

# 添加统一的colorbar
cbar_ax = fig.add_axes([0.05, 0.1, 0.6, 0.03])  # [left, bottom, width, height]
cbar = fig.colorbar(contourf, cax=cbar_ax, orientation='horizontal')
# colorbar添加单位
cbar.set_label('Surface emissions of  number concentration \n (10$^6$ kg$^{-1}$ s$^{-1}$)', fontsize=10)
# cbar.set_ticks([1,10,25,50,100,250])

# 在创建第6个子图时调整参数
ax = fig.add_axes([0.75, 0.10, 0.23, 0.42])  # 右侧区域，宽高自定义，left,bottom,width,high
colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]

for i in range(5):
    ax.plot(QNWFA_l[i]/1000000, z_l[i]/1000,label=aerosol_list[i],color=colors[i],linewidth=2,)
ax.set_ylim(0,20) 
# ax.set_aspect(700000000/2000000)
ax.legend(
    ncols=1,                   # 3列排列，5个条目会形成2行（3+2）
    fontsize=10,                # 字体大小（建议8-10pt，符合期刊要求）
    handlelength=1.0,          # 图例线条长度（默认2.0，1.0更紧凑）
    handletextpad=0.3,         # 线条与文字的间距（默认0.8）
    columnspacing=0.8,         # 列之间的间距（默认1.0）
    loc='upper right',        # 位置：上方居中
    frameon=True,              # 显示边框
    fancybox=False,            # 直角边框（期刊通常要求简洁风格）
    edgecolor='gray',          # 边框颜色
    framealpha=0.9             # 透明度
)
ax.text(0.1, 0.96, '(f)', transform=ax.transAxes, 
        fontsize=10, fontweight='normal', va='top', ha='left',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))

# 剖面图添加轴标签
ax.set_xlabel('number concentration \n (10$^6$ kg$^{-1}$)', fontsize=10)
ax.set_ylabel('Height (km)', fontsize=10)  # 规范：kilometre缩写为km


plt.subplots_adjust(
    left=0.05,      # 较小左边距
    right=0.98,     # 为colorbar留出空间
    bottom=0.15,    # 为底部colorbar留出空间
    top=0.99,       # 较小顶边距
    wspace=0.18,    # 适中的水平间距
    hspace=0.08     # 较小的垂直间距
)
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图2.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.13)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图2.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距
plt.show()


# In[ ]:




