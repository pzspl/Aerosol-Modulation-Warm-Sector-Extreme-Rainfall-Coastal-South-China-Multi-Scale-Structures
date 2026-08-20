#!/usr/bin/env python
# coding: utf-8

# In[1]:


import os
import re
import numpy as np
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.colors as colors
import matplotlib.cm as cm
import shapely.geometry as sgeom
from cartopy.feature import NaturalEarthFeature, ShapelyFeature
from cartopy.mpl.gridliner import LATITUDE_FORMATTER, LONGITUDE_FORMATTER
from copy import copy
from shapely.geometry import LineString
from cartopy.io.shapereader import Reader
from netCDF4 import Dataset
from wrf import (to_np, getvar, smooth2d, get_cartopy, cartopy_xlim,
                 cartopy_ylim, latlon_coords, interplevel)
from scipy import ndimage
from scipy.optimize import linear_sum_assignment
import cmaps
from matplotlib.patches import Polygon
from matplotlib.colors import ListedColormap, BoundaryNorm
import matplotlib.ticker as mticker
mpl.use('module://matplotlib_inline.backend_inline')


# In[65]:


def find_file(name):
    # 指定文件夹路径
    folder_path = 'E:\\wrfout\\aerosol%s\\'%(name)

    # 正则表达式匹配模式
    pattern = re.compile(r'wrfout_d03_2022.*')

    # 列出文件夹中的所有文件和文件夹
    files_and_dirs = os.listdir(folder_path)

    # 筛选出符合正则表达式模式的文件名
    matching_files = [file for file in files_and_dirs if pattern.match(file)]

    return matching_files
    # # 打印出筛选出的文件名
    # for file in matching_files:
    #     print(file)
def add_contourf(ax,RAINNC):

    levels=[0,1,10,25,50,100,250,5000]
    norm = BoundaryNorm(levels, ncolors=8)
    cmap_colors = ['#ffffff','#a2cd5a','#228b22','#4169e2','#0000fe','#fea500','#fe0000']
    cmap = ListedColormap(cmap_colors) 

    contourf = ax.contourf(lons,lats,RAINNC, 
                           levels=levels   ,
                           cmap=cmap       ,
                           norm=norm       ,
                           extend='neither', 
                           alpha = 0.1)
    # cbar = plt.colorbar(contourf,ax=ax,fraction=0.046, pad=0.06,orientation='horizontal',)  # 设置colorbar长度
    # cbar.set_ticks(levels[1:-1])

    return ax,contourf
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
def add_gridLine(ax):

    x = np.arange(70.5, 140, 1)
    y = np.arange(16, 55, 0.5)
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



# In[9]:


def centroid(binary_matrix):
    """
    计算二值矩阵的质心

    参数:
    binary_matrix: numpy数组，只包含0和1

    返回:
    tuple: 质心坐标 (x, y)
    """
    # 找到所有值为1的像素点的坐标
    points = np.argwhere(binary_matrix == 1)

    if len(points) == 0:
        raise ValueError("矩阵中没有值为1的像素点")

    # 计算质心（坐标的平均值）
    centroid_coords = np.mean(points, axis=0)

    return tuple(centroid_coords)


# In[10]:


def create_mask(aerosol):
    loaded_arr = np.load(r'<NPY_ROOT>\%s.npy'%(aerosol))
    rain = np.load(r'<NPY_ROOT>\%srain.npy'%(aerosol))
    rain_mask = []
    rain_len  = 0
    rain_num  = 0
    for i in range(90,145):

        threshold = 3
        min_size = 100
        merge_list = []
        # 初始化
        if 'rain_num' not in locals():
            rain_num = 0
        if 'rain_mask' not in locals():
            rain_mask = []

        image = loaded_arr[i-90, 2, rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len][::-1, ::]
        rain1 = rain[i-90, rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len][::-1, ::]
        binary = (image > threshold).astype(np.uint8)


        labeled, num_features = ndimage.label(binary)

        # 移除小区域
        for j in range(1, num_features + 1):
            component = labeled == j
            if component.sum() < min_size or rain1[component].max() < 5:
                labeled[component] = 0
        # plt.imshow(binary)
        # plt.title(i)
        # plt.show()
        # 处理每个连通区域
        for j in range(1, num_features + 1):
            if (labeled == j).sum() == 0:
                continue
            mask = (labeled == j).astype(int)
            # plt.imshow(mask)
            # plt.show() 
            # print(j)
            # print(i,rain_num)
            if rain_num == 0:
                # 第一帧直接创建轨迹
                rain_mask.append([mask])
            else:
                # matched = False
                # # 只与前一帧匹配
                # for k in range(len(rain_mask)):
                #     if len(rain_mask[k]) <= rain_num:  # 确保有前一帧数据
                #         prev_mask = rain_mask[k][rain_num-1]
                #         overlap = (prev_mask * mask).sum()
                #         if overlap > 2:  # 与前一帧有足够重叠
                #             # print(np.sum(rain_mask[k][rain_num-1]),rain_num,i,j,k)
                #             rain_mask[k].append(mask)
                #             matched = True
                #             break
                max_overlap = 0
                max_mask = 0
                max_k = -1
                merge = []
                for k in range(len(rain_mask)):
                    prev_mask = rain_mask[k][rain_num-1]
                    overlap = (prev_mask * mask*image*image).sum()
                    # print(overlap)
                    if (overlap > 2):
                        merge.append([i,j,k])
                        if (len(rain_mask[k]) <= rain_num and max_overlap<overlap):
                            max_overlap=overlap
                            max_mask = mask
                            max_k = k
                # print(merge)
                if max_k != -1:
                    rain_mask[max_k].append(max_mask)

                if max_k ==-1:
                    # 创建新轨迹，但前面所有帧都是0（新出现的目标）
                    new_track = [np.zeros_like(mask) for _ in range(rain_num)]
                    new_track.append(mask)
                    rain_mask.append(new_track)


        # 为所有轨迹补齐当前帧（消失的目标补0）
        for k in range(len(rain_mask)):
            if len(rain_mask[k]) < rain_num + 1:
                rain_mask[k].append(np.zeros_like(rain_mask[k][0]))

        rain_num += 1

    return rain_mask


# In[17]:


import numpy as np
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
from netCDF4 import Dataset
from wrf import getvar, latlon_coords, to_np
from matplotlib.colors import ListedColormap, BoundaryNorm
import cmaps

# ==================== 第一部分：数据准备 ====================

aerosol_types = ['MIN', '025', 'AVE', '075', 'MAX']
labels = ['(a)', '(b)', '(c)', '(d)', '(e)']

# 存储所有情景的数据 - 现在包含经纬度坐标
all_rain_data = []      # 降雨数据 (150, 200)
all_lons_data = []      # 对应经度 (150, 200) - 关键修复
all_lats_data = []      # 对应纬度 (150, 200) - 关键修复
all_tracks_data = []    # 轨迹数据

rec_x_start = 130
rec_y_start = 20
rec_x_len = 200
rec_y_len = 150

for aerosol in aerosol_types:
    # ---- 读取数据 ----
    folder_path = 'E:\\wrfout\\aerosol%s\\' % (aerosol)
    matching_files = find_file(aerosol)

    ncfile_path = folder_path + matching_files[144]
    ncfile = Dataset(ncfile_path)
    rain = getvar(ncfile, 'RAINNC')
    pa = getvar(ncfile, 'P_HYD')
    lats_full, lons_full = latlon_coords(pa)  # 原始大范围的经纬度

    ncfile_path = folder_path + matching_files[90]
    ncfile = Dataset(ncfile_path)
    rain = rain - getvar(ncfile, 'RAINNC')

    # ---- 空间裁剪（数据+坐标同步裁剪）----
    rain_crop = rain[rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len][::-1, ::]
    lats_crop = lats_full[rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len][::-1, ::]
    lons_crop = lons_full[rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len][::-1, ::]

    # ---- 轨迹计算 ----
    rain_mask = create_mask(aerosol)
    rain_mask1 = np.array(rain_mask)

    tracks = []
    black_line = [[5], [12, 11, 6, 9, 2, 7, 8, 3, 10], [2], [1], [5]]
    aerosol_idx = aerosol_types.index(aerosol)
    special_indices = black_line[aerosol_idx]

    jj = 0
    for j in range(len(rain_mask1)):
        aa = np.mean(rain_mask1[j, :, :, :], axis=(1, 2))
        aa = aa[aa > 0]
        if len(aa) < 4:
            continue

        pos = []
        posi = []
        pos_flg2 = True

        for i in range(55):
            a = rain_mask1[j, i, :, :]
            if np.sum(a) == 0:
                continue
            if pos_flg2:
                pos_flg2 = False
            if np.sum(a) != 0:
                coord = tuple(map(int, centroid(a)))
                # 使用裁剪后的坐标数组
                pos.append((float(lats_crop[coord]), float(lons_crop[coord])))
                posi.append(i)

        if len(pos) > 0:
            is_special = jj in special_indices
            tracks.append({
                'index': jj,
                'positions': np.array(pos),
                'times': np.array(posi),
                'is_special': is_special,
                'linestyle_idx': j % 3,
                'marker_idx': j % 2,
                'color_idx': j % 5
            })
            jj += 1

    # 保存数据 - 注意现在保存的是裁剪后的坐标
    all_rain_data.append(rain_crop)
    all_lats_data.append(lats_crop)  # 存储裁剪后的纬度
    all_lons_data.append(lons_crop)  # 存储裁剪后的经度
    all_tracks_data.append(tracks)


# In[76]:


from matplotlib.gridspec import GridSpec

colors = ["#4d7dbd", "#5d9ae0", "#6dc8f9", "#6da76d", "#99d399"]
linestyles = ['-', '--', ':']
markers = ['s', 'o']

levels=[0,1,10,25,50,100,250,5000]
cmap_colors = [
    '#ffffff',
    '#edfac2',
    '#99f0b2',
    '#53bd9f',
    '#3296b4',
    '#0570b0',
    '#0a1f96',
]
cmap = ListedColormap(cmap_colors)
norm = BoundaryNorm(levels, ncolors=cmap.N, clip=True)

cm = 1/2.54
fig = plt.figure(figsize=(14*cm,15*cm), dpi=300)
# 使用GridSpec，3行2列，底部高度比例相同
gs = GridSpec(3, 2, figure=fig, height_ratios=[1, 1, 1], hspace=0.06, wspace=0.3)
last_scatter = None

for aerosol_i in range(len(aerosol_types)):
    # 判断子图位置
    if aerosol_i < 4:
        # 前4个保持2x2布局
        row = aerosol_i // 2
        col = aerosol_i % 2
        ax = fig.add_subplot(gs[row, col], projection=ccrs.PlateCarree())
    else:
        # 图e（第5个）放在底部居中：跨越两列后再调整位置
        ax = fig.add_subplot(gs[2, :], projection=ccrs.PlateCarree())
        # 调整位置使其居中显示（不占据整行）
        pos = ax.get_position()
        # 设置新宽度为0.4（大约是单个子图的宽度），水平居中
        new_width = 0.4
        new_x0 = 0.5 - new_width / 2  # 居中
        ax.set_position([new_x0, pos.y0-0.01, new_width, pos.height])

    rain = all_rain_data[aerosol_i]
    lats = all_lats_data[aerosol_i]
    lons = all_lons_data[aerosol_i]
    tracks = all_tracks_data[aerosol_i]

    # 绘制降雨填充等值线
    contourf = ax.contourf(lons, lats, rain,
                          levels=levels,
                          cmap=cmap,
                          norm=norm,
                          extend='neither',
                          alpha=0.3,
                          transform=ccrs.PlateCarree())

    # 绘制所有轨迹
    for track in tracks:
        if track['is_special']:
            linestyle = linestyles[track['linestyle_idx']]
            linewidth = 2
            color = 'black'
            text_color = 'red'
            s = 5
            fontsize = 9
            fontweight = 'heavy'
        else:
            linestyle = linestyles[track['linestyle_idx']]
            linewidth = 1
            color = colors[track['color_idx']]
            text_color = 'black'
            s = 2
            fontsize = 4
            fontweight = 'normal'

        first_pos = track['positions'][0]
        plt.text(first_pos[1] - 0.02, first_pos[0] - 0.02, 
                str(track['index']), 
                fontsize=fontsize, ha='center', va='center',
                color=text_color, fontweight=fontweight, zorder=4)

        ax.plot(track['positions'][:, 1], track['positions'][:, 0],
               color=color, marker='', linestyle=linestyle, 
               linewidth=linewidth, zorder=2)

        last_scatter = ax.scatter(track['positions'][:, 1], track['positions'][:, 0],
                                 c=track['times'] * 3,
                                 marker=markers[track['marker_idx']], 
                                 cmap=cmaps.WhBlGrYeRe,
                                 vmin=10, vmax=57*3, s=s, zorder=3,
                                 edgecolor='black', linewidth=0.5)

    # 添加地图要素
    ax = add_shp(ax)
    ax = add_gridLine(ax)

    xlim = (112.1,114)
    ylim = (21.58,22.9)
    ax.set_xlim(xlim)  # 设置经度范围
    ax.set_ylim(ylim)  # 设置纬度范围

    ax.text(0.05, 0.96, labels[aerosol_i], transform=ax.transAxes,
           fontsize=10, fontweight='normal', va='top', ha='left',
           bbox=dict(boxstyle='round,pad=0.3', facecolor='white', 
                    alpha=0.8, edgecolor='none'))

# 添加色标
if last_scatter is not None:
    cbar_ax = fig.add_axes([0.15, 0.05, 0.7, 0.01])
    cbar = plt.colorbar(last_scatter, cax=cbar_ax, orientation='horizontal')
    cbar.set_label('Time(min)', fontsize=10)

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图7.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.05)           # 关键：边距设为0


plt.show()


# In[ ]:




