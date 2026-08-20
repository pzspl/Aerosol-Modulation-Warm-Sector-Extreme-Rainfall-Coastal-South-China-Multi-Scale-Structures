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
import matplotlib.dates as mdates
mpl.use('module://matplotlib_inline.backend_inline')


# In[2]:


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



# In[3]:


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


# In[4]:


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

# ==================== 数据处理函数 ====================
def calculate_stage_stats(rain_mask):
    """
    按阶段统计平均系统数量
    时次0-54对应55个时次（90-144）
    """
    n_times = 55
    n_periods = len(TIME_PERIODS)
    n_ranges = len(AREA_RANGES)

    # 初始化：每个时次每个面积范围的系统数量
    temporal_counts = np.zeros((n_times, n_ranges))

    # 遍历每个时次（0-54）
    for t in range(n_times):
        # 收集该时次所有存活系统的面积
        current_areas = []

        for track in rain_mask:
            # 确保该轨迹在当前时次有数据
            if t < len(track):
                mask = track[t]
                area = np.sum(mask)
                # 只统计实际存在的系统（面积>0）
                if area > 0:
                    current_areas.append(area)

        # 按面积范围分类统计数量
        for r, (low, high) in enumerate(AREA_RANGES):
            count = sum(1 for area in current_areas if low <= area < high)
            temporal_counts[t, r] = count

    # 按阶段计算平均值
    period_stats = np.zeros((n_periods, n_ranges))
    for p, (start, end, label) in enumerate(TIME_PERIODS):
        # 提取该阶段的时次（包含end）
        stage_data = temporal_counts[start:end+1, :]
        # 计算阶段平均值
        period_stats[p, :] = np.mean(stage_data, axis=0)

    return period_stats


# In[5]:


start_time = np.datetime64('2022-05-11T17:40')
end_time = np.datetime64('2022-05-12T12:00')

# 生成20分钟间隔的时间序列
time_range = np.arange(start_time, end_time, dtype='datetime64[20m]')

# 格式化为 "日:小时" 格式
formatted_times = [f"{t.astype('datetime64[D]').astype(object).day:02d}:{t.astype('datetime64[h]').astype(object).hour:02d}" 
                  for t in time_range]
formatted_times = np.array(formatted_times)


# In[6]:


import numpy as np
import matplotlib.pyplot as plt
from scipy import ndimage
import matplotlib.patches as mpatches

# ==================== 配置参数 ====================
rec_x_start = 130
rec_y_start = 20
rec_x_len = 200
rec_y_len = 150
aerosols = ['MIN', '025', 'AVE', '075', 'MAX']

# 面积范围定义（格点数）
AREA_RANGES = [(1, 250), (250, 500), (500, 10000), (1, 10000)]  # 对应 0-250, 250-500, 500-1000 km² 及总和
AREA_TITLES = ['<250 km²', '250-500 km²', '500-1000 km²', 'Total']

# 阶段划分（UTC 19:00-次日12:00，共55个时次 0-54）
# 触发(0-10), 发生(11-20), 发展(21-30), 维持(31-40), 消亡(41-54)
TIME_PERIODS = [
    (0, 10, 'Initiation'),      # 19:00-22:00
    (11, 20, 'Genesis'),        # 23:00-02:00  
    (21, 30, 'Development'),    # 03:00-06:00
    (31, 40, 'Mature'),         # 07:00-10:00
    (41, 54, 'Dissipation')     # 11:00-14:00
]

STAGE_LABELS = ['19-22', '22-01', '01-04', '04-08', '08-12']
COLORS = ['#2E86AB', '#A23B72', '#F18F01', '#C73E1D', '#6A994E']
cm = 1/2.54
fig, axes = plt.subplots(5, 4, figsize=(15*cm, 9.5*cm), dpi=300)

for row, aerosol in enumerate(aerosols):
    print(f"Processing {aerosol}...")
    rain_mask = create_mask(aerosol)
    period_stats = calculate_stage_stats(rain_mask)

    # 绘制4个面积范围
    for col in range(4):
        ax = axes[row, col]
        values = period_stats[:, col]
        x_pos = np.arange(len(TIME_PERIODS))

        # 绘制柱状图
        bars = ax.bar(x_pos, values, color=COLORS, alpha=0.85, 
                     edgecolor='black', linewidth=0.8, width=0.6)
        ax.set_ylim(0,11)

        # 添加数值标签
        for bar, val in zip(bars, values):
            if val > 0.05:
                ax.text(bar.get_x() + bar.get_width()/2., val + 0.1,
                       f'{val:.2f}', ha='center', va='bottom', fontsize=6,fontweight='bold')

        # 第一行标题
        if row == 0:
            ax.set_title(AREA_TITLES[col], fontsize=8, fontweight='normal', pad=5)

        # 第一列Y轴标签
        if col == 0:
            y_pos = [0,5,10]
            ax.set_yticks(y_pos)
            ax.set_yticklabels(y_pos,fontsize=8)
            ax.set_ylabel(f'{aerosol}', fontsize=8, fontweight='normal')
            max_val = np.max(period_stats[:, :])
        else:
            ax.set_yticks([0,5,10])
            ax.set_yticklabels([])


        # 最后一行X轴标签
        if row == 4:
            ax.set_xticks(x_pos)
            ax.set_xticklabels(STAGE_LABELS, rotation=45, ha='center', fontsize=8)
            ax.tick_params(axis='x', pad=2)
        else:
            ax.set_xticks(x_pos)
            ax.set_xticklabels([])



plt.tight_layout()
plt.subplots_adjust(top=0.998, bottom=0.15, hspace=0.1, wspace=0.1)
# 添加总轴标签（在 tight_layout 之前）
fig.supxlabel('Time Period', fontsize=8, fontweight='normal', y=0)
fig.supylabel('Average Number', fontsize=8, fontweight='normal', x=0)

plt.savefig(r'<LOCAL_DATA_ROOT>\开题报告\稿子2\初稿\3-23\初稿图片\图8.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0

plt.show()


# In[ ]:





# In[ ]:




