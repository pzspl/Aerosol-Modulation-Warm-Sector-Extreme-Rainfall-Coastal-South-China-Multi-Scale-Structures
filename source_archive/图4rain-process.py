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
import matplotlib.patches  as patches

import matplotlib.pyplot as plt
import numpy as np
import matplotlib.dates as mdates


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


aerosol = 'MIN'
matching_files = find_file(aerosol)


# In[4]:


rec_x_start = 150
rec_y_start = 40
rec_x_len   = 175
rec_y_len   = 110


# In[5]:


import cmaps
import matplotlib

levels=[0,1,10,25,50,100,250,5000]
norm = BoundaryNorm(levels, ncolors=8)
cmap_colors = ['#ffffff','#a2cd5a','#228b22','#4169e2','#0000fe','#fea500','#fe0000']

cmap = ListedColormap(cmap_colors) 

# 设置中文字体
plt.rcParams['font.sans-serif'] = ['SimHei']  # 使用Matplotlib自带的中文字体
plt.rcParams['axes.unicode_minus'] = False  # 正确显示负号
# cmap = 'jet'
# matplotlib.use('agg') # 设置使用 AGG 后端加速渲染
matplotlib.use('module://matplotlib_inline.backend_inline') # 设置使用 ipython网页端渲染
aerosol_name = ['MIN','025','AVE','075','MAX']
aerosol_l = [[] for _ in aerosol_name]
times = []

for i in range(60,145):
    print(i)
    for j,aerosol in enumerate(aerosol_name):
        folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol)
        ncfile_path = folder_path+matching_files[i]
        ncfile = Dataset(ncfile_path)
        rain  = getvar(ncfile,'RAINNC')[rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len]
        ncfile_path = folder_path+matching_files[i-1]
        ncfile = Dataset(ncfile_path)
        rain  = rain-(getvar(ncfile,'RAINNC')[rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len])
        aerosol_l[j].append(to_np(rain).sum())
    folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol)
    ncfile_path = folder_path+matching_files[i]
    ncfile = Dataset(ncfile_path)
    Time   = to_np(getvar(ncfile,'Times'))
    times.append(Time)


# In[6]:


# 指定文件夹路径
folder_path = r'<LOCAL_DATA_ROOT>\TNF\TNF'
# 正则表达式匹配模式
pattern = re.compile(r'METEO_SURF_2022.*')
# 列出文件夹中的所有文件和文件夹
files_and_dirs = os.listdir(folder_path)
# 筛选出符合正则表达式模式的文件名
matching_files = [file for file in files_and_dirs if pattern.match(file)]


# In[7]:


rain_list = []
for i in matching_files:

    file_name = folder_path+"\\"+i

    lons = []
    lats = []
    rain = []
    with open(file_name, 'r', encoding='utf-8') as file:
        for i,line in enumerate(file):
            # 移除行尾换行符并分割数据
            data_parts = line.strip().split()
            if i > 0 and float(data_parts[3]) != 9999 and float(data_parts[1])> 21 and float(data_parts[1])< 23 and float(data_parts[2])> 112 and float(data_parts[2])< 114:
                lats.append(float(data_parts[1]))
                lons.append(float(data_parts[2]))
                rain.append(float(data_parts[3]))

    rain_list.append(np.mean(rain))
rain_list = np.array(rain_list)  


# In[ ]:





# In[8]:


import numpy as np
from scipy.interpolate import interp1d

y = np.array(rain_list)
x = np.arange(0, len(rain_list/3),1)

f = interp1d(x, y, kind='linear')
x_new = np.linspace(0, 48, 48*3)
y_new = f(x_new)
print(y_new)


# In[ ]:





# In[18]:


# colors = [
#     '#0072B2',  # 深蓝 (MIN) - 色盲友好蓝
#     '#56B4E9',  # 天蓝 (025) - 浅蓝，亮度高
#     '#009E73',  # 青绿 (AVE) - 中性，色盲可辨
#     '#E69F00',  # 橙黄 (075) - 与蓝对比强烈
#     '#D55E00'   # 深橙/红 (MAX) - 最深，亮度低
# ]

colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]

cm = 1/2.54
fig = plt.figure(figsize=(14*cm, 6*cm), dpi=300)
ax = plt.gca()  # 获取当前坐标轴

# 添加纵向阴影区域
# 示例：为特定时间段添加阴影（请根据你的实际时间修改）
shadow_start = times[39]  # 阴影开始时间，示例使用第10个时间点
shadow_end = times[63]    # 阴影结束时间，示例使用第20个时间点
ax.axvspan(shadow_start, shadow_end, alpha=0.1, color='red')

shadow_start = times[63]  # 阴影开始时间，示例使用第10个时间点
shadow_end = times[84]    # 阴影结束时间，示例使用第20个时间点
ax.axvspan(shadow_start, shadow_end, alpha=0.1, color='blue')

# 或者添加多个阴影区域
# shadow_regions = [(times[5], times[10]), (times[15], times[20])]  # 多个时段
# for start, end in shadow_regions:
#     ax.axvspan(start, end, alpha=0.2, color='gray')

for i, name in enumerate(aerosol_l):
    plt.plot(times, 3*np.array(aerosol_l[i])/(rec_x_len*rec_y_len), 
             label=aerosol_name[i], color=colors[i], linewidth=1.8)  
jj = 30
plt.plot(times, y_new[jj:jj+85]*1.1, 
             label='OBS', color=colors[5], linewidth=2)  
# 自定义时间刻度
ax.xaxis.set_major_locator(mdates.HourLocator(interval=6))
ax.xaxis.set_major_formatter(mdates.DateFormatter('%d:%H'))

plt.ylim(-0.1, 10.5)
plt.xlim(times[0], times[-1])
plt.xticks(fontsize=10, fontweight='normal')
plt.yticks(fontsize=10, fontweight='bold')
plt.xlabel('Time(Day:Hour)', fontsize=10)
plt.ylabel('Rainrate(mm h$^{-1}$)', fontsize=10)
ax.set_aspect(0.05) 
# 如果有阴影标签，确保图例显示
plt.legend(fontsize=10, 
           labelspacing=0.2,
           edgecolor='none',
           handlelength=1.0,
           facecolor='none',
           loc='upper right', bbox_to_anchor=(0.2, 1)) 

plt.savefig(r'<LOCAL_DATA_ROOT>\开题报告\稿子2\初稿\3-23\初稿图片\图4.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0

plt.show()


# In[ ]:


times


# In[ ]:




