#!/usr/bin/env python
# coding: utf-8

# In[1]:


import numpy as np
import matplotlib.pyplot as plt
import matplotlib.patches  as patches
import os
import re
from wrf                    import (to_np, getvar, smooth2d, get_cartopy, cartopy_xlim,
                                    cartopy_ylim, latlon_coords, interplevel)
from netCDF4                import Dataset
import cmaps
from scipy.ndimage import gaussian_filter
from cartopy.feature        import ShapelyFeature
from cartopy.io.shapereader import Reader
import cartopy.crs         as ccrs
import matplotlib.ticker as mticker
from cartopy.mpl.gridliner  import LATITUDE_FORMATTER, LONGITUDE_FORMATTER
from matplotlib.patches import Polygon

import wrf
wrf.omp_set_num_threads(15)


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


def add_gridLine(ax):

    x = np.arange(69, 140, 1)
    y = np.arange(15, 55, 1)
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



# In[4]:


def fft2d(image,name=1):

    rec_x_start = 150
    rec_y_start = 40
    rec_x_len   = 175
    rec_y_len   = 110

    # 2. 进行二维傅里叶变换
    image = image
    f_image = np.fft.fft2(image)
    fshift = np.fft.fftshift(f_image)

    # 3. 应用滤波器
    def low_pass_filter(shape, cutoff_frequency):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return radius <= cutoff_frequency

    def mid_pass_filter(shape, cutoff_frequency1,cutoff_frequency2):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return (radius >= cutoff_frequency1) & (radius <= cutoff_frequency2)

    def high_pass_filter(shape, cutoff_frequency1,cutoff_frequency2):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return (radius >= cutoff_frequency1) & (radius <= cutoff_frequency2)

    cutoff_frequency_low  = 6
    cutoff_frequency_mid = 24
    cutoff_frequency_high = 180
    low_filter_mask = low_pass_filter(fshift.shape, cutoff_frequency_low)
    low_fshift_filtered = fshift * low_filter_mask

    mid_filter_mask = mid_pass_filter(fshift.shape, cutoff_frequency_low, cutoff_frequency_mid)
    mid_fshift_filtered = fshift * mid_filter_mask

    high_filter_mask = high_pass_filter(fshift.shape, cutoff_frequency_mid, cutoff_frequency_high)
    high_fshift_filtered = fshift * high_filter_mask

    # 4. 进行逆傅里叶变换
    ifshift = np.fft.ifftshift(low_fshift_filtered)
    low_filtered_image = np.fft.ifft2(ifshift)

    ifshift = np.fft.ifftshift(mid_fshift_filtered)
    mid_filtered_image = np.fft.ifft2(ifshift)

    ifshift = np.fft.ifftshift(high_fshift_filtered)
    high_filtered_image = np.fft.ifft2(ifshift)

    fft_list = np.array([image,low_filtered_image.real,mid_filtered_image.real,high_filtered_image.real])
    fft_list = fft_list

    return fft_list


# In[5]:


aerosol_level = 'MIN'
matching_files = find_file(aerosol_level)


# In[6]:


def fft2d(image,name=1):

    rec_x_start = 150
    rec_y_start = 40
    rec_x_len   = 175
    rec_y_len   = 110

    # 2. 进行二维傅里叶变换
    image = image
    f_image = np.fft.fft2(image)
    fshift = np.fft.fftshift(f_image)

    # 3. 应用滤波器
    def low_pass_filter(shape, cutoff_frequency):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return radius <= cutoff_frequency

    def mid_pass_filter(shape, cutoff_frequency1,cutoff_frequency2):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return (radius >= cutoff_frequency1) & (radius <= cutoff_frequency2)

    def high_pass_filter(shape, cutoff_frequency1,cutoff_frequency2):
        x = np.linspace(-shape[1]//2, shape[1]//2, shape[1])
        y = np.linspace(-shape[0]//2, shape[0]//2, shape[0])
        x, y = np.meshgrid(x, y)
        radius = np.sqrt(x**2 + y**2)
        return (radius >= cutoff_frequency1) & (radius <= cutoff_frequency2)

    cutoff_frequency_low  = 6
    cutoff_frequency_mid = 24
    cutoff_frequency_high = 180
    low_filter_mask = low_pass_filter(fshift.shape, cutoff_frequency_low)
    low_fshift_filtered = fshift * low_filter_mask

    mid_filter_mask = mid_pass_filter(fshift.shape, cutoff_frequency_low, cutoff_frequency_mid)
    mid_fshift_filtered = fshift * mid_filter_mask

    high_filter_mask = high_pass_filter(fshift.shape, cutoff_frequency_mid, cutoff_frequency_high)
    high_fshift_filtered = fshift * high_filter_mask

    # 4. 进行逆傅里叶变换
    ifshift = np.fft.ifftshift(low_fshift_filtered)
    low_filtered_image = np.fft.ifft2(ifshift)

    ifshift = np.fft.ifftshift(mid_fshift_filtered)
    mid_filtered_image = np.fft.ifft2(ifshift)

    ifshift = np.fft.ifftshift(high_fshift_filtered)
    high_filtered_image = np.fft.ifft2(ifshift)

    fft_list = np.array([image,low_filtered_image.real,mid_filtered_image.real,high_filtered_image.real])
    fft_list = fft_list

    return fft_list


# In[7]:


rec_x_start = 150
rec_y_start = 40
rec_x_len   = 175
rec_y_len   = 110


# In[8]:


def integrate_Trapezoidal(x,dy):
    #梯形积分
    x1 = x
    x2 = x
    x1[0,:,:]  = 0
    x1[-1,:,:] = 0
    result = np.sum(((x1+x2)*dy/2),axis=0)
    # result = np.sum(x*dy,axis=0)
    return result


# In[9]:


rec_x_start = 190
rec_y_start = 30
rec_x_len   = 135
rec_y_len   = 110
q_list = ['QRAIN','QSNOW','QGRAUP','QCLOUD','QICE']
aerosol_fft_list = []
for aerosol_level in ['MIN','025','AVE','075','MAX']:
    fft_list = []
    for i in range(90,145):
        folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol_level)
        ncfile_path = folder_path+matching_files[i]
        ncfile = Dataset(ncfile_path)
        arr_p  = getvar(ncfile,'P_HYD' )  #气压/Pa
        lats, lons = latlon_coords(arr_p)
        p_top  = getvar(ncfile,'P_TOP')#顶层气压
        matrix_shape = arr_p.shape
        p_top = np.full((matrix_shape[1],matrix_shape[2]),p_top)
        arr_p_diff = -np.diff(np.insert(arr_p, arr_p.shape[0], p_top, axis=0),axis=0)

        var1 = 0
        for i,varName in enumerate(q_list):
            var  = getvar(ncfile,varName)
            var1 = var1+integrate_Trapezoidal(var,arr_p_diff)/9.8
        fft = fft2d(var1,i)
        fft[fft<2] = 0
        fft = [np.mean(fft[i][rec_y_start:rec_y_start+rec_y_len, rec_x_start:rec_x_start+rec_x_len]) for i in range(1,4)]
        fft_list.append(fft)
    aerosol_fft_list.append(fft_list)


# In[10]:


ll = aerosol_fft_list


# In[11]:


import matplotlib.dates as mdates
from datetime import datetime, timedelta
from matplotlib.ticker import FormatStrFormatter
from matplotlib.transforms import Bbox


colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]
labels = ['MIN','025','AVE','075','MAX']
titles = ['(a)', '(b)', '(c)', '(d)','(e)']
cm = 1/2.54
font_size = 9
figure_width_cm = 9.0
figure_height_cm = 14.0


# 创建时间序列：从10日18时到11日12时，每20分钟一个点
start_time = datetime(2024, 1, 10, 18, 0)  # 假设是2024年1月10日，可根据实际情况调整年份和月份
end_time = datetime(2024, 1, 11, 12, 0)
time_points = []
current_time = start_time
while current_time <= end_time:
    time_points.append(current_time)
    current_time += timedelta(minutes=20)

# 与图4保持一致的两个分析时段：红色为第一时段，蓝色为第二时段。
shadow_regions = [
    (datetime(2024, 1, 10, 21, 0), datetime(2024, 1, 11, 5, 0), '#f08080'),
    (datetime(2024, 1, 11, 5, 0), datetime(2024, 1, 11, 12, 0), '#8080e8'),
]

output_dir = r'D:/开题报告/稿子2/初稿/8-6'
os.makedirs(output_dir, exist_ok=True)
fig = plt.figure(figsize=(figure_width_cm*cm, figure_height_cm*cm), dpi=300)
for j in range(3):
    ax = fig.add_subplot(3, 1, j+1)
    # 阴影先绘制，确保曲线和文字始终清晰可见
    for shadow_start, shadow_end, shadow_color in shadow_regions:
        ax.axvspan(shadow_start, shadow_end, color=shadow_color, alpha=0.12,
                   linewidth=0, zorder=0)
    ax.axvline(datetime(2024, 1, 11, 5, 0), color='gray', linewidth=0.8,
               alpha=0.85, zorder=1)

    for i in range(5):
        arr = np.array(aerosol_fft_list)[i,:,j]
        window_size = 3
        arr = np.convolve(arr, np.ones(window_size)/window_size, mode='valid')

        # 由于卷积后数组长度减少，需要相应调整时间点
        adjusted_time_points = time_points[window_size//2:len(time_points)-window_size//2]

        ax.plot(adjusted_time_points, arr, label=labels[i], linewidth=2,color=colors[i])

    ax.text(0.95, 0.95, titles[j], transform=ax.transAxes, 
            fontsize=font_size, fontweight='normal', va='top', ha='right',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))

    ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))

    if j == 2:
        ax.set_xlabel('Time(Day:Hour)', fontsize=font_size)
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=4))
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%d:%H'))
    else:
        ax.xaxis.set_major_locator(mdates.HourLocator(interval=4))
        ax.xaxis.set_major_formatter(mdates.DateFormatter('%d:%H'))
        ax.xaxis.set_ticklabels([])


    ax.tick_params(axis='both',           # 'x', 'y', 或 'both'
                   which='major',         # 'major', 'minor', 或 'both'
                   direction='out',       # 刻度方向：'in', 'out', 'inout'
                   length=3,              # 刻度线长度（点数）
                   width=1.0,             # 刻度线宽度
                   colors='black',        # 刻度线颜色
                   labelsize=font_size,    # 刻度标签字体大小
                   labelrotation=0)       # 标签旋转角度
    if j == 1:
        ax.set_ylabel('Spectral Power(kg$^2$m$^{-4}$)', fontsize=font_size)
    ax.legend(fontsize=font_size, 
               labelspacing=0.2,
               edgecolor='none',
               handlelength=1.0,
               facecolor='none',
               loc='upper right', bbox_to_anchor=(0.27, 1.05))  
plt.xticks(fontsize=font_size, fontweight='normal')  # 注意：这是plt，不是ax
plt.yticks(fontsize=font_size, fontweight='normal')
fig.align_ylabels()
# 固定最终输出宽度为9 cm；纵向仍按内容紧凑裁切。
fig.canvas.draw()
tight_bbox = fig.get_tightbbox(fig.canvas.get_renderer())
vertical_pad_inches = 0.02
fixed_width_bbox = Bbox.from_extents(
    0, tight_bbox.y0 - vertical_pad_inches,
    figure_width_cm * cm, tight_bbox.y1 + vertical_pad_inches
)
plt.savefig(os.path.join(output_dir, '图6_分时段标注.png'), 
            dpi=300,
            bbox_inches=fixed_width_bbox,
            pad_inches=0)
plt.savefig(os.path.join(output_dir, '图6_分时段标注.svg'), 
            dpi=300,
            bbox_inches=fixed_width_bbox,
            pad_inches=0)
plt.show()


# In[ ]:





# In[ ]:




