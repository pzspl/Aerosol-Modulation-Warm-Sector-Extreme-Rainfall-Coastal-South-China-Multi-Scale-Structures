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


aerosol_level = 'MIN'
matching_files = find_file(aerosol_level)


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

def integrate_Trapezoidal(x,dy):
    #梯形积分
    x1 = x
    x2 = x
    x1[0,:,:]  = 0
    x1[-1,:,:] = 0
    result = np.sum(((x1+x2)*dy/2),axis=0)
    # result = np.sum(x*dy,axis=0)
    return result

def intg_hgy(aerosol_level,i):
    folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol_level)
    ncfile_path = folder_path+matching_files[i]
    ncfile = Dataset(ncfile_path)
    arr_p  = getvar(ncfile,'P_HYD' )  #气压/Pa
    lats, lons = latlon_coords(arr_p)
    p_top  = getvar(ncfile,'P_TOP')#顶层气压
    ncfile_path = folder_path+matching_files[i-1]
    ncfile = Dataset(ncfile_path)
    matrix_shape = arr_p.shape
    p_top = np.full((matrix_shape[1],matrix_shape[2]),p_top)
    arr_p_diff = -np.diff(np.insert(arr_p, arr_p.shape[0], p_top, axis=0),axis=0)

    var1 = 0
    for j,varName in enumerate(q_list):
        var  = getvar(ncfile,varName)
        var1 = var1+integrate_Trapezoidal(var,arr_p_diff)/9.8
    var1 = np.array(var1)
    var1[var1<0] = 0

    return var1

def plot_crf(ax,aerosol_level,flag):

    if flag == 1:
        lats_start = [63, 76, 85, 57, 71]
        lats_end   = [73, 86, 95, 67, 81]
        lons_start = [191, 234, 262, 205, 228]
        lons_end   = [201, 244, 272, 215, 238]
    else:
        lats_start = [49, 69, 77, 79, 69]
        lats_end   = [59, 79, 87, 89, 79]
        lons_start = [235, 252, 270, 265, 248]
        lons_end   = [245, 262, 280, 275, 258]


    rect_lats = lats[lats_start[i]:lats_end[i],lons_start[i]:lons_end[i]]
    rect_lons = lons[lats_start[i]:lats_end[i],lons_start[i]:lons_end[i]]
    polygon_points = [
        (rect_lons[ 0, 0], rect_lats[ 0,0]),  # 点1
        (rect_lons[-1, 0], rect_lats[-1, 0]),  # 点2
        (rect_lons[-1,-1], rect_lats[-1,-1]),  # 点3
        (rect_lons[ 0,-1], rect_lats[ 0,-1])   # 点4
    ]
    polygon = Polygon(polygon_points, closed=True, 
                  edgecolor='blue', facecolor='none', linewidth=1, 
                  transform=ccrs.PlateCarree())


    shp_path = r'<LOCAL_DATA_ROOT>\china_SHP\省界_Project.shp'
    shape_feature = ShapelyFeature(
        Reader(shp_path).geometries(),
        ccrs.PlateCarree(),
        facecolor='none',
        edgecolor='black',
        linewidth=0.3
    )
    if flag ==1:
        labels = ['(a)MIN','(b)025','(c)AVE','(d)075','(e)MAX']
    if flag ==2:
        labels = ['(f)MIN','(g)025','(h)AVE','(i)075','(j)MAX']
    ax.add_feature(shape_feature)
    contourf = ax.contourf(lons,
                       lats,
                       fft_res,
                       levels=np.arange(0,500+0.1,50),
                       cmap=cmaps.MPL_afmhot_r[:-40],extend='both', )
    contour = ax.contour(lons,
                         lats,
                         rain,
                         levels=[100],
                         linewidths=0.8,
                         colors=['green','green'],
                         linestyles=['-'])
    ax.text(0.05, 0.96, labels[i], transform=ax.transAxes, 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))
    ax.add_patch(polygon)


    x = np.arange(70, 140, 0.5)
    y = np.arange(16, 55, 0.5)
    # 设置刻度参数 - 确保刻度线可见
    ax.set_xticks(x)#指定要显示的经纬度                      
    ax.set_yticks(y) 
    gl = ax.gridlines(
                  crs=ccrs.PlateCarree(),
                  draw_labels=True,
                  linewidth=0.5,
                  color='gray',
                  alpha=0.3,
                  linestyle='--',
                  xlocs=mticker.FixedLocator(np.arange(70, 140, 0.5)),  # 经度刻度
                  ylocs=mticker.FixedLocator(np.arange(0, 55, 0.5)),   # 纬度刻度
                  x_inline=False,  # 确保标签在坐标轴上
                  y_inline=False   # 确保标签在坐标轴上
              )

    # # 配置网格线标签位置
    # if aerosol_level == 'MAX':
    #     gl.top_labels = False
    #     gl.right_labels = False
    #     gl.left_labels = False
    #     gl.bottom_labels = True
    # else:
    #     gl.top_labels = False
    #     gl.right_labels = False
    #     gl.left_labels = False
    #     gl.bottom_labels = False

    # if flag == 1:
    #     gl.left_labels = True

    gl.top_labels = False
    gl.right_labels = False
    gl.left_labels = True
    gl.bottom_labels = True


    # 设置标签格式
    gl.xformatter = LONGITUDE_FORMATTER
    gl.yformatter = LATITUDE_FORMATTER
    gl.xlabel_style = {'size': 10, 'weight': 'normal'}
    gl.ylabel_style = {'size': 10, 'weight': 'normal'}


    ax.minorticks_on()

    # 设置次刻度参数 - 同样只显示刻度线，不显示标签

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
    ax.tick_params(
        axis='both',
        which='minor',
        direction='out',
        width=0.3,
        top=False,
        right=False
    )
    ax.set_aspect(0.85)
    # contour1 = plt.contour(to_np(T2_smooth), #等值线
    #                   levels=np.arange(0, 30, 1),
    #                   #levels=np.arange(0, 500, 25),   
    #                   colors='blue',
    #                   algorithm='threaded',
    #                   linewidths = 0.3)
    # plt.clabel(contour1, inline=True, fontsize=2,inline_spacing=5, fmt="%.1f")  # 可以通过 fmt 参数控制显示格式
    xlim = (112.299,113.801)
    ylim = (21.37,22.6)
    ax.set_xlim(xlim)  # 设置经度范围
    ax.set_ylim(ylim)  # 设置纬度范围

    return ax,contourf


# In[5]:


import matplotlib as mpl
#['MIN','025','AVE','075','MAX']
q_list = ['QRAIN','QSNOW','QGRAUP','QCLOUD','QICE']
# 设置字体大小和粗细
mpl.rcParams['font.size'] = 10
mpl.rcParams['axes.titleweight'] = 'normal'
mpl.rcParams['axes.labelweight'] = 'normal'
# mpl.use('agg') # 设置使用 AGG 后端加速渲染
mpl.use('module://matplotlib_inline.backend_inline')

#先提取经纬度数据
folder_path = 'E:\\wrfout\\aerosol%s\\'%("AVE")
ncfile_path = folder_path+matching_files[90]
ncfile = Dataset(ncfile_path)
arr_p  = getvar(ncfile,'P_HYD' )  #气压/Pa
lats, lons = latlon_coords(arr_p)

fft_aero1 = []
rain1 = []
for i,aerosol_level in enumerate(['MIN','025','AVE','075','MAX']):
    for j in range(90,120):
        print(j)
        var1 = intg_hgy(aerosol_level,j)
        if j == 90:
            fft_res = fft2d(var1,j)[3]**2
        else:
            fft_res += fft2d(var1,j)[3]**2

    folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol_level)
    matching_files = find_file(aerosol_level)
    ncfile_path = folder_path+matching_files[120]
    ncfile = Dataset(ncfile_path)
    rain   = getvar(ncfile,'RAINNC')
    ncfile_path = folder_path+matching_files[90]
    ncfile = Dataset(ncfile_path)
    rain   = rain-getvar(ncfile,'RAINNC')


    fft_aero1.append(fft_res) 
    rain1.append(rain)

fft_aero2 = []
rain2 = []
for i,aerosol_level in enumerate(['MIN','025','AVE','075','MAX']):

    for j in range(120,144):
        print(j)
        var1 = intg_hgy(aerosol_level,j)
        if j == 120:
            fft_res = fft2d(var1,j)[3]**2
        else:
            fft_res += fft2d(var1,j)[3]**2

    folder_path = 'E:\\wrfout\\aerosol%s\\'%(aerosol_level)
    matching_files = find_file(aerosol_level)
    ncfile_path = folder_path+matching_files[144]
    ncfile = Dataset(ncfile_path)
    rain   = getvar(ncfile,'RAINNC')
    ncfile_path = folder_path+matching_files[120]
    ncfile = Dataset(ncfile_path)
    rain   = rain-getvar(ncfile,'RAINNC')
    rain2.append(rain)

    fft_aero2.append(fft_res) 



# In[ ]:


cm = 1/2.54
fig = plt.figure(figsize=(16*cm, 28*cm), dpi=300)

flag = 1
for i,aerosol_level in enumerate(['MIN','025','AVE','075','MAX']):
    fft_res = fft_aero1[i]
    rain = rain1[i]
    ax = fig.add_subplot(5, 2,i*2+1, projection=ccrs.PlateCarree())
    ax,contourf = plot_crf(ax,aerosol_level,flag)

flag = 2

for i,aerosol_level in enumerate(['MIN','025','AVE','075','MAX']):
    fft_res = fft_aero2[i]
    rain = rain2[i]
    ax = fig.add_subplot(5, 2,i*2+2, projection=ccrs.PlateCarree())
    ax,contourf = plot_crf(ax,aerosol_level,flag)
cbar_ax = fig.add_axes([0.15, 0.12, 0.7, 0.01])  # [left, bottom, width, height]
cbar = plt.colorbar(contourf, ax=ax, cax=cbar_ax, orientation='horizontal')
cbar.ax.tick_params(labelsize=10)
cbar.set_label('Total PSD of convective-scale hydrometeors (kg² m⁻⁴)', fontsize=10, fontfamily='sans-serif')
plt.subplots_adjust(
    left=0.05,      # 较小左边距
    right=0.98,     # 为colorbar留出空间
    bottom=0.15,    # 为底部colorbar留出空间
    top=0.99,       # 较小顶边距
    wspace=0.1,    # 适中的水平间距
    hspace=0.15     # 较小的垂直间距
)
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图12.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.05)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图12.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距
plt.show()
plt.close()


# In[ ]:


cmaps.MPL_afmhot_r[:-40]


# In[ ]:




