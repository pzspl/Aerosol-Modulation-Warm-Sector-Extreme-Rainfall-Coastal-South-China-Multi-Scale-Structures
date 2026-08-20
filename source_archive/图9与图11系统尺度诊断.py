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

wrf.omp_set_num_threads(8)


# In[2]:


aerosol_arr_ps_list = np.load(r'<NPY_ROOT>\aerosol_arr_ps_list.npy')
aerosol_mic_list    = np.load(r'<NPY_ROOT>\aerosol_mic_list   .npy'   )
aerosol_Qphi_list   = np.load(r'<NPY_ROOT>\aerosol_Qphi_list  .npy'  )
aerosol_Qdiv_list   = np.load(r'<NPY_ROOT>\aerosol_Qdiv_list  .npy'  )
aerosol_micold_list = np.load(r'<NPY_ROOT>\aerosol_micold_list.npy')
aerosol_dnmold_list = np.load(r'<NPY_ROOT>\aerosol_dnmold_list.npy')


# In[7]:


import numpy as np
import matplotlib.pyplot as plt

# 初始化参数
X_wid = [0]
for i in range(1, 10):
    X_wid.extend([-i*0.12, i*0.12])  # 改为 0.25 间隔

def plot_bar(axs, i, loc, data1, label, colors, pie_size=0.06, pie_top=0.1):
    data1 = data1 * 3  # 单位转换

    n_groups = 5
    n_categories = len(data1) - 1
    x = np.arange(n_categories)
    bar_width = 0.12

    # 收集handles用于后续统一图例
    handles = []


    pos_x = np.sort([X_wid[j] - 1 for j in range(len(data1))])
    pos = [-0.24,-0.12,0,0.12,0.24]

    # 绘制条形图
    for j in range(len(data1)):
        if i == 1:
            # 给 bar0 和 bar1 添加黑色边框
            bar0 = axs[loc, 0].bar(i + pos_x[j], np.mean(data1[j][10:30]), 
                                   width=bar_width, label=label[j], color=colors[j], 
                                   edgecolor='black', linewidth=0.5)
            bar1 = axs[loc, 1].bar(i + pos_x[j], np.mean(data1[j][30:50]), 
                                   width=bar_width, label=label[j], color=colors[j], 
                                   edgecolor='black', linewidth=0.5)
            handles.append(bar0)
        else:
            # 给其余 bar 添加黑色边框
            axs[loc, 0].bar(i + pos_x[j], np.mean(data1[j][10:30]), 
                            width=bar_width, color=colors[j], 
                            edgecolor='black', linewidth=0.5)
            axs[loc, 1].bar(i + pos_x[j], np.mean(data1[j][30:50]), 
                            width=bar_width, color=colors[j], 
                            edgecolor='black', linewidth=0.5)

        axs[loc, 0].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
        axs[loc, 1].axhline(y=0, color='black', linewidth=0.3, linestyle='-')

    return axs

def plot_plot_set(axs, loc, P, label, marker, colors, ylim=(-3, 2), mfc='none', show_legend=True):
    line1 = axs[loc, 0].plot([i for i in range(4)], P[0], marker=marker, 
                             color=colors, linewidth=1, markersize=3, mfc=mfc,markeredgewidth=0.5)    
    line2 = axs[loc, 1].plot([i for i in range(4)], P[1], marker=marker, color=colors, linewidth=1, 
                             markersize=3, label=label, mfc=mfc,markeredgewidth=0.5)  

    # 只在需要时显示折线图例，放置在右侧子图的外部
    if show_legend:
        axs[loc, 1].legend(bbox_to_anchor=(1.02, 0.5), loc='center left',
                          borderaxespad=0, frameon=False,
                          handlelength=0.8,
                          handletextpad=0.3,
                          numpoints=1,
                          fontsize=10)

    axs[loc, 1].tick_params(axis='y', labelleft=False)
    axs[loc, 0].set_ylim(ylim)
    axs[loc, 1].set_ylim(ylim)
    axs[loc, 0].set_xlim(-0.4, 3.3)
    axs[loc, 1].set_xlim(-0.4, 3.3)
    return axs


# In[8]:


# 创建 3×2 图形
cm = 1/2.54
fig, axs = plt.subplots(3, 2, figsize=(14*cm, 12*cm), dpi=300)  # 稍微加宽以容纳图例，增加高度

# ===== 第1行：辐射相关 (原第一组图第一行) =====
labels = ['25%', 'AVE', '75%', 'MAX']
labels = ['25%', 'AVE', '75%', 'MAX']
colors1 = ['#FF19E6', '#FF5DA2', '#FFA25D', '#FFE618']
colors2 = ['#198C66', '#E6F266']
colors3 = ['#0019F2', '#005DD0', '#00A2AE', '#00E68C']
line1C = 'black'
line2C = '#FF19E6'
line3C = '#198C66'

for i in range(1, 5):
    label = ['$\:\, \Delta \, R_{gen}$', '-$\Delta \, R_{loss}$', '$\:\, \Delta \, R_{adv}$', '-$\Delta \, \partial R/\partial t$']

    data1 = [aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+
             aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-
             aerosol_mic_list[i,10,::], aerosol_mic_list[i,11,::], aerosol_Qdiv_list[i,0,::], aerosol_Qphi_list[i,0,::]]
    data0 = [aerosol_mic_list[0,0,::]+aerosol_mic_list[0,1,::]+aerosol_mic_list[0,2,::]+aerosol_mic_list[0,3,::]-aerosol_mic_list[0,4,::]+
             aerosol_mic_list[0,5,::]+aerosol_mic_list[0,6,::]-aerosol_mic_list[0,7,::]-aerosol_mic_list[0,8,::]-aerosol_mic_list[0,9,::]-
             aerosol_mic_list[0,10,::], aerosol_mic_list[0,11,::], aerosol_Qdiv_list[0,0,::], aerosol_Qphi_list[0,0,::]]
    data1 = np.array(data1) - np.array(data0)

    # 第1行：去掉左上角图例，将 show_legend 改为 False
    plot_bar(axs, i, 0, data1, label, colors1)

# 第1行折线图（△P）
P = np.array([(np.mean(aerosol_arr_ps_list[::,10:30],axis=1)-np.mean(aerosol_arr_ps_list[::,10:30],axis=1)[0])[1::],
     (np.mean(aerosol_arr_ps_list[::,30:50],axis=1)-np.mean(aerosol_arr_ps_list[::,30:50],axis=1)[0])[1::]])
plot_plot_set(axs, 0, P*3, '$\:\, \Delta \:P$', 'o', 'black', mfc=line1C, show_legend=True)


# ===== 第2行：冷雨相关 (原第一组图第二行) ==================================================================================
P = []
for i in range(0, 5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list[i,11,::]-aerosol_Qdiv_list[i,0,::]-aerosol_Qphi_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list[i,13,::]-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]+aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list[i,23,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list[i,31,::]+aerosol_mic_list[i,14,::]+aerosol_mic_list[i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]

    label = ['$\Delta \, R_{warm}$', '$\Delta \, R_{cold}$']


    if i == 0:
        data0 = [C*0.7, S+G+I]
        P0 = (C*0.7+S+G+I)
        continue

    P.append((C*0.7+S+G+I)-P0)
    data1 = [C*0.7, S+G+I]
    data1 = np.array(data1) - np.array(data0)

    # 第2行显示条形图图例（与第1行不同）
    plot_bar(axs, i, 1, data1, label, colors2)

P = np.array(P)
P = np.array([np.mean(P[:,10:30],axis=1), np.mean(P[:,30:50],axis=1)])
plot_plot_set(axs, 1, P*3, '$ \Delta \:P$', 's', 'black',mfc=line2C, show_legend=True)

# 设置第2行x轴标签
axs[1, 1].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')
axs[1, 0].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')

# ===== 第3行：暖雨/冷凝相关 (原第二组图) ================================================================================================
P = []
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list[i,11,::]-aerosol_Qdiv_list[i,0,::]-aerosol_Qphi_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list[i,13,::]-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]+aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list[i,23,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list[i,31,::]+aerosol_mic_list[i,14,::]+aerosol_mic_list[i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]

    label = ['$\:\, \Delta \: C_{cond}$', '-$\Delta \: C_{evap}$', '$\:\, \Delta \: C_{rim}$', '$\:\, \Delta \: C_{adv}$-$\partial C/\partial t$']

    if i == 0:
        data0 = [aerosol_mic_list[i,12,::], aerosol_mic_list[i,13,::], 
                 -aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-aerosol_mic_list[i,17,::],
                 aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
        data0 = np.array(data0)
        P0 = C * 0.7
        continue

    data1 = [aerosol_mic_list[i,12,::], aerosol_mic_list[i,13,::], 
             -aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-aerosol_mic_list[i,17,::],
             aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
    data1 = np.array(data1)
    data1 = data1 - data0
    data1 = data1 * 0.7
    P.append(C * 0.7 - P0)

    # 第3行显示条形图图例（与第1、2行不同）
    plot_bar(axs, i, 2, data1, label, colors3)

P = np.array(P) * 3
P = [np.mean(P[:,10:30], axis=1), np.mean(P[:,30:50], axis=1)]
plot_plot_set(axs, 2, P, '$\:\, \Delta \:R_{warm}$', 'o', 'black', mfc=line3C, show_legend=True)

# 设置第3行x轴标签
axs[2, 1].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')
axs[2, 0].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')

# ===== 统一格式设置 ===============================================================================================================
# 隐藏前两行的x轴标签（只保留第3行）
axs[0, 1].tick_params(axis='x', labelbottom=False)
axs[0, 0].tick_params(axis='x', labelbottom=False)
axs[1, 1].tick_params(axis='x', labelbottom=False)
axs[1, 0].tick_params(axis='x', labelbottom=False)

axs[1,0].set_ylabel('Mass budget difference(kg m$^{-2}$ h$^{-1}$)', fontsize=10)

# 调整子图间距（给顶部图例留出空间）
plt.subplots_adjust(wspace=0.08, hspace=0.12, top=0.95)

# 添加panel标签 (a)-(f)
labels_panel = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']
for i in range(3):
    for j in range(2):
        axs[i, j].text(0.05, 0.95, labels_panel[i*2+j], 
                      fontsize=10, fontweight='normal', va='top', ha='left',
                      transform=axs[i, j].transAxes,
                      bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图9.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图9.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距

plt.show()


# In[ ]:





# In[9]:


# 创建 3×2 图形
cm = 1/2.54
fig, axs = plt.subplots(3, 2, figsize=(14*cm, 12*cm), dpi=300)  # 仅调整尺寸和dpi

# ===== 第1行：冷雨收支 - 雪/霰/冰贡献 =====
P = []
pie_size = 0.045
ylim = (-0.8,1)
pie_top = 0.03
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list[i,11,::]-aerosol_Qdiv_list[i,0,::]-aerosol_Qphi_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list[i,13,::]-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]+aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list[i,23,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list[i,31,::]+aerosol_mic_list[i,14,::]+aerosol_mic_list[i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]

    label = ['$\Delta \:R_{snow}$','$\Delta \:R_{grap}$','$\Delta \:R_{ice}$']
    labels = ['25%','AVE','75%','MAX']
    colors1 = ['#FF19E6', '#FF807F', '#FFE618']
    colors2 = ['#007F66', '#80BF66', '#FFFF66']
    colors3 = ['#0000FF', '#0080BF', '#00FF7F']
    line1C = '#E6F266'
    line2C = '#FF19E6'
    line3C = '#FF807F'

    if i == 0:
        data0 = [aerosol_mic_list[i,2,::]+aerosol_mic_list[i,4,::],aerosol_mic_list[i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::],I]
        data0 = np.array(data0)
        P0 = aerosol_mic_list[i,2,::]+aerosol_mic_list[i,4,::]+aerosol_mic_list[i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::]+I
        continue

    data1 = [aerosol_mic_list[i,2,::]+aerosol_mic_list[i,4,::],aerosol_mic_list[i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::],I]
    data1 = np.array(data1)
    data1 = data1-data0
    data1 = data1
    P.append(aerosol_mic_list[i,2,::]+aerosol_mic_list[i,4,::]+aerosol_mic_list[i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::]+I-P0)

    plot_bar(axs,i,0,data1,label,colors1,pie_size=pie_size,pie_top=0.06)
P = np.array(P)*3
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set(axs,0,P,'$\Delta \:R_{cold}$','o','black',mfc=line1C,ylim=(-1.3,1))

# ===== 第2行：雪收支项 =====
P = []
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list[i,11,::]-aerosol_Qdiv_list[i,0,::]-aerosol_Qphi_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list[i,13,::]-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]+aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list[i,23,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list[i,31,::]+aerosol_mic_list[i,14,::]+aerosol_mic_list[i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]
    label = ['$\Delta \:S_{rim}$','$\Delta \:S_{dep}$-$\Delta \:S_{sub}$','$\Delta \: S_{adv}$-$\partial S/\partial t$']
    labels = ['25%','AVE','75%','MAX']

    if i == 0:
        data0 = [aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::],
                 aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::],
                 aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,4,::]-S]
        data0 = np.array(data0)
        P0 = aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,4,::]
        continue

    data1 = [aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::],
             aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::],
             aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,4,::]-S]
    data1 = np.array(data1)
    data1 = data1-data0
    data1 = data1
    P.append(aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,4,::]-P0)

    plot_bar(axs,i,1,data1,label,colors2,pie_size=pie_size,pie_top=0.055)


P = np.array(P)*3
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set(axs,1,P,'$\Delta \:R_{snow}$','o','black',mfc=line2C,ylim=(-0.8,0.8))

# ===== 第3行：霰收支项 =====
P = []
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list[i,11,::]-aerosol_Qdiv_list[i,0,::]-aerosol_Qphi_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list[i,13,::]-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]+aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list[i,23,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list[i,31,::]+aerosol_mic_list[i,14,::]+aerosol_mic_list[i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]
    label = ['$\Delta \:G_{rim}$','$\Delta \:G_{dep}$-$\Delta \:G_{sub}$','$ \Delta \: G_{adv}$-$\partial G/\partial t$']
    labels = ['25%','AVE','75%','MAX']

    if i == 0:
        data0 = [aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::],
                 aerosol_mic_list[i,18,::]+aerosol_mic_list[i,19,::]+aerosol_mic_list[i,20,::],
                 aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,5,::]-G]
        data0 = np.array(data0)
        P0 = aerosol_mic_list  [i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::]
        continue

    data1 = [aerosol_mic_list[i,16,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+aerosol_mic_list[i,28,::],
             aerosol_mic_list[i,25,::]+aerosol_mic_list[i,26,::],
             aerosol_mic_list  [i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::]-G]
    data1 = np.array(data1)
    data1 = data1-data0
    data1 = data1
    P.append(aerosol_mic_list  [i,3,::]+aerosol_mic_list [i,5,::]+aerosol_mic_list [i,6,::]-P0)

    plot_bar(axs,i,2,data1,label,colors3,pie_size=pie_size,pie_top=0.05)


P = np.array(P)*3
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set(axs,2,P,'$\Delta \:R_{grap}$','o','black',mfc=line3C,ylim=(-0.8,0.8))

# ===== 统一格式设置（仅调整以下部分） =====
plt.subplots_adjust(wspace=0.08, hspace=0.12, top=0.95)  # 调整间距与txt1一致

axs[0,1].tick_params(axis='x', labelbottom=False)
axs[0,0].tick_params(axis='x', labelbottom=False)
axs[1,1].tick_params(axis='x', labelbottom=False)
axs[1,0].tick_params(axis='x', labelbottom=False)
axs[2,1].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')
axs[2,0].set_xticks([i for i in range(4)], labels, rotation=0, ha='center')

axs[1,0].set_ylabel('Mass budget difference(kg m$^{-2}$ h$^{-1}$)', fontsize=10)

labels_panel = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)']
for i in range(3):
    for j in range(2):
        idx = i * 2 + j
        axs[i, j].text(0.05, 0.95, labels_panel[idx],
                       transform=axs[i, j].transAxes,
                       fontsize=10, fontweight='normal',  # 与txt1一致：10号字、normal权重
                       va='top', ha='left',
                       bbox=dict(boxstyle='round,pad=0.3',
                                 facecolor='white', alpha=0.8,
                                 edgecolor='none'))

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图11.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图11.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距

plt.show()


# In[ ]:





# In[ ]:





# In[ ]:




