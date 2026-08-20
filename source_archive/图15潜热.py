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
from scipy.ndimage import gaussian_filter1d
import numpy.ma as ma


wrf.omp_set_num_threads(8)


# In[2]:


# 初始化参数
X_wid = [0]
for i in range(1, 10):
    X_wid.extend([-i*0.12, i*0.12])  # 改为 0.25 间隔

def plot_bar(axs,i,loc,data1,label,colors,pie_size = 0.06,pie_top=0.1):
    n_groups = 5
    n_categories = len(data1)-1
    x = np.arange(n_categories)
    bar_width = 0.12

    pos_x = np.sort([X_wid[j] - 1 for j in range(len(data1))])
    pos = [-0.24,-0.12,0,0.12,0.24]

    for j in range(len(data1)):
        if i == 1:
            axs[loc,0].bar(i + pos_x[j], np.mean(data1[j][10:30]), width=bar_width, label=label[j], color=colors[j],edgecolor='black', linewidth=0.5)
            # axs[loc,1].bar(i + pos_x[j], np.mean(data1[j][30:50]), width=bar_width, label=label[j], color=colors[j],edgecolor='black', linewidth=0.5)
            axs[loc,0].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
            # axs[loc,1].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
        else:
            axs[loc,0].bar(i + pos_x[j], np.mean(data1[j][10:30]), width=bar_width, color=colors[j],edgecolor='black', linewidth=0.5)
            # axs[loc,1].bar(i + pos_x[j], np.mean(data1[j][30:50]), width=bar_width, color=colors[j],edgecolor='black', linewidth=0.5)
            axs[loc,0].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
            # axs[loc,1].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
    return axs

def plot_plot_set(axs,loc,P,label,marker,colors,ylim=(-15,30),mfc='none'):
    axs[loc,0].plot([i for i in range(4)],P[0],marker=marker,color=colors,linewidth=1,markersize=3,mfc=mfc)    
    # axs[loc,1].plot([i for i in range(4)],P[1],marker=marker,color=colors,linewidth=1,markersize=3,label=label,mfc=mfc)  
    # axs[loc,1].legend(bbox_to_anchor=(1.05, 0.5), loc='center left',
    #              borderaxespad=0, frameon=False,
    #              handlelength=0.8,
    #              handletextpad=0.3,
    #              numpoints=1,
    #              fontsize='medium')
    # axs[loc,1].tick_params(axis='y', labelleft=False)
    axs[loc,0].set_ylim(ylim)
    # axs[loc,1].set_ylim(ylim)
    axs[loc,0].set_xlim(-0.4,3.3)
    # axs[loc,1].set_xlim(-0.4,3.3)
    return axs


# In[3]:


# 初始化参数
X_wid = [0]
for i in range(1, 10):
    X_wid.extend([-i*0.12, i*0.12])  # 改为 0.25 间隔

def plot_bar1(axs,i,loc,data1,label,colors,pie_size = 0.06,pie_top=0.1):
    n_groups = 5
    n_categories = len(data1)-1
    x = np.arange(n_categories)
    bar_width = 0.12

    pos_x = np.sort([X_wid[j] - 1 for j in range(len(data1))])
    pos = [-0.24,-0.12,0,0.12,0.24]

    for j in range(len(data1)):
        if i == 1:
            # axs[loc,0].bar(i + pos_x[j], np.mean(data1[j][10:30]), width=bar_width, label=label[j], color=colors[j],edgecolor='black', linewidth=0.5)
            axs[loc,1].bar(i + pos_x[j], np.mean(data1[j][30:50]), width=bar_width, label=label[j], color=colors[j],edgecolor='black', linewidth=0.5)
            # axs[loc,0].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
            axs[loc,1].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
        else:
            # axs[loc,0].bar(i + pos_x[j], np.mean(data1[j][10:30]), width=bar_width, color=colors[j],edgecolor='black', linewidth=0.5)
            axs[loc,1].bar(i + pos_x[j], np.mean(data1[j][30:50]), width=bar_width, color=colors[j],edgecolor='black', linewidth=0.5)
            # axs[loc,0].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
            axs[loc,1].axhline(y=0, color='black', linewidth=0.3, linestyle='-')
    return axs

def plot_plot_set1(axs,loc,P,label,marker,colors,ylim=(-15,30),mfc='none'):
    # axs[loc,0].plot([i for i in range(4)],P[0],marker=marker,color=colors,linewidth=1,markersize=3,mfc=mfc)    
    axs[loc,1].plot([i for i in range(4)],P[1],marker=marker,color=colors,linewidth=1,markersize=3,label=label,mfc=mfc)  
    axs[0,1].legend(bbox_to_anchor=(1.05, -0.15), loc='center left',
                 borderaxespad=0, frameon=False,
                 handlelength=0.8,
                 handletextpad=0.3,
                 numpoints=1,
                 fontsize=10)
    axs[loc,1].tick_params(axis='y', labelleft=False)
    # axs[loc,0].set_ylim(ylim)
    axs[loc,1].set_ylim(ylim)
    # axs[loc,0].set_xlim(-0.4,3.3)
    axs[loc,1].set_xlim(-0.4,3.3)
    return axs


# In[4]:


aerosol_B = np.load(r'<NPY_ROOT>\100-120aerosol_B.npy')
aerosol_z = np.load(r'<NPY_ROOT>\100-120aerosol_z.npy'   )
aerosol_z = np.repeat(np.expand_dims(aerosol_z, axis=2), 4, axis=2)
# 推荐方法
mask1 = aerosol_z < 5000
mask2 = aerosol_z > 5000

aerosol_B1 = ma.masked_array(aerosol_B, mask=mask1)
aerosol_B2 = ma.masked_array(aerosol_B, mask=mask2)

aerosol_B1 = np.mean(aerosol_B1,axis=3)
aerosol_B2 = np.mean(aerosol_B2,axis=3)

labels = ['25%','AVE','75%','MAX']
colors = ['#4F0093', '#B52100', '#F2BD00']

# 创建 3×2 图形
cm = 1/2.54
fig, axs = plt.subplots(2, 2, figsize=(14*cm, 8*cm), dpi=300)  # 稍微加宽以容纳图例，增加高度

B1 = []
B2 = []
for i in range(5):
    label = ['$\Delta \: B_{temp}$','$\Delta \: B_{vapor}$','$\Delta \: B_{hydr}$']


    if i == 0:
        data01 = [aerosol_B1[i,:,1],aerosol_B1[i,:,2],aerosol_B1[i,:,3]]
        data01 = np.array(data01)
        B01 = aerosol_B1[i,:,0]

        data02 = [aerosol_B2[i,:,1],aerosol_B2[i,:,2],aerosol_B2[i,:,3]]
        data02 = np.array(data02)
        B02 = aerosol_B2[i,:,0]
        continue

    data11 = [aerosol_B1[i,:,1],aerosol_B1[i,:,2],aerosol_B1[i,:,3]]
    data11 = np.array(data11)
    data11 = data11-data01
    B1.append(aerosol_B1[i,:,0]-B01)

    data12 = [aerosol_B2[i,:,1],aerosol_B2[i,:,2],aerosol_B2[i,:,3]]
    data12 = np.array(data12)
    data12 = data12-data02
    B2.append(aerosol_B2[i,:,0]-B02)

    plot_bar(axs,i,0,data11,label,colors)
    plot_bar(axs,i,1,data12,label,colors)

B1 = np.array(B1)
B2 = np.array(B2)
B1 = [np.mean(B1[:,10:30],axis=(1,2,3)),np.mean(B1[:,30:50],axis=(1,2,3))]
B2 = [np.mean(B2[:,10:30],axis=(1,2,3)),np.mean(B2[:,30:50],axis=(1,2,3))]
plot_plot_set(axs,0,B1,'$ \Delta \:B$','o','black',mfc='black',ylim=(-0.005,0.01))
plot_plot_set(axs,1,B2,'$ \Delta \:B$','o','black',mfc='black',ylim=(-0.032,0.03))
plt.subplots_adjust(wspace=0.05, hspace=0.2)  # wspace:水平间距, hspace:垂直间距
axs[0,1].tick_params(axis='x', labelbottom=False)
axs[0,0].tick_params(axis='x', labelbottom=False)
axs[1,1].set_xticks ([i for i in range(4)] , labels, rotation=0, ha='center')
axs[1,0].set_xticks ([i for i in range(4)] , labels, rotation=0, ha='center')

aerosol_B = np.load(r'<NPY_ROOT>\120-144aerosol_B.npy')
aerosol_z = np.load(r'<NPY_ROOT>\120-144aerosol_z.npy'   )
aerosol_z = np.repeat(np.expand_dims(aerosol_z, axis=2), 4, axis=2)
# 推荐方法
mask1 = aerosol_z < 5000
mask2 = aerosol_z > 5000

aerosol_B1 = ma.masked_array(aerosol_B, mask=mask1)
aerosol_B2 = ma.masked_array(aerosol_B, mask=mask2)

aerosol_B1 = np.mean(aerosol_B1,axis=3)
aerosol_B2 = np.mean(aerosol_B2,axis=3)


B1 = []
B2 = []
for i in range(5):
    label = ['$\Delta \: B_{temp}$','$\Delta \: B_{vapor}$','$\Delta \: B_{hydr}$']
    labels = ['25%','AVE','75%','MAX']

    if i == 0:
        data01 = [aerosol_B1[i,:,1],aerosol_B1[i,:,2],aerosol_B1[i,:,3]]
        data01 = np.array(data01)
        B01 = aerosol_B1[i,:,0]

        data02 = [aerosol_B2[i,:,1],aerosol_B2[i,:,2],aerosol_B2[i,:,3]]
        data02 = np.array(data02)
        B02 = aerosol_B2[i,:,0]
        continue

    data11 = [aerosol_B1[i,:,1],aerosol_B1[i,:,2],aerosol_B1[i,:,3]]
    data11 = np.array(data11)
    data11 = data11-data01
    B1.append(aerosol_B1[i,:,0]-B01)

    data12 = [aerosol_B2[i,:,1],aerosol_B2[i,:,2],aerosol_B2[i,:,3]]
    data12 = np.array(data12)
    data12 = data12-data02
    B2.append(aerosol_B2[i,:,0]-B02)

    plot_bar1(axs,i,0,data11,label,colors)
    plot_bar1(axs,i,1,data12,label,colors)

B1 = np.array(B1)
B2 = np.array(B2)
B1 = [np.mean(B1[:,10:30],axis=(1,2,3)),np.mean(B1[:,30:50],axis=(1,2,3))]
B2 = [np.mean(B2[:,10:30],axis=(1,2,3)),np.mean(B2[:,30:50],axis=(1,2,3))]
plot_plot_set1(axs,0,B1,'$ \Delta \:B$','o','black',mfc='black',ylim=(-0.005,0.01))
plot_plot_set1(axs,1,B2,'$ \Delta \:B$','o','black',mfc='black',ylim=(-0.032,0.03))
plt.subplots_adjust(wspace=0.05, hspace=0.2)  # wspace:水平间距, hspace:垂直间距
axs[0,1].tick_params(axis='x', labelbottom=False)
axs[0,0].tick_params(axis='x', labelbottom=False)
axs[1,1].set_xticks ([i for i in range(4)] , labels, rotation=0, ha='center')
axs[1,0].set_xticks ([i for i in range(4)] , labels, rotation=0, ha='center')
labels = ['(a)','(b)','(c)','(d)','(e)']
i=0
for j in range(2):
    axs[i,j].text(-0.15, 0.009, labels[i*2+j], 
        fontsize=10, fontweight='normal', va='top', ha='left',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))
i=1
for j in range(2):
    axs[i,j].text(-0.15, 0.026, labels[i*2+j], 
        fontsize=10, fontweight='normal', va='top', ha='left',
        bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))


fig.supylabel('Buoyancy difference(m s$^{-2}$)', 
              fontsize=10, 
              x=-0.01,      # 水平位置：更靠左 (默认约 0.08)
              y=0.5,       # 垂直位置：居中 (默认)
              ha='center', # 水平对齐
              va='center') # 垂直对齐

plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图15.png', 
            dpi=300,                    
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距
plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\SVG\图15.svg', 
            dpi=300,                    # PDF中仍可用，但矢量图形通常不需要高dpi
            bbox_inches='tight',        # 裁剪白边
            pad_inches=0.02)            # 边距

plt.show()



# In[ ]:





# In[ ]:




