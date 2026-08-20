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


# In[ ]:





# In[12]:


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
    axs[loc,0].plot([i for i in range(4)],P[0],marker=marker,color=colors,linewidth=1,markersize=3,mfc=mfc,markeredgewidth=0.5)    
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


# In[13]:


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
    axs[loc,1].plot([i for i in range(4)],P[1],marker=marker,color=colors,linewidth=1,markersize=3,label=label,mfc=mfc,markeredgewidth=0.5)  
    axs[loc,1].legend(bbox_to_anchor=(1.05, 0.5), loc='center left',
                 borderaxespad=0, frameon=False,
                 handlelength=0.8,
                 handletextpad=0.3,
                 numpoints=1,
                 fontsize='medium')
    axs[loc,1].tick_params(axis='y', labelleft=False)
    # axs[loc,0].set_ylim(ylim)
    axs[loc,1].set_ylim(ylim)
    # axs[loc,0].set_xlim(-0.4,3.3)
    axs[loc,1].set_xlim(-0.4,3.3)
    return axs


# In[17]:


aerosol_arr_ps_list = np.load(r'<NPY_ROOT>\诊断100-120aerosol_arr_ps_list.npy')*3
aerosol_mic_list    = np.load(r'<NPY_ROOT>\诊断100-120aerosol_mic_list.npy'   )*3
aerosol_Qphi_list   = np.load(r'<NPY_ROOT>\诊断100-120aerosol_Qphi_list.npy'  )*3
aerosol_Qdiv_list   = np.load(r'<NPY_ROOT>\诊断100-120aerosol_Qdiv_list.npy'  )*3
aerosol_micold_list = np.load(r'<NPY_ROOT>\诊断100-120aerosol_micold_list.npy')*3
aerosol_dnmold_list = np.load(r'<NPY_ROOT>\诊断100-120aerosol_dnmold_list.npy')*3
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]#+aerosol_Qdiv_list[i,0,::]
    aerosol_Qdiv_list[i,0,2::] = (aerosol_arr_ps_list[i,1:-1:]-R[2::])*0.8
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    #===================================================================================================================================== 
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]#+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]#+aerosol_Qdiv_list[i,0,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]#+aerosol_Qdiv_list[i,1,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]#+aerosol_Qdiv_list[i,1,::]


    rmc_sum = (R[2::]-(C[2::]+S[2::]+G[2::]+I[2::]))/(C[2::]+S[2::]+G[2::]+I[2::])

    aerosol_Qdiv_list[i,1,2::] = C[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,2,2::] = S[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,3,2::] = G[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,4,2::] = I[2::]*rmc_sum*0.8
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]


R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
    aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
    aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
    aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
    aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
    aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
    aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]


# 创建 3×2 图形
cm = 1/2.54
fig, axs = plt.subplots(3, 2, figsize=(14*cm, 12*cm), dpi=300)  # 稍微加宽以容纳图例，增加高度

labels = ['25%', 'AVE', '75%', 'MAX']
colors1 = ['#FF19E6', '#FF5DA2', '#FFA25D', '#FFE618']
colors2 = ['#198C66', '#E6F266']
colors3 = ['#0019F2', '#005DD0', '#00A2AE', '#00E68C']
line1C = 'black'
line2C = '#FF19E6'
line3C = '#198C66'

# =================== 第0行：代码1的第一行（R相关，loc=0） ===================
P = []
for i in range(0,5):
    label = ['$\:\, \Delta \, R_{gen}$','-$\Delta \, R_{loss}$','$\:\, \Delta \, R_{adv}$','-$\Delta \, \partial R/\partial t$']

    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]

    if i==0:
        P0 = R
        data0 = [aerosol_mic_list[0,0,::]+aerosol_mic_list[0,1,::]+aerosol_mic_list[0,2,::]+aerosol_mic_list[0,3,::]-aerosol_mic_list[0,4,::]+\
                 aerosol_mic_list[0,5,::]+aerosol_mic_list[0,6,::]-aerosol_mic_list[0,7,::]-aerosol_mic_list[0,8,::]-aerosol_mic_list[0,9,::]-\
                 aerosol_mic_list[0,10,::], aerosol_mic_list[0,11,::], aerosol_Qdiv_list[i,0,::], -aerosol_Qphi_list[0,0,::]]
        continue
    P.append(R)

    data1 = [aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
             aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
             aerosol_mic_list[i,10,::], aerosol_mic_list[i,11,::], aerosol_Qdiv_list[i,0,::], -aerosol_Qphi_list[i,0,::]]

    data1 = np.array(data1)-np.array(data0)

    plot_bar(axs,i,0,data1,label,colors1)

P = np.array(P)
P = [(np.mean(P[:,10:30],axis=1)-np.mean(P0[10:30],axis=0)),
     (np.mean(P[:,30:50],axis=1)-np.mean(P0[30:50],axis=0))]

plot_plot_set(axs,0,P,'$\:\, \Delta \:P$','o','black',mfc=line1C)

# 第0行隐藏x轴标签
axs[0,1].tick_params(axis='x', labelbottom=False)
axs[0,0].tick_params(axis='x', labelbottom=False)

# =================== 第1行：代码1的第二行（C/S/G/I相关，loc=1） ===================
P = []
for i in range(0,5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]

    label = ['$\Delta \, R_{warm}$','$\Delta \, R_{cold}$']

    if i ==0 :
        data0 = [C,S+G+I]
        P0 = (C+S+G+I)
        continue
    P.append((C+S+G+I)-P0)
    data1 = [C,S+G+I]
    data1 = np.array(data1)-np.array(data0)

    plot_bar(axs,i,1,data1,label,colors2)

P = np.array(P)
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set(axs,1,P,'$ \Delta \, R_{gen}$','o','black',mfc=line2C)

# 第1行显示x轴标签
axs[1,1].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')
axs[1,0].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')

# =================== 第2行：代码2（C的详细分解，loc=2） ===================
P = []
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]

    label = ['$\:\, \Delta \: RC_{cond}$','-$\Delta \: C_{evap}$','$\:\, \Delta \: C_{rim}$','$\:\, \Delta \: C_{adv}$-$\partial C/\partial t$']

    if i == 0:
        data0 = [aerosol_mic_list[i,12,::],aerosol_mic_list[i,13,::],-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::],aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
        data0 = np.array(data0)
        P0 = C
        continue

    data1 = [aerosol_mic_list[i,12,::],aerosol_mic_list[i,13,::],-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
             aerosol_mic_list[i,17,::],aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
    data1 = np.array(data1)
    data1 = data1-data0
    data1 = data1
    P.append(C-P0)

    plot_bar(axs,i,2,data1,label,colors3)

P = np.array(P)
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set(axs,2,P,'$\:\, \Delta \:R_{warm}$','o','black',mfc=line3C)

# 第2行显示x轴标签
axs[2,1].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')
axs[2,0].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')

axs[1,0].set_ylabel('Mass budget difference(kg m$^{-2}$ h$^{-1}$)', fontsize=10)





#=================================================================================================================================
#=================================================================================================================================


aerosol_arr_ps_list = np.load(r'<NPY_ROOT>\诊断120-144aerosol_arr_ps_list.npy')*3
aerosol_mic_list    = np.load(r'<NPY_ROOT>\诊断120-144aerosol_mic_list.npy'   )*3
aerosol_Qphi_list   = np.load(r'<NPY_ROOT>\诊断120-144aerosol_Qphi_list.npy'  )*3
aerosol_Qdiv_list   = np.load(r'<NPY_ROOT>\诊断120-144aerosol_Qdiv_list.npy'  )*3
aerosol_micold_list = np.load(r'<NPY_ROOT>\诊断120-144aerosol_micold_list.npy')*3
aerosol_dnmold_list = np.load(r'<NPY_ROOT>\诊断120-144aerosol_dnmold_list.npy')*3
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]#+aerosol_Qdiv_list[i,0,::]
    aerosol_Qdiv_list[i,0,2::] = (aerosol_arr_ps_list[i,1:-1:]-R[2::])*0.8
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    #===================================================================================================================================== 
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]#+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]#+aerosol_Qdiv_list[i,0,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]#+aerosol_Qdiv_list[i,1,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]#+aerosol_Qdiv_list[i,1,::]


    rmc_sum = (R[2::]-(C[2::]+S[2::]+G[2::]+I[2::]))/(C[2::]+S[2::]+G[2::]+I[2::])

    aerosol_Qdiv_list[i,1,2::] = C[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,2,2::] = S[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,3,2::] = G[2::]*rmc_sum*0.8
    aerosol_Qdiv_list[i,4,2::] = I[2::]*rmc_sum*0.8
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]


R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
    aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
    aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
    aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
    aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
    aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
    aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]




# =================== 第0行：代码1的第一行（R相关，loc=0） ===================
P = []
for i in range(0,5):
    label = ['$\:\, \Delta \, R_{gen}$','-$\Delta \, R_{loss}$','$\:\, \Delta \, R_{adv}$','-$\Delta \, \partial R/\partial t$']

    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]

    if i==0:
        P0 = R
        data0 = [aerosol_mic_list[0,0,::]+aerosol_mic_list[0,1,::]+aerosol_mic_list[0,2,::]+aerosol_mic_list[0,3,::]-aerosol_mic_list[0,4,::]+\
                 aerosol_mic_list[0,5,::]+aerosol_mic_list[0,6,::]-aerosol_mic_list[0,7,::]-aerosol_mic_list[0,8,::]-aerosol_mic_list[0,9,::]-\
                 aerosol_mic_list[0,10,::], aerosol_mic_list[0,11,::], aerosol_Qdiv_list[i,0,::], -aerosol_Qphi_list[0,0,::]]
        continue
    P.append(R)

    data1 = [aerosol_mic_list[i,0,::]+aerosol_mic_list[i,1,::]+aerosol_mic_list[i,2,::]+aerosol_mic_list[i,3,::]-aerosol_mic_list[i,4,::]+\
             aerosol_mic_list[i,5,::]+aerosol_mic_list[i,6,::]-aerosol_mic_list[i,7,::]-aerosol_mic_list[i,8,::]-aerosol_mic_list[i,9,::]-\
             aerosol_mic_list[i,10,::], aerosol_mic_list[i,11,::], aerosol_Qdiv_list[i,0,::], -aerosol_Qphi_list[i,0,::]]

    data1 = np.array(data1)-np.array(data0)

    plot_bar1(axs,i,0,data1,label,colors1)

P = np.array(P)
P = [(np.mean(P[:,10:30],axis=1)-np.mean(P0[10:30],axis=0)),
     (np.mean(P[:,30:50],axis=1)-np.mean(P0[30:50],axis=0))]

plot_plot_set1(axs,0,P,'$\:\, \Delta \:P$','o','black',mfc=line1C)

# 第0行隐藏x轴标签
axs[0,1].tick_params(axis='x', labelbottom=False)
axs[0,0].tick_params(axis='x', labelbottom=False)

# =================== 第1行：代码1的第二行（C/S/G/I相关，loc=1） ===================
P = []
for i in range(0,5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]

    label = ['$\Delta \, R_{warm}$','$\Delta \, R_{cold}$']

    if i ==0 :
        data0 = [C,S+G+I]
        P0 = (C+S+G+I)
        continue
    P.append((C+S+G+I)-P0)
    data1 = [C,S+G+I]
    data1 = np.array(data1)-np.array(data0)

    plot_bar1(axs,i,1,data1,label,colors2)

P = np.array(P)
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set1(axs,1,P,'$ \Delta \, R_{gen}$','o','black',mfc=line2C)

# 第1行显示x轴标签
axs[1,1].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')
axs[1,0].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')

# =================== 第2行：代码2（C的详细分解，loc=2） ===================
P = []
for i in range(5):
    R = aerosol_mic_list[i,0,::]+aerosol_mic_list  [i,1,::]+aerosol_mic_list  [i,2,::]+aerosol_mic_list [i,3,::]-aerosol_mic_list[i,4,::]+\
        aerosol_mic_list[i,5,::]+aerosol_mic_list  [i,6,::]-aerosol_mic_list  [i,7,::]-aerosol_mic_list [i,8,::]-aerosol_mic_list[i,9,::]-\
        aerosol_mic_list[i,10,::]+aerosol_mic_list [i,11,::]-aerosol_Qphi_list[i,0,::]+aerosol_Qdiv_list[i,0,::]
    C = aerosol_mic_list[i,12,::]+aerosol_mic_list [i,13,::]-aerosol_mic_list [i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::]-aerosol_Qphi_list[i,1,::]+aerosol_Qdiv_list[i,1,::]
    S = aerosol_mic_list[i,18,::]+aerosol_mic_list [i,19,::]+aerosol_mic_list [i,20,::]+aerosol_mic_list[i,21,::]+aerosol_mic_list[i,15,::]+\
        aerosol_mic_list[i,22,::]+aerosol_mic_list [i,23,::]-aerosol_Qphi_list[i,2,::]+aerosol_Qdiv_list[i,2,::]
    G = aerosol_mic_list[i,16,::]+aerosol_mic_list [i,25,::]+aerosol_mic_list [i,26,::]+aerosol_mic_list[i,17,::]+aerosol_mic_list[i,29,::]+\
        aerosol_mic_list[i,28,::]-aerosol_Qphi_list[i,3,::]+aerosol_Qdiv_list[i,3,::]
    I = aerosol_mic_list[i,30,::]+aerosol_mic_list [i,31,::]+aerosol_mic_list [i,14,::]+aerosol_mic_list [i,32,::]+aerosol_mic_list[i,33,::]-\
        aerosol_mic_list[i,18,::]-aerosol_mic_list [i,21,::]+aerosol_mic_list [i,35,::]-aerosol_Qphi_list[i,4,::]+aerosol_Qdiv_list[i,4,::]

    label = ['$\:\, \Delta \: RC_{cond}$','-$\Delta \: C_{evap}$','$\:\, \Delta \: C_{rim}$','$\:\, \Delta \: C_{adv}$-$\partial C/\partial t$']

    if i == 0:
        data0 = [aerosol_mic_list[i,12,::],aerosol_mic_list[i,13,::],-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
        aerosol_mic_list[i,17,::],aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
        data0 = np.array(data0)
        P0 = C
        continue

    data1 = [aerosol_mic_list[i,12,::],aerosol_mic_list[i,13,::],-aerosol_mic_list[i,14,::]-aerosol_mic_list[i,15,::]-aerosol_mic_list[i,16,::]-\
             aerosol_mic_list[i,17,::],aerosol_Qdiv_list[i,1,::]-aerosol_Qphi_list[i,1,::]]
    data1 = np.array(data1)
    data1 = data1-data0
    data1 = data1
    P.append(C-P0)

    plot_bar1(axs,i,2,data1,label,colors3)

P = np.array(P)
P = [np.mean(P[:,10:30],axis=1),np.mean(P[:,30:50],axis=1)]
plot_plot_set1(axs,2,P,'$\:\, \Delta \:R_{warm}$','o','black',mfc=line3C)

# 第2行显示x轴标签
axs[2,1].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')
axs[2,0].set_xticks ([i for i in range(4)] , ['25%','AVE','75%','MAX'], rotation=0, ha='center')

axs[1,0].set_ylabel('Mass budget difference(kg m$^{-2}$ h$^{-1}$)', fontsize=10)

# =================== 整体格式调整 ===================
plt.subplots_adjust(wspace=0.05, hspace=0.086)

# 子图标签 (a)-(f)
labels_sub = ['(a)','(b)','(c)','(d)','(e)','(f)']
for i in range(3):
    for j in range(2):
        axs[i,j].text(-0.15, 28, labels_sub[i*2+j], 
            fontsize=10, fontweight='normal', va='top', ha='left',
            bbox=dict(boxstyle='round,pad=0.3', facecolor='white', alpha=0.8, edgecolor='none'))


plt.savefig(r'<LOCAL_DATA_ROOT>\初稿图片\图13.png', 
            dpi=300,
            bbox_inches='tight',    # 关键：裁剪所有白边
            pad_inches=0.02)           # 关键：边距设为0

plt.show()


# In[ ]:




