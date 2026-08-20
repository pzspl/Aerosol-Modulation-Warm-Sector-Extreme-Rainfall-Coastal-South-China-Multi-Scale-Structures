#!/usr/bin/env python
# coding: utf-8

# In[1]:


from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

# 设置解压后的路径
scm_path = Path(r"<LOCAL_DATA_ROOT>\初稿图片\ScientificColourMaps8")  # 根据实际路径修改

# 获取所有色图名称（文件夹名）
colormaps = [f.name for f in scm_path.iterdir() if f.is_dir()]
colormaps.sort()

print(f"共找到 {len(colormaps)} 个色图：")
for i, name in enumerate(colormaps, 1):
    print(f"{i:2d}. {name}")


# In[3]:


# 创建色卡总览图
fig, axes = plt.subplots(len(colormaps), 1, figsize=(10, len(colormaps) * 0.8))
fig.suptitle('Scientific Colour Maps', fontsize=16, y=0.995)

for ax, name in zip(axes, colormaps):
    try:
        # 尝试加载 RGB(0-1) 版本，否则加载默认版本
        try:
            rgb_data = np.loadtxt(scm_path / name / f"{name}_RGB(0-1).txt")
        except:
            rgb_data = np.loadtxt(scm_path / name / f"{name}.txt")

        # 归一化到 0-1（如果是0-255版本）
        if rgb_data.max() > 1:
            rgb_data = rgb_data / 255

        cmap = LinearSegmentedColormap.from_list(name, rgb_data)

        # 绘制渐变条
        gradient = np.linspace(0, 1, 256).reshape(1, -1)
        ax.imshow(gradient, aspect='auto', cmap=cmap, extent=[0, 1, 0, 1])

        # 添加文字标签
        ax.text(-0.02, 0.5, name, va='center', ha='right', fontsize=10, 
                transform=ax.transAxes, family='monospace')
        ax.axis('off')

    except Exception as e:
        ax.text(0.5, 0.5, f"{name}\n(加载失败)", ha='center', va='center')
        ax.axis('off')

plt.tight_layout()
plt.subplots_adjust(left=0.15, top=0.98)
plt.show()


# In[5]:


import cmaps
import matplotlib.colors as mcolors

# 获取色图并采样
cmap = cmaps.WhiteBlueGreenYellowRed
N = 256
colors = cmap(mcolors.Normalize(vmin=0, vmax=N-1)(range(N)))[:, :3]
hex_list = [mcolors.to_hex(c) for c in colors]

# 逗号分隔，不带引号
print(', '.join(hex_list))


# In[ ]:




