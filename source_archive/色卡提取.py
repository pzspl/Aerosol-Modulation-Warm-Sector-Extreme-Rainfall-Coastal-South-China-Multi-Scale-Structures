#!/usr/bin/env python
# coding: utf-8

# In[23]:


import matplotlib.pyplot as plt
import numpy as np
import cmaps

# 获取spring颜色映射 (cmaps库会注册matplotlib的颜色映射)
spring_cmap = cmaps.MPL_gnuplot
# 均匀提取5个颜色（在0到1范围内均匀分布）
n_colors = 3
positions = np.linspace(0.1, 0.9, n_colors)

# 获取这些位置的颜色 (RGBA格式，0-1范围)
colors_rgba = [spring_cmap(pos) for pos in positions]

# 将RGBA转换为16进制字符串
def rgba_to_hex(rgba):
    """将RGBA元组转换为16进制字符串"""
    r, g, b, a = rgba
    # 将0-1范围转换为0-255范围
    r_int = int(r * 255)
    g_int = int(g * 255)
    b_int = int(b * 255)
    # 转换为16进制，格式为#RRGGBB
    return f"#{r_int:02X}{g_int:02X}{b_int:02X}"

# 转换为16进制
hex_colors = [rgba_to_hex(color) for color in colors_rgba]

# 打印结果表格
print("=" * 70)
print("从 cmaps.spring 均匀提取的5个颜色")
print("=" * 70)
print(f"{'序号':<6} {'位置':<10} {'R':<5} {'G':<5} {'B':<5} {'16进制':<10}")
print("-" * 70)
for i, (pos, rgba, hex_c) in enumerate(zip(positions, colors_rgba, hex_colors)):
    r, g, b = int(rgba[0]*255), int(rgba[1]*255), int(rgba[2]*255)
    print(f"{i+1:<6} {pos:<10.2f} {r:<5} {g:<5} {b:<5} {hex_c:<10}")
print("=" * 70)

print(f"\n16进制列表: {hex_colors}")


# In[12]:





# In[ ]:




