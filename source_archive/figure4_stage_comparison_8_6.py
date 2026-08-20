#!/usr/bin/env python
# coding: utf-8

# # 图4：同一时段不同实验组对比（Total 首列）
# 
# 图片宽 15.8 cm、高 10.3 cm（300 dpi）。主体文字为 9 pt，柱顶数值为 6 pt。

# In[1]:


from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# -------------------- 数据与样式 --------------------
experiments = ['MIN', '025', 'AVE', '075', 'MAX']
periods = ['19–22', '22–01', '01–04', '04–08', '08–12']
area_titles = ['<250 km²', '250–500 km²', '500–1000 km²', 'Total']
colors = ['#f6e61f', '#72d054', '#23a684', '#2b758e', '#414187']

# 维度：实验组 × 面积类别 × 时段。数值来自原图4。
data = np.array([
    [[0.00, 1.20, 2.80, 2.30, 1.71], [0.00, 1.00, 1.40, 4.20, 2.14], [0.00, 0.40, 0.60, 0.80, 0.93], [0.00, 2.60, 4.80, 7.30, 4.79]],
    [[0.09, 1.10, 2.80, 2.60, 2.57], [0.00, 0.80, 1.40, 1.90, 1.71], [0.00, 0.20, 0.80, 1.30, 0.21], [0.09, 2.10, 5.00, 5.80, 4.50]],
    [[0.18, 2.30, 2.70, 2.60, 2.07], [0.09, 1.10, 1.90, 2.70, 1.64], [0.00, 0.20, 1.10, 1.40, 0.93], [0.27, 3.60, 5.70, 6.70, 4.64]],
    [[0.09, 1.60, 2.10, 2.30, 1.36], [0.00, 1.10, 0.80, 1.80, 1.50], [0.00, 0.00, 1.30, 0.90, 0.57], [0.09, 2.70, 4.20, 5.00, 3.43]],
    [[0.09, 0.60, 2.40, 3.30, 2.50], [0.00, 0.30, 1.90, 2.60, 1.50], [0.00, 0.00, 1.00, 1.30, 0.57], [0.09, 0.90, 5.30, 7.20, 4.57]],
])

# Total 放到第一列。
column_order = [3, 0, 1, 2]
column_titles = [area_titles[i] for i in column_order]

BASE_FONT_PT = 9
BAR_VALUE_PT = 6  # 柱顶数值保持较小字号。
PERIOD_LABEL_PT = 8
DPI = 300
WIDTH_CM, HEIGHT_CM = 15.8, 10.3

plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Microsoft YaHei', 'DejaVu Sans'],
    'font.size': BASE_FONT_PT,
    'axes.titlesize': BASE_FONT_PT,
    'axes.labelsize': BASE_FONT_PT,
    'xtick.labelsize': BASE_FONT_PT,
    'ytick.labelsize': BASE_FONT_PT,
    'figure.titlesize': BASE_FONT_PT,
    'axes.linewidth': 1.0,
    'xtick.major.width': 1.0,
    'ytick.major.width': 1.0,
})

# -------------------- 绘图 --------------------
fig, axes = plt.subplots(
    5, 4,
    figsize=(WIDTH_CM / 2.54, HEIGHT_CM / 2.54),
    dpi=DPI,
)
x = np.arange(len(experiments))

for row, period in enumerate(periods):
    for col, area_index in enumerate(column_order):
        ax = axes[row, col]
        values = data[:, area_index, row]
        bars = ax.bar(
            x, values, width=0.62, color=colors,
            edgecolor='black', linewidth=0.8, alpha=0.90,
        )

        ax.set_ylim(0, 10.8)
        ax.set_yticks([0, 5, 10])
        ax.set_xticks(x)
        if row == len(periods) - 1:
            ax.set_xticklabels(experiments)
        else:
            ax.set_xticklabels([])
        ax.tick_params(axis='x', pad=1.5)
        ax.tick_params(axis='y', pad=1.5)

        if row == 0:
            ax.set_title(column_titles[col], pad=4)
        if col == 0:
            ax.set_ylabel(
                period, rotation=90, labelpad=3, fontsize=PERIOD_LABEL_PT
            )
        else:
            ax.tick_params(labelleft=False)

        for bar, value in zip(bars, values):
            if value > 0.05:
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    value + 0.10,
                    f'{value:.2f}',
                    ha='center', va='bottom',
                    fontsize=BAR_VALUE_PT, fontweight='bold',
                )

fig.supylabel('Average Number', x=0.014, fontsize=BASE_FONT_PT)
fig.supxlabel('Experiment Group', y=0.025, fontsize=BASE_FONT_PT)
fig.subplots_adjust(
    left=0.092, right=0.990, top=0.950, bottom=0.115,
    wspace=0.085, hspace=0.105,
)

output = Path.cwd() / '图4-时段比较-Total首列.png'
fig.savefig(output, dpi=DPI, facecolor='white')
plt.show()
print(f'已保存：{output}')

