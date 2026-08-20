"""Generate Figure 10 with corrected data and fixed statistics."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

# ---- Load corrected data --------------------------------------------------
base = r'<NPY_ROOT>\诊断'
aerosol_Dm_evap = np.load(f'{base}/aerosol_Dm_evap.npy')
aerosol_Dm_cond = np.load(f'{base}/aerosol_Dm_cond.npy')
aerosol_sw_evap = np.load(f'{base}/aerosol_sw_evap.npy') * 100   # ratio -> %
aerosol_sw_cond = np.load(f'{base}/aerosol_sw_cond.npy') * 100
aerosol_Nw_evap = np.load(f'{base}/aerosol_Nw_evap.npy')
aerosol_Nw_cond = np.load(f'{base}/aerosol_Nw_cond.npy')

# ---- Settings -------------------------------------------------------------
plt.rcParams['font.size'] = 10
plt.rcParams['font.weight'] = 'normal'
plt.rcParams['axes.formatter.use_mathtext'] = True
plt.rcParams['axes.formatter.limits'] = [-3, 3]
plt.rcParams['axes.formatter.useoffset'] = True

# ---- Plotting function ----------------------------------------------------
def plot_bar(ax, y1, y2):
    """
    y1, y2: (5, N_time, N_lev, N_y, N_x)
    Masked regions have value=0; excluded from statistics.
    """
    # Spatial mean EXCLUDING zeros
    y1_mask = (y1 != 0)
    y2_mask = (y2 != 0)
    y1_sum = np.sum(y1, axis=(2, 3, 4))          # (5, N_time)
    y1_cnt = np.sum(y1_mask, axis=(2, 3, 4))
    y2_sum = np.sum(y2, axis=(2, 3, 4))
    y2_cnt = np.sum(y2_mask, axis=(2, 3, 4))

    y1_flat = np.divide(y1_sum, y1_cnt, where=y1_cnt > 0,
                        out=np.zeros_like(y1_sum, dtype=np.float64))
    y2_flat = np.divide(y2_sum, y2_cnt, where=y2_cnt > 0,
                        out=np.zeros_like(y2_sum, dtype=np.float64))

    # Statistics over time (exclude zero entries)
    def compute_stats(arr):
        means, p25s, p75s = [], [], []
        for i in range(arr.shape[0]):
            data = arr[i]
            data_nz = data[data != 0]
            if len(data_nz) > 0:
                means.append(np.mean(data_nz))
                p25s.append(np.percentile(data_nz, 20))
                p75s.append(np.percentile(data_nz, 80))
            else:
                means.append(0); p25s.append(0); p75s.append(0)
        return np.array(means), np.array(p25s), np.array(p75s)

    y1_mean, y1_25, y1_75 = compute_stats(y1_flat)
    y2_mean, y2_25, y2_75 = compute_stats(y2_flat)

    width = 0.25
    XX = [-2, -1, 0, 1, 2]
    colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]

    bar_positions = []
    for i in range(5):
        pos1 = 0 + XX[i] * width
        ax.bar(pos1, y1_mean[i], width=width, color=colors[i],
               edgecolor='k', linewidth=0.5)
        bar_positions.append((pos1, y1_mean[i], y1_25[i], y1_75[i]))

        pos2 = 1.5 + XX[i] * width
        ax.bar(pos2, y2_mean[i], width=width, color=colors[i],
               edgecolor='k', linewidth=0.5)
        bar_positions.append((pos2, y2_mean[i], y2_25[i], y2_75[i]))

    for x, y, y25, y75 in bar_positions:
        lower_err = max(y - y25, 0)
        upper_err = max(y75 - y, 0)
        ax.errorbar(x, y,
                    yerr=[[lower_err], [upper_err]],
                    fmt='none', ecolor='k',
                    capsize=4, capthick=1.2, elinewidth=1.2, zorder=3)

    ax.set_xlim(-0.8, 2.3)
    ax.set_xticks([0, 1.5])
    ax.set_ylim(ax.get_ylim()[0] * 1.2, ax.get_ylim()[1] * 1.2)
    ax.set_xticklabels([])


# ---- Create figure --------------------------------------------------------
cm = 1 / 2.54
fig, axs = plt.subplots(3, 2, figsize=(15 * cm, 12 * cm), dpi=300)

# Dm (m -> um by *1e6)
plot_bar(axs[0, 0], aerosol_Dm_evap[:, 10:30] * 1e6,
                      aerosol_Dm_evap[:, 30:50] * 1e6)
plot_bar(axs[0, 1], aerosol_Dm_cond[:, 10:30] * 1e6,
                      aerosol_Dm_cond[:, 30:50] * 1e6)

# S (%)
plot_bar(axs[1, 0], aerosol_sw_evap[:, 10:30],
                      aerosol_sw_evap[:, 30:50])
plot_bar(axs[1, 1], aerosol_sw_cond[:, 10:30],
                      aerosol_sw_cond[:, 30:50])
axs[1, 1].invert_yaxis()

# Nc (kg^{-1})
plot_bar(axs[2, 0], aerosol_Nw_evap[:, 10:30],
                      aerosol_Nw_evap[:, 30:50])
axs[2, 0].set_xticklabels(['21:00-05:00', '05:00-12:00'],
                           rotation=0, ha='center')
plot_bar(axs[2, 1], aerosol_Nw_cond[:, 10:30],
                      aerosol_Nw_cond[:, 30:50])
axs[2, 1].set_xticklabels(['21:00-05:00', '05:00-12:00'],
                           rotation=0, ha='center')

# ---- Labels ---------------------------------------------------------------
axs[0, 0].set_ylabel(r"D$_{c}$ ($\mu$m)", fontsize=10, fontweight='normal')
axs[1, 0].set_ylabel("S (%)", fontsize=10, fontweight='normal')
axs[2, 0].set_ylabel(r"N$_c$ (kg$^{-1}$)", fontsize=10, fontweight='normal')
axs[2, 0].set_xlabel("S>0", fontsize=10, fontweight='normal')
axs[2, 1].set_xlabel("S<0", fontsize=10, fontweight='normal')

# ---- Legend ---------------------------------------------------------------
colors = ["#f6e61f", "#72d054", "#23a684", "#2b758e", "#414187", "#3e0c4b"]
labels = ['MIN', '25%', 'AVE', '75%', 'MAX']
legend_elements = [Patch(facecolor=c, label=l) for c, l in zip(colors, labels)]
fig.legend(handles=legend_elements, loc='upper center',
           bbox_to_anchor=(0.5, 0.01), ncol=5, frameon=True, fontsize=10)

plt.tight_layout()
plt.subplots_adjust(bottom=0.1)

# ---- Subfigure labels -----------------------------------------------------
for i in range(3):
    for j in range(2):
        idx = i * 2 + j
        axs[i, j].text(0.02, 0.95, ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)'][idx],
                       transform=axs[i, j].transAxes,
                       fontsize=10, fontweight='normal', va='top', ha='left',
                       bbox=dict(boxstyle='round,pad=0.3',
                                 facecolor='white', alpha=0.8, edgecolor='none'))

# ---- Save ----------------------------------------------------------------
out_png = r'D:\pic\图10.png'
out_svg = r'D:\pic\图10.svg'
plt.savefig(out_png, dpi=300, bbox_inches='tight', pad_inches=0.02)
plt.savefig(out_svg, dpi=300, bbox_inches='tight', pad_inches=0.02)
print(f'Figure 10 saved to:\n  {out_png}\n  {out_svg}')
