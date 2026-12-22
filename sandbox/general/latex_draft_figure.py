from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from matplotlib.ticker import ScalarFormatter
from matplotlib.ticker import FuncFormatter



rcParams.update({

    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9,

    "axes.labelsize": 11,
    "axes.titlesize": 10,

    "legend.fontsize": 9,

    "xtick.labelsize": 9,
    "ytick.labelsize": 9,

    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,

    "axes.linewidth": 0.7,
    "lines.linewidth": 1.0,
})

fig_width = 3.35   # inches ≈ 85 mm
fig_height = 2.8

fig1, ax = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

ax.errorbar(0, 1, 0.5, label=r'$legend$',marker='o',capsize=3,markersize=3, color='b')

ax.set_xlabel(r'$x-label$')
ax.set_ylabel(r"$y-label$")
rc('xtick')
rc('ytick')
legend()
ax.text(
        0.03,
        0.96,
        'a)',
        transform=ax.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig.savefig('/path/file.pdf')
