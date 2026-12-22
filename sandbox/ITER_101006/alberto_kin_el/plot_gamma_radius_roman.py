from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from matplotlib.ticker import ScalarFormatter
from matplotlib.ticker import FuncFormatter
import os
import re
import sys
import os
os.chdir('/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/ITER_101006/alberto_kin_el/')
"""rcParams.update({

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
# Final physical size in journal
fig_width = 3.35   # inches ≈ 85 mm
fig_height = 2.8
"""


rcParams.update(
    {
        # Fonts & Math
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 7,
        # Axes & Titles
        "axes.labelsize": 11,
        "axes.titlesize": 8,
        "axes.linewidth": 0.6,
        # Ticks
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        # Legend & Lines
        "legend.fontsize": 7.0,
        "legend.frameon": False,
        "lines.linewidth": 0.8,
        # Vector Export Settings
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

# Figure dimensions for a single 1/3-width panel
fig_width = 2.33  # 1/3 of standard 7.0-inch text width
fig_height = 2.3

fig, ax = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

# Load the radial coordinate and both datasets
radius = np.load('sgrid_ad.npy')         # Shape: (385,)
data8 = np.load('fits2_ad_3.npy')          # Shape: (385, 2) → first column is what you want
data10 = np.load('fits2_fkdt10_3.npy')          # Shape: (385, 2) → first column is what you want
data13 = np.load('fits2_fkdt5_mHo2_3.npy')          # Shape: (385, 2) → first column is what you want
data7 = np.load('fits2_fkdt2p5_mH_3.npy')          # Shape: (385, 2) → first column is what you want
data6 = np.load('fits2_fkdt20_m200_3.npy')          # Shape: (385, 2) → first column is what you wan

# Extract the first column (first array) from each dataset
gamma6 = data6[:, 0]  # First column of fits2
gamma7 = data7[:, 0]  # First column of fits2
gamma8 = data8[:, 0]  # First column of fits2
gamma10 = data10[:, 0]  # First column of fits2
gamma13 = data13[:, 0]  # First column of fits2
print(gamma10[100]*10**5)
print((gamma10[100]-gamma7[100])/gamma10[100])

# Create the plot
#fig,ax=subplots(figsize=(12,6))
formatter = ScalarFormatter(useMathText=True)
    
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)
# Plot both datasets
ax.plot(radius, gamma8, 'r-', linewidth=1, label=r'$adiab., dt=10$')
ax.plot(radius, gamma6, 'k-.', linewidth=1, label=r'$kin., m_i/m_e=200, dt=20$')
ax.plot(radius, gamma10, 'r-.', linewidth=1, label=r'$kin., m_i/m_e=400, dt=10$')
#ax.plot(radius, gamma13*10**5, 'b--', linewidth=1, label=r'$kin., m_i/m_e=m_p/2=918, dt=5$')
ax.plot(radius, gamma7, 'm-', linewidth=1, label=r'$kin., m_i/m_e=1836, dt=2.5$')

# Labels and formatting
ax.set_xlabel(r'$s=\sqrt{(\Psi_n)}$')
#ax.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}$")
#ax.title('Growth rate, $\gamma$, at different radius', fontsize=14)
#ax.grid(True, alpha=0.3)
ax.legend()
ax.set_xlim(0.4,0.51)
ax.set_ylim(0.000001,0.00006)
# Adjust layout
rc('xtick')
rc('ytick')
ax.text(
        0.03,
        0.96,
        'b)',
        transform=ax.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig.tight_layout()
#fig.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/UPD2_gamma_comparison_ab_hy_itg.pdf')

# Save the figure (high resolution PNG)
#savefig('gamma_comparison_ab_hy.pdf')

# Display the plot


