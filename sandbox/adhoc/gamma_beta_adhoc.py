from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from scipy.stats import linregress
from numpy.random import randint
from matplotlib.ticker import ScalarFormatter
import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from temp_convertion import temperature_fin
from gamma import *

"""rcParams.update({

    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9,

    "axes.labelsize": 11,
    "axes.titlesize": 10,

    "legend.fontsize": 10,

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
fig_height = 2.8"""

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


base_path_beta = "/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/const_beta_scan/pitagora/"
base_path_TH='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/'
base_path_SD_aniso='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/anisotropic/'
base_path_unst_leo='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/temperature_scan/leonardo/unstable-eta/'
base_path_unst='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/unstable_eta/'
TH, gamma_scan, err_scan=gamma_temp_scan(base_path_TH,i_s=0, nsel_itg_loc='max_all_space', tmin=10000, tmax=30000, n_boxes=4, min_pts_per_box=8)
#TH_beta, gamma_scan_beta, err_scan_beta=gamma_temp_scan(base_path_beta,i_s=0, nsel_itg_loc='max_all_space', tmin=10000, tmax=30000, n_boxes=4, min_pts_per_box=8)

#TH_unst, gamma_scan_unst, err_scan_unst=gamma_temp_scan(base_path_unst_leo,i_s=144, nsel_itg_loc='other', tmin=900, tmax=15500, n_boxes=1, min_pts_per_box=2)
TH_unst, gamma_scan_unst, err_scan_unst=gamma_temp_scan(base_path_unst,i_s=0, nsel_itg_loc='max_all_space', tmin=10000, tmax=30000, n_boxes=4, min_pts_per_box=8)

#TH_SD_aniso, gamma_scan_SD_aniso, err_scan_SD_aniso=gamma_temp_scan(base_path_SD_aniso,i_s=0,nsel_itg_loc='max_all_space',tmin=10000, tmax=30000, n_boxes=4,min_pts_per_box=8, nl_slowingdown=True)



#fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
    
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)
ax.errorbar(TH, gamma_scan, err_scan, marker='o',markersize=3,capsize=3, label=r'$\tilde{n}_f=10\%$, $\eta_f^{-1}=0.15$')
ax.errorbar(TH_unst, gamma_scan_unst, err_scan_unst, marker='o',markersize=3,capsize=3, label=r'$\tilde{n}_f=10\%$, $\eta_f^{-1}=4$')
#ax.errorbar(TH_beta, gamma_scan_beta, err_scan_beta, marker='o',markersize=3,capsize=3, label=r'$\tilde{\beta}_f=\tilde{T}_f\cdot\tilde{n}_f=10\cdot 10\%$', color='gray', zorder=1)
#ax.errorbar(TH_SD_aniso, gamma_scan_SD_aniso, err_scan_SD_aniso, marker='o',capsize=5, label=r'Anisotropic SD, $\xi=-0.66,\,\sigma=0.22$')

gamma_EP_eta=[-1.8102484209844353e-05,-5.829015425904812e-06,3.0710857833924313e-07,3.3544998298047575e-06,6.14819874179825e-06]
T_eta=[10,10,10,10,10]
for i in range(len(gamma_EP_eta)):

    gamma_EP_eta[i]=gamma_EP_eta[i]+0.000405
#ax.plot(T_eta,gamma_EP_eta, marker='.', linewidth=0)

ax.hlines(0.000405, -5,105, color='k', linestyle='--', label=r'$dilution$')
#ax.grid()
ax.legend()
#fig.tight_layout()
ax.set_xlabel(r'$T_{f}\,/T_i$')
#ax.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}$")
ax.set_xlim(-5,105)
ax.set_ylim(0.000375,0.00046)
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
#tight_layout()
#fig.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/UPD2_1_3_gamma_TH_stab_profile_comp.pdf')
