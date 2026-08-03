from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from matplotlib.ticker import MaxNLocator, FormatStrFormatter
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from MPR import jdote_extraction, res_curve, extract_TH_number,smoothening

path_maxw='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH10/orb5_res.h5' 
path_SD_iso='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/isotropic/lin-n20-nH10-TH05/orb5_res.h5'
path_SD_aniso='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/anisotropic/lin-n20-nH10-TH05/orb5_res.h5'
path_maxw_TH05='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH05/orb5_res.h5' 
path_maxw_TH02='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH02/orb5_res.h5' 
path_maxw_TH10='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH10/orb5_res.h5' 

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from matplotlib.ticker import MaxNLocator, FormatStrFormatter
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

# ============================================================
# PUBLICATION STYLE
# ============================================================

rcParams.update({

    # --------------------------------------------------------
    # Fonts
    # --------------------------------------------------------
    "font.family": "serif",
    "mathtext.fontset": "cm",

    "font.size": 7,

    "axes.labelsize": 8,
    "axes.titlesize": 8,

    "xtick.labelsize": 6,
    "ytick.labelsize": 6,

    "legend.fontsize": 6,

    # --------------------------------------------------------
    # Ticks
    # --------------------------------------------------------
    "xtick.direction": "in",
    "ytick.direction": "in",

    "xtick.top": True,
    "ytick.right": True,

    "xtick.major.size": 3,
    "ytick.major.size": 3,

    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,

    # --------------------------------------------------------
    # Lines
    # --------------------------------------------------------
    "axes.linewidth": 0.6,
    "lines.linewidth": 0.9,

    # --------------------------------------------------------
    # Save vector fonts correctly
    # --------------------------------------------------------
    "pdf.fonttype": 42,
    "ps.fonttype": 42,

    # --------------------------------------------------------
    # Cleaner legends
    # --------------------------------------------------------
    "legend.frameon": False,
})

# ============================================================
# PATHS
# ============================================================

paths = [
    path_maxw_TH10,
    path_maxw_TH02,
    path_SD_aniso,
]

panel_labels = ['(a)', '(b)', '(c)']

# ============================================================
# FIGURE
# Slightly taller for top colorbars
# ============================================================

fig1, axs = subplots(
    1,
    3,
    figsize=(7.0, 2.6), # Gave it a tiny bit more height
    sharey=True
)

# ============================================================
# LOOP OVER PANELS
# ============================================================

for ax1, path, panel in zip(axs, paths, panel_labels):

    i_time = -1

    TH = extract_TH_number(path)

    a = jdote_extraction(path, specie='D')

    (
        jdote_i,
        jdote_i_t,
        jdote_i_v,
        jdote_i_mu,
        jdote_ep,
        jdote_ep_t,
        jdote_ep_v,
        jdote_ep_mu
    ) = a
    
    jdote_ep_v_init = jdote_ep_v

    jdote_ep_tloc = jdote_ep[i_time]

    # --------------------------------------------------------
    # SMOOTHENING
    # --------------------------------------------------------

    jdote_ep_mu, jdote_ep_v, jdote_ep_tloc = smoothening(
        jdote_ep_mu,
        jdote_ep_v,
        jdote_ep,
        i_time,
        unsampling_rate=6
    )

    # --------------------------------------------------------
    # SYMMETRIC COLOR LIMITS
    # --------------------------------------------------------

    vmax = np.max(jdote_ep_tloc)
    vmin = np.min(jdote_ep_tloc)

    
    if path==path_maxw_TH10 or path==path_SD_aniso:
        shifted = np.roll(jdote_ep_mu, 1)
        shifted[0] = 0
        jdote_ep_mu=shifted
    
    # --------------------------------------------------------
    # PCOLORMESH
    # --------------------------------------------------------

    heatmap2 = ax1.pcolormesh(
        jdote_ep_v,
        jdote_ep_mu,
        jdote_ep_tloc,
        shading='auto',
        cmap='RdBu_r',
        rasterized=True,
        vmin=vmin,
        vmax=vmax
    )

    # --------------------------------------------------------
    # TOP COLORBAR
    # --------------------------------------------------------

    from mpl_toolkits.axes_grid1 import make_axes_locatable
    divider = make_axes_locatable(ax1)
    cax = divider.append_axes("top", size="5%", pad=0.2)

    cbar = fig1.colorbar(
        heatmap2,
        cax=cax,
        orientation='horizontal'
    )

    # fewer ticks
    cbar.locator = MaxNLocator(nbins=3)

    # cleaner formatting
    cbar.formatter = FormatStrFormatter('%.1e')

    cbar.update_ticks()

    # smaller ticks on colorbar
    cbar.ax.tick_params(
        labelsize=5,
        pad=1,
        length=2
    )

    # ticks on top
    cbar.ax.xaxis.set_ticks_position('top')

    # --------------------------------------------------------
    # LABELS
    # --------------------------------------------------------

    ax1.set_xlabel(r'$v_\parallel/c_s$')

    if ax1 == axs[0]:

        ax1.set_ylabel(r'$\mu B_0/T_i$')

    # --------------------------------------------------------
    # RESONANCE CURVE
    # --------------------------------------------------------

    tmin = 10000
    tmax = 30000

    mu_res = res_curve(path, 5, tmin, tmax)

    ax1.plot(
        jdote_ep_v_init,
        mu_res,
        color='black',
        linewidth=0.8
    )

    # --------------------------------------------------------
    # LIMITS
    # --------------------------------------------------------

    ax1.set_xlim(-5, 5)

    ax1.set_ylim(0.18, 10)

    # --------------------------------------------------------
    # REDUCE TICK DENSITY
    # --------------------------------------------------------

    ax1.locator_params(axis='x', nbins=4)
    ax1.locator_params(axis='y', nbins=4)

    # --------------------------------------------------------
    # PANEL LABEL
    # --------------------------------------------------------

    ax1.text(
        0.03,
        0.96,
        panel,
        transform=ax1.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )


#fig1.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/MPR_all.pdf', bbox_inches='tight')
