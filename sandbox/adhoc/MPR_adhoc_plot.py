import sys
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.pyplot import *
from matplotlib.ticker import FormatStrFormatter, MaxNLocator

sys.path.append("/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/")
from MPR import (
    extract_TH_number,
    jdote_extraction,
    res_curve,
    smoothening,
)

path_maxw = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH10/orb5_res.h5"
path_SD_iso = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/isotropic/lin-n20-nH10-TH05/orb5_res.h5"
path_SD_aniso = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/anisotropic/lin-n20-nH10-TH05/orb5_res.h5"
path_maxw_TH05 = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH05/orb5_res.h5"
path_maxw_TH01 = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH01/orb5_res.h5"
path_maxw_TH02 = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH02/orb5_res.h5"
path_maxw_TH10 = "/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/MPR/lin-n20-nH10-TH10/orb5_res.h5"

# ============================================================
# PUBLICATION STYLE
# ============================================================

rcParams.update(
    {
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 7,
        "axes.labelsize": 8,
        "axes.titlesize": 8,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "legend.fontsize": 6,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.linewidth": 0.6,
        "lines.linewidth": 0.9,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "legend.frameon": False,
    }
)

# ============================================================
# PATHS
# ============================================================

paths = [
    path_maxw_TH10,
    path_maxw_TH01,
    path_SD_aniso,
]

panel_labels = ["a)", "b)", "c)"]

# ============================================================
# FIGURE
# ============================================================

fig1, axs = subplots(1, 3, figsize=(7.0, 2.6), sharey=True)

# ============================================================
# LOOP OVER PANELS
# ============================================================

for ax1, path, panel in zip(axs, paths, panel_labels):

    i_time = -1
    TH = extract_TH_number(path)
    a = jdote_extraction(path, specie="D")

    (
        jdote_i,
        jdote_i_t,
        jdote_i_v,
        jdote_i_mu,
        jdote_ep,
        jdote_ep_t,
        jdote_ep_v,
        jdote_ep_mu,
    ) = a

    jdote_ep_v_init = jdote_ep_v
    jdote_ep_tloc = jdote_ep[i_time]

    if path == path_maxw_TH02:
        jdote_ep = jdote_ep  # /5

    # Normalize to local maximum (ensures 0 is white and scale is [-1, 1])
    jdote_ep = jdote_ep / np.max(jdote_ep)
    vmin = -1.0
    vmax = 1.0

    # --------------------------------------------------------
    # SMOOTHENING
    # --------------------------------------------------------
    unsampling_rate = 6
    if path == path_maxw_TH10:
        unsampling_rate = 12

    jdote_ep_mu, jdote_ep_v, jdote_ep_tloc = smoothening(
        jdote_ep_mu,
        jdote_ep_v,
        jdote_ep,
        i_time,
        unsampling_rate=unsampling_rate,
    )

    if path == path_maxw_TH10 or path == path_SD_aniso:
        shifted = np.roll(jdote_ep_mu, 1)
        shifted[0] = 0
        jdote_ep_mu = shifted

    # --------------------------------------------------------
    # PCOLORMESH
    # --------------------------------------------------------
    heatmap2 = ax1.pcolormesh(
        jdote_ep_v,
        jdote_ep_mu,
        jdote_ep_tloc,
        shading="auto",
        cmap="RdBu_r",
        rasterized=True,
        vmin=vmin,
        vmax=vmax,
    )

    # --------------------------------------------------------
    # LABELS
    # --------------------------------------------------------
    ax1.set_xlabel(r"$v_\parallel/c_s$")

    if ax1 == axs[0]:
        ax1.set_ylabel(r"$\mu B_0/T_i$")

    # --------------------------------------------------------
    # RESONANCE CURVE
    # --------------------------------------------------------
    tmin = 10000
    tmax = 30000

    mu_res = res_curve(path, 10, tmin, tmax)
    ax1.plot(jdote_ep_v_init, mu_res, color="black", linewidth=0.8)

    # --------------------------------------------------------
    # LIMITS & TICKS
    # --------------------------------------------------------
    ax1.set_xlim(-5, 5)
    ax1.set_ylim(0.18, 10)

    ax1.locator_params(axis="x", nbins=4)
    ax1.locator_params(axis="y", nbins=4)

    # --------------------------------------------------------
    # PANEL LABEL
    # --------------------------------------------------------
    ax1.text(
        0.03,
        0.96,
        panel,
        transform=ax1.transAxes,
        fontsize=8,
        va="top",
        ha="left",
        color="black",
    )

# ============================================================
# SINGLE TOP COLORBAR (SPANS ALL THREE SUBPLOTS)
# ============================================================

cbar = fig1.colorbar(
    heatmap2,
    ax=axs,
    location="top",
    orientation="horizontal",
    pad=0.05,  # Spacing between plots and colorbar
    shrink=1,  # Adjust length of colorbar
    aspect=80,  # Thickness ratio
)

cbar.set_ticks([-1.0, 0.0, 1.0])
cbar.ax.tick_params(labelsize=6, pad=1, length=2)
cbar.ax.xaxis.set_ticks_position("top")
cbar.ax.xaxis.set_label_position("top")
cbar.set_label(
    r"$\mathcal{P} / |\mathcal{P}_{\max}|$",
    fontsize=7,
    labelpad=3,
)

#plt.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/UPD_MPR_all.pdf', bbox_inches='tight')
plt.show()