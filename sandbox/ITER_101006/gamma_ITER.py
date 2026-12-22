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
        "legend.fontsize": 6.5,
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

path_ES_EP_adele='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/maxwellian-EP/T_prof/ES/nH01_dt20/orb5_res.h5'
path_ES_noEP_adele='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/ES_adiabatic/dt20_4species/orb5_res.h5'
path_ES_noEP_kinele='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/ES_kinetic/dt20_4species/orb5_res.h5'

path_EM_EP_10perc='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/slowingdown-EP/EM_dt20_nH10/orb5_res.h5'

path_EM_noEP='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/EM_kinetic/dt10_4species/orb5_res.h5'
path_EM_EP='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/maxwellian-EP/T_prof/EM/nH01_dt20/orb5_res.h5'
path_SD_test_1='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/slowingdown-EP/ES_dt30_nH01/orb5_res.h5'

tmin=30000
tmax=200000
tmin_EM=40000
tmax_EM=100000
i_s_ITG1=100
i_s_ITG2=46
i_s_TEM=297
nsel_itg_loc='loc_s'


#NEW SIMS WITH EM 10perc EP

slopes, stderrs = gamma_box_slopes(path_EM_EP_10perc,119, 10000, 50000,nsel_itg_loc)
gamma_ITG_EM_EP_10,err_ITG_EM_EP_10=slopes, stderrs
print(gamma_ITG_EM_EP_10,err_ITG_EM_EP_10)
#noEP:
slopes, stderrs = gamma_box_slopes(path_ES_noEP_adele,i_s_ITG1, tmin, tmax,nsel_itg_loc)
gamma_ITG_ES_adele_noEP,err_ITG_ES_adele_noEP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_ES_noEP_adele,i_s_ITG2, tmin, tmax,nsel_itg_loc)
gamma_weakITG_ES_adele_noEP,err_weakITG_ES_adele_noEP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_ES_noEP_kinele,i_s_ITG1, tmin, tmax,nsel_itg_loc,n_boxes=2)
gamma_ITG_ES_kinele_noEP,err_ITG_ES_kinele_noEP=slopes, stderrs

'''
slopes, stderrs = gamma_box_slopes(path_ES_noEP_kinele,i_s_ITG2, tmin, tmax,nsel_itg_loc)
gamma_weakITG_ES_kinele_noEP,err_weakITG_ES_kinele_noEP=slopes, stderrs

slopes, stderrs = gamma_box_slopes(path_ES_noEP_kinele,i_s_TEM, tmin, tmax,nsel_itg_loc)
gamma_TEM_ES_noEP,err_TEM_ES_noEP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_EM_noEP,i_s_ITG1, tmin, tmax,nsel_itg_loc)
gamma_ITG_EM_noEP,err_ITG_EM_noEP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_EM_noEP,i_s_ITG2, tmin, tmax,nsel_itg_loc)
gamma_weakITG_EM_noEP,err_weakITG_EM_noEP=slopes, stderrs
'''
#EP:

slopes, stderrs = gamma_box_slopes(path_ES_EP_adele,i_s_ITG1, tmin, tmax,nsel_itg_loc)
gamma_ITG_ES_adele_EP,err_ITG_ES_adele_EP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_ES_EP_adele,i_s_ITG2, tmin, tmax,nsel_itg_loc)
gamma_weakITG_ES_adele_EP,err_weakITG_ES_adele_EP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_EM_EP,i_s_ITG1, tmin_EM, tmax_EM,nsel_itg_loc)
gamma_ITG_EM_EP,err_ITG_EM_EP=slopes, stderrs
'''
slopes, stderrs = gamma_box_slopes(path_EM_EP,i_s_ITG2, tmin_EM, tmax_EM,nsel_itg_loc)
gamma_weakITG_EM_EP,err_weakITG_EM_EP=slopes, stderrs

slopes, stderrs = gamma_box_slopes(path_EM_noEP,i_s_TEM, 60000, 110000,nsel_itg_loc)
gamma_TEM_EM_noEP,err_TEM_EM_noEP=slopes, stderrs

slopes, stderrs = gamma_box_slopes(path_EM_EP,i_s_TEM, 60000, 110000,nsel_itg_loc)
gamma_TEM_EM_EP,err_TEM_EM_EP=slopes, stderrs
'''
#SD EPs, test____________________________________
slopes, stderrs = gamma_box_slopes(path_SD_test_1,i_s_ITG1, 165000, 200000,nsel_itg_loc, n_boxes=3, min_pts_per_box=3)
gamma_ITG_ES_EP_SD1,err_ITG_ES_EP_SD1=slopes, stderrs

 
#MAIN ITG BRANCH____________________________________________________________
#fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)
ax.errorbar(0,gamma_ITG_ES_adele_noEP,err_ITG_ES_adele_noEP, marker='o',capsize=3,markersize=3, label=r'$\tilde{n}_f=0\%,\, ES$')
#ax.errorbar(0,gamma_weakITG_ES_adele_noEP,err_weakITG_ES_adele_noEP, marker='o',capsize=5, label=r'$n_f=0\%$ ES adiabatic, 2nd ITG')
#ax.errorbar(0,gamma_weakITG_ES_kinele_noEP,err_weakITG_ES_kinele_noEP, marker='o',mfc ='w',capsize=5, label=r'$n_f=0\%$ ES kinetic, 2nd ITG')

#ax.errorbar(0,gamma_TEM_ES_noEP,err_TEM_ES_noEP, marker='x',capsize=5, label=r'$n_f=0\%$ ES kinetic, TEM')

ax.errorbar(0,gamma_ITG_EM_noEP,err_ITG_EM_noEP, marker='o',mfc ='w',capsize=3,markersize=3, label=r'$\tilde{n}_f=0\%,\, EM$')
#ax.errorbar(0,gamma_weakITG_EM_noEP,err_weakITG_EM_noEP, marker='s',mfc ='w',capsize=3,markersize=3, label=r'$n_f=0$ EM, 2nd ITG')
ax.errorbar(0,gamma_ITG_ES_kinele_noEP,err_ITG_ES_kinele_noEP, marker='o',mfc ='w',capsize=3,markersize=3, label=r'$\tilde{n}_f=0\%,\, ES, \,kinetic$')



ax.errorbar(1,gamma_ITG_ES_adele_EP,err_ITG_ES_adele_EP, marker='s',capsize=3,markersize=3, label=r'$\tilde{n}_f=1\%,\,ES,\, Maxwellian$')
#ax.errorbar(1,gamma_weakITG_ES_adele_EP,err_weakITG_ES_adele_EP, marker='s',capsize=5, label=r'$n_f=1\%$ ES adiabatic 2nd ITG')

ax.errorbar(1,gamma_ITG_EM_EP,err_ITG_EM_EP, marker='s',mfc ='w',capsize=3,markersize=3, label=r'$\tilde{n}_f=1\%,\,EM,\, Maxwellian$')
ax.errorbar(1,gamma_ITG_ES_EP_SD1,err_ITG_ES_EP_SD1, marker='s',capsize=3,markersize=3, label=r'$\tilde{n}_f=1\%, \,ES,\, SD$')


#ax.errorbar(1,gamma_ITG_EM_EP_10,err_ITG_EM_EP_10, marker='s',capsize=3,markersize=3, label=r'$\tilde{n}_f=10\%, \,EM,\, SD$')

#print((gamma_ITG_ES_adele_noEP-gamma_ITG_ES_adele_EP)/gamma_ITG_ES_adele_noEP)
#print((gamma_ITG_EM_noEP-gamma_ITG_EM_EP)/gamma_ITG_EM_noEP)
ax.axhline(y=gamma_ITG_ES_adele_noEP, xmin=0, xmax=1, ls='--')
ax.axhline(y=gamma_ITG_EM_noEP, xmin=0, xmax=1, ls='--', color='orange')

ax.axhline(y=gamma_ITG_EM_EP_10, xmin=0, xmax=1, ls='--', color='k', label=r'$\tilde{n}_f=10\%, \,EM,\, SD$')
ax.set_ylim(0.000019, 0.000033)
#ax.grid()
ax.legend(loc='center')
ax.set_xlabel(r'$\tilde{n}_f, \%$')
#ax.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}$")
rc('xtick')
rc('ytick')

ax.text(
        0.03,
        0.96,
        'c)',
        transform=ax.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )

#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/slowingdown/growthrate/ITER_gamma_ITG_kin.pdf')
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/slowingdown/growthrate/ITER_gamma_ITG_kin.png', dpi=300, bbox_inches='tight')
#fig.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/UPD3_ITER_gamma_ITG_kin.pdf')


#TH scan from old sims:
fig2, ax2 = subplots(figsize=(fig_width, fig_height), constrained_layout=True)
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax2.yaxis.set_major_formatter(formatter)
# x-axis
x_nf1  = [0, 10, 100]
x_nf10 = [0, 10, 100]

# nf = 1%  (blue)
y_nf1 = [
    2.907/100000,
    2.900/100000,
    2.855/100000,
]

# estimated error bars
yerr_nf1 = [
    0.053/100000,
    0.055/100000,
    0.062/100000,
]

# nf = 10%  (orange)
y_nf10 = [
    2.908/100000,
    2.825/100000,
    2.400/100000,
]

# estimated error bars
yerr_nf10 = [
    0.053/100000,
    0.038/100000,
    0.023/100000,
]

ax2.errorbar(x_nf1,y_nf1,yerr_nf1,marker='o',capsize=3,markersize=3, label=r'$\tilde{n}_f=1\%$', color='blue')
ax2.errorbar(x_nf1,y_nf10,yerr_nf10,marker='o',capsize=3,markersize=3, label=r'$\tilde{n}_f=10\%$', color='r')
ax2.legend()
ax2.set_xlabel(r'$T_f/T_i$')
ax2.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}$")
rc('xtick')
rc('ytick')
ax2.set_ylim(0.0000235,0.0000304)
ax2.text(
        0.03,
        0.96,
        'a)',
        transform=ax2.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig2.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/UPD_ITER-gamma-TH.pdf')

'''
#WEAK ITG___________________________________________________________________
fig,ax1=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax1.yaxis.set_major_formatter(formatter)
ax1.errorbar(0,gamma_weakITG_ES_adele_noEP,err_weakITG_ES_adele_noEP, marker='o',capsize=5, label=r'$n_f=0\%$ ES adiabatic')
ax1.errorbar(0,gamma_weakITG_ES_kinele_noEP,err_weakITG_ES_kinele_noEP, marker='o',mfc ='w',capsize=5, label=r'$n_f=0\%$ ES kinetic')

#ax1.errorbar(0,gamma_TEM_ES_noEP,err_TEM_ES_noEP, marker='x',capsize=5, label=r'$n_f=0\%$ ES kinetic, TEM')
ax1.errorbar(0,gamma_weakITG_EM_noEP,err_weakITG_EM_noEP, marker='s',mfc ='w',capsize=5, label=r'$n_f=0$ EM')

ax1.errorbar(1,gamma_weakITG_ES_adele_EP,err_weakITG_ES_adele_EP, marker='s',capsize=5, label=r'$n_f=1\%$ ES adiabatic')
ax1.errorbar(1,gamma_weakITG_EM_EP,err_weakITG_EM_EP, marker='s',mfc ='w',capsize=5, label=r'$n_f=1\%$ EM')


ax1.grid()
ax1.legend(fontsize=16)

ax1.set_xlabel(r'$\tilde{n}_f, \%$', fontsize=18)
ax1.set_ylabel(r"$\gamma/\Omega_{ci}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/slowingdown/growthrate/ITER_gamma_ITG_harmonic.pdf')



#TEM_______________________________________________________________________

fig,ax2=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax2.yaxis.set_major_formatter(formatter)
ax2.errorbar(0,gamma_TEM_ES_noEP,err_TEM_ES_noEP, marker='x',capsize=5, label=r'$n_f=0\%$ ES kinetic, TEM')
ax2.errorbar(0,gamma_TEM_EM_noEP,err_TEM_EM_noEP, marker='x',capsize=5, label=r'$n_f=0\%$ EM, TEM')
ax2.errorbar(1,gamma_TEM_EM_EP,err_TEM_EM_EP, marker='x',capsize=5, label=r'$n_f=1\%$ EM, TEM')

ax2.grid()
ax2.legend(fontsize=16)

ax2.set_xlabel(r'$\tilde{n}_f, \%$', fontsize=18)
ax2.set_ylabel(r"$\gamma/\Omega_{ci}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
tight_layout()

#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/slowingdown/growthrate/ITER_gamma_TEM.pdf')
'''


''' 
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter

fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True, figsize=(7,6), gridspec_kw={'height_ratios': [1,1]})

formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))

# -------------------------
# Plot on both axes
# -------------------------
for ax in (ax1, ax2):
    ax.yaxis.set_major_formatter(formatter)

    ax.errorbar(0,gamma_ITG_ES_noEP_dt20 ,err_ITG_ES_noEP_dt20,mfc ='w', marker='o',capsize=5, label=r'$n_f=0\%$ ES, $dt=20$')
    ax.errorbar(0,gamma_ITG_ES_noEP_dt50 ,err_ES_noEP_dt50,mfc ='w', marker='o',capsize=5, label=r'$n_f=0\%$ ES, $dt=50$')
    ax.errorbar(0,gamma_ITG_EM_noEP_dt20 ,err_EM_noEP_dt20, marker='s',capsize=5, label=r'$n_f=0\%$ EM, $dt=20$')
    ax.errorbar(0,gamma_ITG_KBM_noEP_dt20 ,err_KBM_noEP_dt20, marker='o',capsize=5, label=r'KBM, EM, no EP, $dt=20$')

    ax.errorbar(1,gamma_ES_EP_dt20 ,err_ES_EP_dt20, marker='o',mfc ='w',capsize=5, label=r'$n_f=1\%$ ES, $dt=20$')
    ax.errorbar(1,gamma_EM_EP_dt20 ,err_EM_EP_dt20, marker='s',capsize=5, label=r'$n_f=1\%$ EM, $dt=20$')
    ax.errorbar(1,gamma_EM_EP_dt30 ,err_EM_EP_dt30, marker='s',capsize=5, label=r'$n_f=1\%$ EM, $dt=30$')

    ax.grid()

# -------------------------
# Zoom each y-axis
# -------------------------
ax1.set_ylim(6.5e-5, 7.5e-5)    # KBM region
ax2.set_ylim(1.95e-5, 2.35e-5)  # ITG region

# -------------------------
# Decorations
# -------------------------
ax2.set_xlabel(r'$\tilde{n}_f, \%$', fontsize=18)
ax1.set_ylabel(r"$\gamma/\Omega_{ci}$", fontsize=18)
ax2.set_ylabel(r"$\gamma/\Omega_{ci}$", fontsize=18)

# Add "break marks" to indicate discontinuity
ax1.spines['bottom'].set_visible(False)
ax2.spines['top'].set_visible(False)
ax1.tick_params(labeltop=False)  # don't show tick labels on top plot
d = .015  # size of diagonal lines
kwargs = dict(transform=ax1.transAxes, color='k', clip_on=False)
ax1.plot((-d,+d), (-d,+d), **kwargs)        # top-left diagonal
ax1.plot((1-d,1+d), (-d,+d), **kwargs)      # top-right diagonal
kwargs.update(transform=ax2.transAxes)      # switch to the bottom axes
ax2.plot((-d,+d), (1-d,1+d), **kwargs)      # bottom-left diagonal
ax2.plot((1-d,1+d), (1-d,1+d), **kwargs)    # bottom-right diagonal

# Legend (o
'''
