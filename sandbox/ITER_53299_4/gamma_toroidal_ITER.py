from h5py import *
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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from gamma import *
from kperp import n_kperp_convertion_folder_adhoc
from kperp import n_kperp_convertion_folder

def spectrum_prod(base_path, path_ogyropsi,tmin,tmax, nsel_sound_units=False):
    n, gamma, err=gamma_toroidal_scan(base_path,i_s=0, nsel_itg_loc='max_all_space', tmin=tmin, tmax=tmax, n_boxes=4,min_pts_per_box=8,nsel_sound_units=nsel_sound_units)
    kperprho=n_kperp_convertion_folder(base_path, path_ogyropsi, tmin=tmin, tmax=tmax)


    return n,kperprho, gamma, err

def plot_curve(base_path, path_ogyropsi,tmin,tmax, ax, label='test',color='k', nsel_n_refernce=False, nsel_sound_units=False):
    n,kperprho, gamma, err=spectrum_prod(base_path, path_ogyropsi,tmin,tmax,nsel_sound_units)
    if nsel_sound_units==False:
        ax.errorbar(kperprho, gamma*10**5, err*10**5, label=label,marker='o',capsize=5,color=color)
    else:
        ax.errorbar(kperprho, gamma, err, label=label,marker='o',capsize=5,color=color)

    if nsel_n_refernce==True:
        ax_top = ax.twiny()

        ax_top.set_xlim(ax.get_xlim())

        labels_fmt = [f"{v:g}" for v in n]

        ax_top.set_xticks(kperprho)
        ax_top.set_xticklabels(labels_fmt)
        ax_top.tick_params(axis='x', labelrotation=0, labelcolor=color)
        ax_top.set_xlabel(r'n', fontsize=18, color=color)
    return

ogorpsi_path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n120/ogyropsi.ITER_53299_4_1.0.h5'
#path_ES='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan'
path_ES='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP'
path_ES="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/ITG/ES_adele_noEP"
#path_ES="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/ITG/ES_adele_noEP"


fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)

plot_curve(base_path=path_ES, path_ogyropsi=ogorpsi_path,tmin=50000,tmax=200000, ax=ax, label='ES',color='r', nsel_n_refernce=False, nsel_sound_units=True)

ax.set_xlabel(r'$k_\theta\rho_s$', fontsize=18)
#ax.set_xlim(0,1)
formatter = FuncFormatter(lambda x, _: f'{x:g}')
ax.xaxis.set_major_formatter(formatter)

ax.grid()
ax.legend(fontsize=16)

ax.set_ylabel(r"$\gamma\cdot(c_s/R)^{-1}$", fontsize=18)
#ax.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}\cdot10^{-5}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
fig.tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/growthrate/gamma_toroidal_2761_renorm.pdf')
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/growthrate/gamma_toroidal_2761_renorm.png', dpi=300)
