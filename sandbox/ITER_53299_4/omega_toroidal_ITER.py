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
from omega import omega_toroidal_scan
from kperp import n_kperp_convertion_folder
path_ogyropsi='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n120/ogyropsi.ITER_53299_4_1.0.h5'
path_ES='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP'
path_ES="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/ITG/ES_adele_noEP"


fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)

n_arr, omega_scan=omega_toroidal_scan(path_ES, i_s=0, tmin=20000, tmax=200000, nsel_sound_units=True, nsel_itg_loc='max_s', nsel_mode='fft')
#plot(n_arr[1:], omega_scan[1:], marker='o')
kperprho=n_kperp_convertion_folder(path_ES, path_ogyropsi, tmin=20000, tmax=200000)
ax.plot(kperprho[0:-2], omega_scan[0:-2], marker='o')
ax.set_xlabel(r'$k_\theta\rho_s$', fontsize=18)
#ax.set_xlim(0,1)
formatter = FuncFormatter(lambda x, _: f'{x:g}')
ax.xaxis.set_major_formatter(formatter)

ax.grid()
ax.legend(fontsize=16)

ax.set_ylabel(r"$\omega\cdot(c_s/R)^{-1}$", fontsize=18)
#ax.set_ylabel(r"$\gamma\cdot\Omega_{ci}^{-1}\cdot10^{-5}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
fig.tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/53299_4/omega_toroidal_ITER_aver_s.pdf', dpi=300)
