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

from omega import *


supra_3201='/media/test-Samsung-SSD/roma/Work/simulations/supra/simplified_equil/noEP/toroidal_scan/high_n'
supra_2761='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan'
path_2761_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan'
adhoc_base='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/noEP/toroidal_scan/lx360'
n_scan,omega_scan=omega_toroidal_scan(supra_2761, i_s=0, tmin=30000,tmax=200000, nsel_sound_units=True)
n_scan_EM,omega_scan_EM=omega_toroidal_scan(path_2761_EM, i_s=0, tmin=20000,tmax=200000, nsel_sound_units=True)


fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
    
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)
ax.plot(n_scan,omega_scan, marker='o', label=r'$\tilde{n}_f=10\%$')
ax.plot(n_scan_EM,omega_scan_EM, marker='o', label=r'$\tilde{n}_f=10\%$')

#ax.set_ylim(0.00062,0.00063)
#ax.set_xlim(-2,55)
ax.grid()
#ax.legend(fontsize=16)
fig.tight_layout()
ax.set_xlabel(r'$n$', fontsize=18)
ax.set_ylabel(r"$\omega\cdot(c_s/R)^{-1}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/omega/omega_toroidal_profile_supra2761.pdf')
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/omega/omega_toroidal_profile_supra2761.png', dpi=300)
