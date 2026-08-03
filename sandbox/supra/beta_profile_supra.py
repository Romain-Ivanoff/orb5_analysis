from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from matplotlib.ticker import ScalarFormatter

import os
import re
import sys
path_3201='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/simplified_equil/noEP/toroidal_scan/high_n/n170_dt10_ntot7/orb5_res.h5'

path_EM_noEP='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/ITER/no-EP/EM_kinetic/dt20_4species/orb5_res.h5'

m400_n60_dt1_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt1/orb5_res.h5'
path_2761='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/toroidal_scan/n120/orb5_res.h5'
n40_EM='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/toroidal_scan/n40/orb5_res.h5'
n80_EM='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/toroidal_scan/n80/orb5_res.h5'
n100_EM='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/toroidal_scan/n100/orb5_res.h5'
n20_EM='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/toroidal_scan/n20/orb5_res.h5'

#path=path_EM_noEP
path=n40_EM
struct=File(path,'r')

beta_gen=array(struct["equil/profiles/generic/beta"])
lx=array(struct["equil/profiles/generic/lx"])
beta_el_1=array(struct["equil/profiles/electrons/beta"])
#beta_deu=array(struct["equil/profiles/D/beta"])
q=array(struct["/equil/profiles/generic/q"])
sgrid_eq=array(struct["equil/profiles/generic/sgrid_eq"])
#s_d=array(struct["equil/profiles/D/s_prof"])
s_el_1=array(struct["equil/profiles/electrons/s_prof"])
struct.close()

struct=File(path_3201,'r')
beta_el_2=array(struct["equil/profiles/electrons/beta"])
s_el_2=array(struct["equil/profiles/electrons/s_prof"])
struct.close()


fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-2, 2))
ax.yaxis.set_major_formatter(formatter)

ax.set_xlabel(r'$s$', fontsize=18)

formatter = FuncFormatter(lambda x, _: f'{x:g}')
ax.xaxis.set_major_formatter(formatter)
#ax.plot(s_el,lx)
ax.plot(s_el_1,beta_el_1, label='2761',color='g')
ax.plot(s_el_2,beta_el_2, label='3201',color='b')
ax.grid()
ax.legend(fontsize=16, loc=1)

ax.set_ylabel(r"$q$", fontsize=18)
ax.set_ylabel(r"$\beta$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
fig.tight_layout()
#ax.set_ylim(0, 5000)

#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/eq_profiles/q_supra_2761.pdf')
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/eq_profiles/beta_supra_2761_comp.png')


#plot(s_d,sgrid_eq)
#plot(s_el**2,sgrid_eq)


#plot(s_el,beta_el)


#print(np.shape(s_d), np.shape(sgrid_eq))