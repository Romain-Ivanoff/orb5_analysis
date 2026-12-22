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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from amplitude_phi import *

#__________________________________________
#compilers comparison

figure(figsize=(7, 6))

EM_n20='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/noEP/n20/orb5_res.h5'
EM_n10_high='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/noEP/n10_dt2_m_real/orb5_res.h5'
base_path_EM_Max='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/beta01perc_m1800/Maxwellian/'
ITER_101006='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/EM_kinetic/dt20_4species_full/orb5_res.h5'
iter_kinele='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/ES_kinetic/dt20_4species/orb5_res.h5'
path_EM_sim=base_path_EM_Max+'TH'+str(100)+'/orb5_res.h5'


ES_TH10='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/maxwellian/temperature_scan/pitagora/lin-n20-nH10-TH10/orb5_res.h5'
TH10_EM_Max_beta01p_m1800='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/beta01perc_m1800/Maxwellian/TH10/orb5_res.h5'
TH10_EM_Max_beta01p_m400='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/beta01perc/Maxwellian/TH10/orb5_res.h5'
TH10_EM_Max_beta1p_m400='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/beta1perc/Maxwellian/TH10/orb5_res.h5'
TH10_EM_Max_beta001p_m400='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/Maxwellian/TH10/orb5_res.h5'

n10_real_m='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/noEP/n10_dt2_m_real/orb5_res.h5'
n10='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/paper_sims/adhoc/EM/noEP/n10/orb5_res.h5'

"""amplitude_phi_max(ES_TH10,'ES')
amplitude_phi_max(TH10_EM_Max_beta01p_m1800,'b0.1% m1800')
amplitude_phi_max(TH10_EM_Max_beta01p_m400,'b0.1% m400')
amplitude_phi_max(TH10_EM_Max_beta1p_m400,'b1% m400')
amplitude_phi_max(TH10_EM_Max_beta001p_m400,'b0.01% m400')
"""

#amplitude_phi_max(n10_real_m,'m1800')
#amplitude_phi_max(n10,'m400')



grid()
legend(fontsize=14)

#xlim(-0.5, 10)
#ylim(7*10**(-10),4.6*10**(-7))
tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/adhoc/maxwellian/potential/EM_potential_beta_comp.pdf')


phi_space_plot(TH10_EM_Max_beta01p_m1800, i_t=-1, smin=None, smax=None)
phi_space_plot(TH10_EM_Max_beta01p_m400, i_t=-1, smin=None, smax=None)
phi_space_plot(TH10_EM_Max_beta1p_m400, i_t=-1, smin=None, smax=None)
phi_space_plot(TH10_EM_Max_beta001p_m400, i_t=-1, smin=None, smax=None)
phi_space_plot(ES_TH10, i_t=-1, smin=None, smax=None)




'''
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH1-TH100/orb5_res.h5', r'$n_f=1\%,T_f=100$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH5-TH20/orb5_res.h5', r'$n_f=5\%,T_f=20$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH10-TH10/orb5_res.h5', r'$n_f=10\%,T_f=10$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH20-TH05/orb5_res.h5', r'$n_f=20\%,T_f=5$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH25-TH04/orb5_res.h5', r'$n_f=25\%,T_f=4$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH50-TH02/orb5_res.h5', r'$n_f=50\%,T_f=2$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH100-TH01/orb5_res.h5', r'$n_f=100\%,T_f=1$')
ampltude_phi_legend('Alexey-case/const-beta/pitagora/lin-n20-nH10-TH00/orb5_res.h5', r'$n_f=0,T_f=0$')
legend(fontsize=14)
grid()
tight_layout()
#savefig('../Alexey-case/gamma_ITG/const_beta/Pictures/phi_t_evol.pdf')
'''
1
'''

path_test='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/maxwellian/ES/adiabatic_electrons/const_beta_scan/pitagora/new-compiler/lin-n20-nH1-TH100/orb5_res.h5'
print(ITG_peak_finder(path_test,i_time=-1))
'''

#ampltude_phi_legend('/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/slowingdown/ES/adiabatic_electrons/temperature_scan/pitagora/anisotropic/lin-n20-nH10-TH30/orb5_res.h5','new',i_s=120)
1




