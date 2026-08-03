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
#from potential_space import *
from gamma import gamma_box_slopes
from ITG_peakfinder import ITG_peak_finder
figure(figsize=(7, 6))


n60_dt5_ntot6_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e6_ns512_dt5_full/orb5_res.h5'
n60_dt5_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e7_ns512_dt5_full/orb5_res.h5'
n60_dt20_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e7_ns512_dt20/orb5_res.h5'

#n40_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n40/orb5_res.h5'
#n80_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n80/orb5_res.h5'
n100_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n100/orb5_res.h5'
n120_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n120/orb5_res.h5'
n140_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n140/orb5_res.h5'
n170_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n10/orb5_res.h5'
n200_ES='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n200/orb5_res.h5'

n10_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n10_m400/orb5_res.h5'
n30_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n30_m400/orb5_res.h5'
n40_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n40/orb5_res.h5'
n80_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n80/orb5_res.h5'
n100_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n100/orb5_res.h5'
n20_EM='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n20/orb5_res.h5'

EM_m400_n30='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/toroidal_scan/n30_m400/orb5_res.h5'
n100_dt10_ntot7_s04_08='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n100_smin04_smax08_ntot6e7_ns512_dt10/orb5_res.h5'
n100_dt10_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns512_dt10/orb5_res.h5'
n100_dt5_ntot7_s03_09_ns1024='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns1024_dt5/orb5_res.h5'
n100_dt5_ntot6_s03_09_ns512='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'
n100_dt5_ntot7_s03_09_ns512='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'


m200_n60_dt5_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'
m200_n60_dt5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'
m200_n60_dt2_5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt2_5/orb5_res.h5'
m200_n60_dt1_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt1/orb5_res.h5'
m200_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m200_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'


m400_n60_dt5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'
m400_n60_dt2_5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt2_5/orb5_res.h5'
m400_n60_dt1_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt1/orb5_res.h5'

m400_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m400_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'

m800_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m800_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'
m800_n60_dt5_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'


#ES sims 2761 SUPRA__________________________
#_________n=60_______________________________
'''
amplitude_phi_max(n60_dt20_ntot7_s03_09,r'$n=60,dt=20, s=03\dots09, 10^7$')
amplitude_phi_max(n60_dt5_ntot7_s03_09,r'$n=60, dt=5, s=03\dots09, 10^7$')
amplitude_phi_max(n60_dt5_ntot6_s03_09,r'$n=60,dt=5, s=03\dots09, 10^6$')
'''
#_________n=100______________________________
'''
amplitude_phi_max(n100_dt5_ntot6_s03_09_ns512,r'$n=100, dt=5, s=03\dots09, 10^6$')
amplitude_phi_max(n100_dt5_ntot7_s03_09_ns512,r'$n=100, dt=5, s=03\dots09, 10^7$')
amplitude_phi_max(n100_dt5_ntot7_s03_09_ns1024,r'$n=100, dt=5, s=03\dots09, 10^7$')

amplitude_phi_max(n100_dt10_ntot7_s04_08,r'$n=100, dt=10, s=04\dots08, 10^7$')
amplitude_phi_max(n100_dt10_ntot7_s03_09,r'$n=100, dt=10, s=03\dots09, 10^7$')
amplitude_phi_max(n100_dt5_ntot7_s03_09_ns1024,r'$n=100, dt=5, s=03\dots09, 10^7$')
'''
#EM sims 2761 SUPRA__________________________
'''
plot(5000,10, label=r'$n=60, s=03\dots09:$',color='w')

amplitude_phi_max(m200_n60_dt5_ntot6,r'$m_H/m_e=200, dt=5, 10^6$')
amplitude_phi_max(m200_n60_dt5_ntot7,r'$m_H/m_e=200, dt=5, 10^7$')
amplitude_phi_max(m200_n60_dt2_5_ntot7,r'$m_H/m_e=200, dt=2.5, 10^7$')
amplitude_phi_max(m200_n60_dt1_ntot7,r'$m_H/m_e=200, dt=1, 10^7$')
amplitude_phi_max(m200_n60_dt05_ntot6,r'$m_H/m_e=200, dt=0.5, 10^6$')
amplitude_phi_max(m200_n60_dt05_ntot7,r'$m_H/m_e=200, dt=0.5, 10^7$')


amplitude_phi_max(m400_n60_dt5_ntot7,r'$m_H/m_e=400, dt=5, 10^7$')
#amplitude_phi_max(m400_n60_dt2_5_ntot7,r'$m_H/m_e=400, dt=2.5, 10^7$')
#amplitude_phi_max(m400_n60_dt1_ntot7,r'$m_H/m_e=400, dt=1, 10^7$')
#amplitude_phi_max(m400_n60_dt05_ntot6,r'$m_H/m_e=400, dt=0.5, 10^6$')
#amplitude_phi_max(m400_n60_dt05_ntot7,r'$m_H/m_e=400, dt=0.5, 10^7$')

amplitude_phi_max(m800_n60_dt5_ntot6,r'$m_H/m_e=800, dt=5, 10^6$')
amplitude_phi_max(m800_n60_dt05_ntot6,r'$m_H/m_e=800, dt=0.5, 10^6$')
amplitude_phi_max(m800_n60_dt05_ntot7,r'$m_H/m_e=800, dt=0.5, 10^7$')
'''

#amplitude_phi_max(n40,r'$n=40,dt=20, s=02\dots08, 10^7$')
#amplitude_phi_max(n60_dt20_ntot7_s03_09,r'$n=60,dt=20, s=03\dots09, 10^7$')
#amplitude_phi_max(n80,r'$n=80,dt=20, s=02\dots08, 10^7$')
'''amplitude_phi_max(n100_dt10_ntot7_s03_09,r'$n=100,dt=10, s=03\dots09, 10^7$')
amplitude_phi_max(n100_ES,r'$n=100,dt=20, s=02\dots08, 10^7$')
amplitude_phi_max(n120_ES,r'$n=120,dt=20, s=02\dots08, 10^7$')
amplitude_phi_max(n140_ES,r'$n=140,dt=20, s=02\dots08, 10^7$')
amplitude_phi_max(n170_ES,r'$n=170,dt=20, s=02\dots08, 10^7$')
amplitude_phi_max(n200_ES,r'$n=200,dt=20, s=02\dots08, 10^7$')#
'''
amplitude_phi_max(n10_EM,r'$n=10,dt=, s=02\dots08, 10^7$')
amplitude_phi_max(n20_EM,r'$n=20,dt=, s=02\dots08, 10^7$')
amplitude_phi_max(n30_EM,r'$n=30,dt=, s=02\dots08, 10^7$')
amplitude_phi_max(n40_EM,r'$n=40,dt=, s=02\dots08, 10^7$')
amplitude_phi_max(m200_n60_dt5_ntot7,r'$n=60,dt=, s=02\dots08, 10^7$')
#amplitude_phi_max(n80_EM,r'$n=80,dt=, s=02\dots08, 10^7$')
#amplitude_phi_max(n100_EM,r'$n=100,dt=, s=02\dots08, 10^7$')



#amplitude_phi_max(m400_n60_dt5_ntot7,r'$m_H/m_e=400, dt=5, 10^7$')
#amplitude_phi_max(n60_dt20_ntot7_s03_09,r'$ES$')



'''amplitude_phi_max(m200_n60_dt5_ntot7,r'$m_H/m_e=200, dt=5, 10^7$')
amplitude_phi_max(m400_n60_dt5_ntot7,r'$m_H/m_e=400, dt=5, 10^7$')
amplitude_phi_max(m800_n60_dt5_ntot6,r'$m_H/m_e=800, dt=5, 10^6$')'''

grid()
legend(fontsize=12)
#xlim(0, 5000)
#ylim(1e-4, 1e-3)
ax = gca()
tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/potential/2761_convergence/phi_convergence_ES_n60.pdf', dpi=300)
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/potential/2761_convergence/phi_convergence_ES_n100-200.pdf', dpi=300)

#phi_space_plot(n40_ES,-1)
#phi_space_plot(n200_ES,-1)

phi_space_plot(n10_EM,-1)
phi_space_plot(n20_EM,-1)
phi_space_plot(n30_EM,-1)
phi_space_plot(n40_EM,-1)
#phi_space_plot(n80_EM,-1)
#phi_space_plot(n100_EM,-1)
'''phi_space_plot(n20_EM,-1)
phi_space_plot(n40_EM,100)
phi_space_plot(n80_EM,-1)
phi_space_plot(n100_EM,-1)
'''
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/potential/2761_convergence/phi_sc_ES_dt20_n200_ntot7.pdf', dpi=300)

'''gamma_dt5_n7=(gamma_box_slopes(path_kin_n110_dt5_n7,i_s=0, tmin=35000, tmax=60000, n_boxes=4, min_pts_per_box=8,nsel_itg_loc='max_all_space'))[0]
gamma_dt10_n7=(gamma_box_slopes(path_kin_n110_dt10_n7,i_s=0, tmin=35000, tmax=60000, n_boxes=4, min_pts_per_box=8,nsel_itg_loc='max_all_space'))[0]
gamma_dt10_n7_high=(gamma_box_slopes(path_kin_n110_dt10_n7_high,i_s=0, tmin=35000, tmax=60000, n_boxes=4, min_pts_per_box=8,nsel_itg_loc='max_all_space'))[0]
gamma_dt5_n8=(gamma_box_slopes(path_kin_n110_dt5_n8,i_s=0, tmin=35000, tmax=60000, n_boxes=4, min_pts_per_box=8,nsel_itg_loc='max_all_space'))[0]

print(min(gamma_dt5_n8,gamma_dt10_n7_high,gamma_dt10_n7,gamma_dt5_n7)/max(gamma_dt5_n8,gamma_dt10_n7_high,gamma_dt10_n7,gamma_dt5_n7))
print(gamma_dt10_n7_high*10**5,gamma_dt10_n7*10**5,gamma_dt5_n7*10**5,gamma_dt5_n8*10**5)
'''
#phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
#plot_2D(path_dt10_ntot7, -1)
#print(ITG_peak_finder(path_dt10_ntot6, tmin=10000, tmax=60000))
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/supra/phi_convergence.pdf', dpi=300)
1

