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
from ITG_peakfinder import ITG_peak_finder
figure(figsize=(7, 6))
ES_dt10_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt10_ntot7_s03_08/orb5_res.h5'
ES_dt20_ntot6_s04_07='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt20_ntot6_s04_07/orb5_res.h5'
ES_dt20_ntot7_s04_07='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt20_ntot7_s04_07/orb5_res.h5'
ES_dt30_ntot6_s04_07='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt30_ntot6_s04_07/orb5_res.h5'

m200_dt2_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh200/n100_dt2_ntot7_s03_08/orb5_res.h5'
m200_dt2_ntot8_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh200/n100_dt2_ntot8_s03_08/orb5_res.h5'
m200_dt5_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh200/n100_dt5_ntot7_s03_08/orb5_res.h5'
m200_dt10_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh200/n100_dt10_ntot7_s03_08/orb5_res.h5'

m400_dt2_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh400/n100_dt2_ntot7_s03_08/orb5_res.h5'
m400_dt2_ntot8_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh400/n100_dt2_ntot8_s03_08/orb5_res.h5'
m400_dt5_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh400/n100_dt5_ntot7_s03_08/orb5_res.h5'
m400_dt10_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/mh400/n100_dt10_ntot7_s03_08/orb5_res.h5'
path_nf10_PFPO='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/slowingdown-EP/test/nf10/orb5_res.h5'


'''n40='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n40/orb5_res.h5'
n60='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n60/orb5_res.h5'
n80='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n80/orb5_res.h5'
n80_dt10='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n80_dt10/orb5_res.h5'
n100='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt10_ntot7_s03_08/orb5_res.h5'
n120='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n120/orb5_res.h5'
n140='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n140/orb5_res.h5'
n160='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n160/orb5_res.h5'
n180='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n180/orb5_res.h5'
'''

n40='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n40/orb5_res.h5'
n60='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n60/orb5_res.h5'
n80='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n80/orb5_res.h5'
n100='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n100/orb5_res.h5'
n120='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n120/orb5_res.h5'
n140='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n140/orb5_res.h5'
n160='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n160/orb5_res.h5'
n180='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/reduced_window/noEP/n180/orb5_res.h5'



path_n=[n40,n60,n80,n100,n120,n140,n160,n180]
path_n_names=['n40','n60','n80','n100','n120','n140','n160','n180']
color_arr=['red', 'orange','yellow','green', 'cyan','blue', 'purple']


cmap = cm.hsv  # You can use 'plasma', 'coolwarm', 'inferno', etc.
rgba_colors = [cmap(i / (10 - 1)) for i in range(10)]

pathes_ES=[ES_dt20_ntot6_s04_07,ES_dt20_ntot7_s04_07,ES_dt30_ntot6_s04_07]
path_ES_names=['dt20_ntot6_s04_07','dt20_ntot7_s04_07','dt30_ntot6_s04_07']

pathes_m200=[m200_dt2_ntot7_s03_08,m200_dt2_ntot8_s03_08,m200_dt5_ntot7_s03_08,m200_dt10_ntot7_s03_08]
path_m200_names=['m200_dt2_ntot7_s03_08','m200_dt2_ntot8_s03_08','m200_dt5_ntot7_s03_08','m200_dt10_ntot7_s03_08']
path_m200_names=path_m200_names[2:]
pathes_m200=pathes_m200[2:]
pathes_m400=[m400_dt2_ntot7_s03_08,m400_dt2_ntot8_s03_08,m400_dt5_ntot7_s03_08,m400_dt10_ntot7_s03_08]
path_m400_names=['m400_dt2_ntot7_s03_08','m400_dt2_ntot8_s03_08','m400_dt5_ntot7_s03_08','m400_dt10_ntot7_s03_08']
path_m400_names=path_m400_names[2:3]
#pathes_m400=pathes_m400[2:3]

i=0
#ampltude_phi_legend(ES_dt10_ntot7_s03_08, 'dt10_ntot7_s03_08', 128)
#ampltude_phi_legend(ES_dt10_ntot7_s03_08, 'dt10_ntot7_s03_08', 25)
#print(ITG_peak_finder(pathes_ES[0], tmin=20000, tmax=100000, smin=0.41,smax=0.51))

"""for path in pathes_ES:
    
    i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=None,smax=None))
    #i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=None,smax=None))
    print(i_s_ITG)
    label = path_ES_names[i]
    ampltude_phi_legend(path, label, i_s_ITG)
    i+=1
grid()
legend(fontsize=14)
tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/53299_4/potential/phi_time_max_n100_ITER.pdf')
"""
'''
i=0
for path in pathes_m400:
    i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=0.3,smax=0.5))
    #i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=None,smax=None))
    print(i_s_ITG)
    label = path_m400_names[i]
    ampltude_phi_legend(path, label, i_s_ITG)
    i+=1
i=0
for path in pathes_m200:
    i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=0.3,smax=0.5))
    #i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=None,smax=None))
    print(i_s_ITG)
    label = path_m200_names[i]
    ampltude_phi_legend(path, label, i_s_ITG)
    i+=1
'''

i=0
for path in path_n:
    #i_s_ITG=(ITG_peak_finder(path, tmin=50000, tmax=200000, smin=0.3,smax=0.7))
    #i_s_ITG=(ITG_peak_finder(path, tmin=20000, tmax=100000, smin=None,smax=None))
    #print(i_s_ITG)
    label = path_n_names[i]
    #ampltude_phi_legend(path, label, i_s_ITG, rgba_colors[i])
    #amplitude_phi_max(path, label, rgba_colors[i])
    i+=1

legend(fontsize=14) 
ampltude_phi_legend(path_nf10_PFPO, 'test',119)
xlim(1,6)
ylim(0.00001,0.00004)
'''grid()
legend(fontsize=14)
tight_layout()'''
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/53299_4/potential/phi_time_max_ITER.pdf')

#xlim(-0.5, 10)
#ylim(7*10**(-10),4.6*10**(-7))
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/slowingdown/potential/phi_time_s_0.47_ITER.pdf')


#phi in space plots
'''for j in range(3):
    phi_space_plot(pathes_m400[j], -1)

    #savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/53299_4/potential/phi_space_'+path_n_names[j]+'_ITER.pdf')
'''
"""phi_space_plot(path_n[0], -1)
phi_space_plot(path_n[1], -1)
phi_space_plot(path_n[2], -1)
phi_space_plot(path_n[3], -1)
phi_space_plot(path_n[4], -1)
phi_space_plot(path_n[5], -1)
phi_space_plot(path_n[6], -1)
phi_space_plot(path_n[7], -1)"""
#savefig('iter_pot_snapshot.pdf')
"""phi_space_plot(path, -1)
phi_space_plot(pathes_ES[0], -1)

phi_space_plot(pathes_m200[0], -1)
phi_space_plot(pathes_m200[1], -1)
phi_space_plot(pathes_m200[2], -1)
phi_space_plot(pathes_m200[3], -1)"""
#phi_space_plot(n180, -1, 0.3,0.4)

#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/slowingdown/potential/phi_time_s_0.69_nH01_ITER_test_SD.pdf')
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/maxwellian/potential/ITER-m200-dt-conv.pdf')