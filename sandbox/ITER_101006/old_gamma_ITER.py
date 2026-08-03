from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import sys
sys.path.append('/media/test-Samsung-SSD/roma/EP_profiles/ITG_from_Alexey/Scripts/')
from amplitude_phi import *
from gamma import *

'''
#ampltude_phi('quazi_ITER/TH00/orb5_res.h5')
#ampltude_phi('quazi_ITER/long/TH10_nH01/orb5_res.h5')
#ampltude_phi('quazi_ITER/long/TH10_nH10/orb5_res.h5')
#ampltude_phi('ITER/Relevant/TH10/orb5_res.h5')
#ampltude_phi('ITER/Relevant/TH100/orb5_res.h5')
ampltude_phi('ITER/Relevant/TH00/orb5_res.h5')
#ampltude_phi('ITER/Relevant/fast-TH100/orb5_res.h5')
#ampltude_phi('ITER/Relevant/TH10-dt100/orb5_res.h5')
ampltude_phi('ITER/Relevant/TH10-dt50/orb5_res.h5')
'''

#PLOT ALL_______________________
'''
ampltude_phi_legend('ITER/Relevant/TH00/orb5_res.h5','n=0')
ampltude_phi_legend('ITER/Relevant/nH01/TH10-dt50/orb5_res.h5','nf=1%, Tf=10')
ampltude_phi_legend('ITER/Relevant/nH01/TH100-dt50/orb5_res.h5', 'nf=1%, Tf=100')
ampltude_phi_legend('ITER/Relevant/nH10/TH100-dt50/orb5_res.h5', 'nf=10%, Tf=100')
ampltude_phi_legend('ITER/Relevant/nH10/TH10-dt50/orb5_res.h5', 'nf=10%, Tf=10')
legend()
tight_layout()
grid(True)
#savefig('../ITER/Pictures/ITER-phi-evol-all.pdf')
1
'''
#PLOT to compare dt____________________
'''
ampltude_phi_legend('ITER/Relevant/nH10/TH100-dt50/orb5_res.h5', 'dt=50')
ampltude_phi_legend('ITER/Relevant/nH10/TH100-dt20/orb5_res.h5', 'dt=20')
legend()
tight_layout()
grid(True)
#savefig('../ITER/Pictures/ITER-phi-dt-comp.pdf')
1
''' 

#GAMMA_calculation_____________________
path_TH100_nH10='ITER/Relevant/nH10/TH100-dt50/orb5_res.h5'
time_start=135000
time_end=170000
var=gamma_averaged(path_TH100_nH10, time_start, time_end)
g_nH10_TH100=var[2]
err_nH10_TH100=var[3]

path_TH10_nH10='ITER/Relevant/nH10/TH10-dt50/orb5_res.h5'

var=gamma_averaged(path_TH10_nH10, time_start, time_end)
g_nH10_TH10=var[2]
err_nH10_TH10=var[3]

path_TH10_nH01='ITER/Relevant/nH01/TH10-dt50/orb5_res.h5'
var=gamma_averaged(path_TH10_nH01, time_start, time_end)
g_nH01_TH10=var[2]
err_nH01_TH10=var[3]

path_TH100_nH01='ITER/Relevant/nH01/TH100-dt50/orb5_res.h5'
var=gamma_averaged(path_TH100_nH01, time_start, time_end)
g_nH01_TH100=var[2]
err_nH01_TH100=var[3]

#plot([10,100],[g_nH01_TH10,g_nH01_TH100], marker='o')
#plot([10,100],[g_nH10_TH10,g_nH10_TH100], marker='o')

path_TH00='ITER/Relevant/TH00-dt50/orb5_res.h5'
var=gamma_averaged(path_TH00, time_start, time_end)
g_nH0=var[2]
err_nH0=var[3]
fig, ax = subplots(figsize=(7, 6))
#plot([10,100],[g_nH10_TH10,g_nH10_TH100], color='white',label=r'$\eta_f^{-1}=10.4$')
ax.errorbar([0,10,100],[g_nH0,g_nH01_TH10,g_nH01_TH100],[err_nH0,err_nH01_TH10,err_nH01_TH100], marker='o', label='nf=1%',capsize=5)
ax.errorbar([0,10,100],[g_nH0,g_nH10_TH10,g_nH10_TH100],[err_nH0,err_nH10_TH10,err_nH10_TH100], marker='o', label='nf=10%',capsize=5)
ax.legend(fontsize=16)
ax.grid()
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
ax.set_xlabel(r"$T_{EP}/T_i$", fontsize=18)
ax.set_ylabel(r"$\gamma  \cdot \Omega_{ci}^{-1}$", fontsize=18)
#savefig('../ITER/Pictures/ITER-gamma-TH.pdf')
#view the spatial structure_________________
'''
phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path_TH100_nH10)
fig,ax1=subplots(figsize=(10,5))
heatmap = ax1.pcolormesh(phi_s,phi_theta, phi_sc[30], shading='auto', cmap='RdBu_r')

rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
ax1.set_xlabel(r"s", fontsize=18)
ax1.set_ylabel(r"$\theta$", fontsize=18)
#savefig('../ITER/Pictures/phi_sc.pdf')
#savefig('../ITER/Pictures/phi_sc.png')
arr=np.zeros(len(phi_s))
for i in range (len(phi_s)):
    for j in range (len(phi_theta)):
        arr[i]+=phi_sc[30,j,i]
fig2,ax2=subplots(figsize=(10,5))
ax2.plot(phi_s,arr, marker='o')

loc_turb_i=np.where(arr==max(arr))
loc_turb_s=phi_s[loc_turb_i]
print(loc_turb_s)
print(loc_turb_i)
print(len(arr))
'''