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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/CoM/')
from orb5_analysis.sandbox.CoM.Old.CoM_curves_ogyropsi import calculate_magnetic_diagnostic, plot_magnetic_diagnostic
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')

#from amplitude_phi import *

path_ruouyan='/media/test-Samsung-SSD/ruwu/PSZS/JPP2017_case/nEP176_lesszoom/matrix_out.h5'
path=path_ruouyan

def w3d(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(pathITG,'r')
    w3d=array(struct["/fast/w3d/w3d"])
    f3d=array(struct["/fast/f3d/f3d"])
    time=array(struct["/fast/w3d/time"])
    tam=array(struct["/fast/w3d/coord1"])
    ke=array(struct["/fast/w3d/coord2"])
    mu=array(struct["/fast/w3d/coord3"])
    
    dfd13d=array(struct["/fast/f3d/dfd13d"])
    dfd23d=array(struct["/fast/f3d/dfd23d"])
    dfd33d=array(struct["/fast/f3d/dfd33d"])
    
    struct.close()
    """print(shape(dfd13d))
    print(shape(dfd23d))
    print(shape(dfd33d))"""
    
    return f3d, w3d, time, tam, ke, mu

f3d, w3d, time, tam, ke, mu=w3d(path)
"""print(np.shape(w3d))
print(np.shape(time))
print(np.shape(tam))
print(np.shape(ke))
print(np.shape(mu))"""

def CoM_curves_mu0(m_num=2,q_num=1,P_phi_min=-2, P_phi_max=1,qmax=2,B0=1.9,a=0.3125,R0=1):
    m = m_num * 1.67 * 10**(-27)
    q = q_num * 1.6 * 10**(-19)
    
    N = 1000
    P_phi = np.linspace(P_phi_min, P_phi_max, N)

    psi_w=a**2*B0/2/qmax*(1+a/R0/3)

    print(psi_w)

    kappa = q**2 * psi_w**2/2/m
    eps=a/R0
    E_outer = np.zeros(N)
    E_inner = np.zeros(N)
    E_center = np.zeros(N)
    E_ban_0 = np.zeros(N)
    E_ban_pi = np.zeros(N)

    for i in range(N):
        # Main parabolas passing through min R, max R and magnetic axis
        E_inner[i] = (1+eps)**2*(1+P_phi[i])**2*kappa/R0**2
        E_outer[i] = (1-eps)**2*(1+P_phi[i])**2*kappa/R0**2
        E_center[i] = kappa/R0**2*P_phi[i]**2
        E_ban_0[i]=0
        E_ban_pi[i]=0

    return {
            "P_phi": P_phi,
            "E_outer": E_outer,
            "E_inner": E_inner,
            "E_center": E_center,
            "E_ban_0": E_ban_0,
            "E_ban_pi": E_ban_pi

        } 
data=CoM_curves_mu0()

#E_min = data["E_min"]
E_outer = data["E_outer"]
E_inner = data["E_inner"]
E_center = data["E_center"]
E_ban_0 = data["E_ban_0"]
E_ban_pi = data["E_ban_pi"]
P_phi = data["P_phi"]

#pos_mask2 = E_min > 0
pos_mask_o = E_outer > 0
pos_mask_i = E_inner > 0
pos_mask_c = E_center > 0
banana_mask = P_phi > -1

Te=2060 #eV
e=1.6 * 10**(-19)
renorm=Te*e
e_pos=-2
mu_pos=0
#print(ke[e_pos]*Te)
REGIME='const_E'
MU_PARAM=1
ENERGY_PARAM=ke[e_pos]*Te
#/ENERGY_PARAM*Te

it=-147
print(time[it])

fig1, ax1=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax1.yaxis.set_major_formatter(formatter)
heatmap2=ax1.pcolormesh(-tam,ke,w3d[it,mu_pos,:,:], shading='nearest', cmap='seismic', rasterized=True)


ax1.set_xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
ax1.set_ylabel(r"$E/T_e$", fontsize=16)
ax1.set_ylabel(r"$\mu$", fontsize=16)
#ax1.set_ylim(0,30)
#ax1.set_xlim(-1.8,1.15)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
fig1.tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/adhoc/noEP/pszs_n0_n20')
filename = f'CoM_muB0_{ENERGY_PARAM/10**3:.1f}keV_D.pdf'
#savefig(filename)

