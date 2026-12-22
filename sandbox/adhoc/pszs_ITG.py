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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/CoM/Old/')
#from  CoM_curves_ogyropsi import calculate_magnetic_diagnostic, plot_magnetic_diagnostic
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from CoM_trajectories_universal import *
from amplitude_phi import *


#path_itg='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/NL_simulations/test_itg/matrix_out.h5'
path_itg='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/NL_simulations/NL_ITG_Alexey_high_res_noEP/matrix_out.h5'
path_itg_TH10='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/NL_simulations/NL_ITG_Alexey_high_res_TH10/matrix_out.h5'
path_egam='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/test_EGAM/matrix_out.h5'
path_ogyro_egam='/media/test-Samsung-SSD/roma/Work/simulations/xin/ogyropsi.h5'
#path_sim_itg='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/test_itg_nl/orb5_res.h5'
#path_sim_itg='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/NL_simulations/test_sim/orb5_res.h5'

#path_nl='/media/test-Samsung-SSD/roma/Work/simulations/adhoc/test_itg_nl/matrix_out.h5'
#PLOTS OF RUOUYAN__________:

path_ruouyan='/media/test-Samsung-SSD/ruwu/PSZS/JPP2017_case/nEP176_lesszoom/matrix_out.h5'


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

def CoM_curves_mu(m_num=1,q_num=1,P_phi_min=-2, P_phi_max=1,qmax=2,B0=1.9,a=0.3125,R0=1, muB0=1):
    m = m_num * 1.67 * 10**(-27)
    q = q_num * 1.6 * 10**(-19)
    
    N = 1000
    P_phi = np.linspace(P_phi_min, P_phi_max, N)

    psi_w=a**2*B0/2/qmax*(1+a/R0/3)

    print(psi_w)
    muB0=muB0*1.6 * 10**(-19)
    kappa = q**2 * psi_w**2/2/m/muB0
    eps=a/R0
    E_outer = np.zeros(N)
    E_inner = np.zeros(N)
    E_center = np.zeros(N)
    E_ban_0 = np.zeros(N)
    E_ban_pi = np.zeros(N)

    for i in range(N):
        # Main parabolas passing through min R, max R and magnetic axis
        E_inner[i] = 1/(1+eps)+1/(1+eps)**2*(1+P_phi[i])**2*kappa/R0**2
        E_outer[i] = 1/(1-eps)+1/(1-eps)**2*(1+P_phi[i])**2*kappa/R0**2
        E_center[i] = 1+kappa/R0**2*P_phi[i]**2
        E_ban_0[i]=1/(1-eps*np.sqrt(-P_phi[i]))
        E_ban_pi[i]=1/(1+eps*np.sqrt(-P_phi[i]))

    return {
            "P_phi": P_phi,
            "E_outer": E_outer,
            "E_inner": E_inner,
            "E_center": E_center,
            "E_ban_0": E_ban_0,
            "E_ban_pi": E_ban_pi

        } 

path=path_egam
def w3d(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(pathITG,'r')
    w3d=array(struct["/deuterium/w3d/w3d"])
    f3d=array(struct["/deuterium/f3d/f3d"])
    time=array(struct["/deuterium/w3d/time"])
    tam=array(struct["/deuterium/w3d/coord1"])
    ke=array(struct["/deuterium/w3d/coord2"])
    mu=array(struct["/deuterium/w3d/coord3"])
    struct.close()

    return f3d, w3d, time, tam, ke, mu

def w3d_f(path):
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
    struct.close()
    
    return f3d, w3d, time, tam, ke, mu

f3d, w3d, time, tam, ke, mu=w3d(path_itg_TH10)

if __name__ == "__main__":
    e_charge = 1.602176634e-19
    m = 1.67262192e-27
    lx=360
    a_adhoc=1
    B_adhoc=1
    Te=(2*a_adhoc*B_adhoc/lx)**2*e_charge/m #3086eV 
    
    it=500
    mu_pos=30
    e_pos=50
    #print(mu[-1])
    #print(np.shape(tam), np.shape(ke), np.shape(mu), np.shape(w3d))
    
    #FILE_PATH = 'ITER_magnetic_geometry_data.npz'  
    #FILE_PATH = 'ogyropsi.h5'  
    FILE_PATH = 'adhoc'
    REGIME = 'const_E'        
    ENERGY_PARAM = ke[e_pos]*Te
    MU_PARAM=mu[mu_pos]*Te
    #MU_PARAM = 8675#1 * 10**7 #8675#

    
    computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species="H",
        P_phi_min=-1.5, 
        P_phi_max=1,
       
        q_coeff_arr=[1.1, 0.0, 0.8],
        B0_adhoc=1, 
        a_adhoc=1.0, 
        R0_adhoc=10.0 
    )
    #for ke / MU_PARAM * Te
    hz=w3d[it,:,e_pos,:]
    
    my_heatmap = {
        "x": -tam,
        "y": (mu/ENERGY_PARAM*Te),
        "z": w3d[it,:,e_pos,:],
        "cmap": "seismic",
        "colorbar": True,
        "cbar_label": "w3d",
    
    }

    plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        heatmap_data=my_heatmap,
        save_plot=False 
    )


    """fig1, ax1=subplots(figsize=(7,6))
    formatter = ScalarFormatter(useMathText=True)
    formatter.set_powerlimits((-3, 3))
    ax1.yaxis.set_major_formatter(formatter)
    #heatmap2=ax1.pcolormesh(-tam,ke,w3d[it,mu_pos,:,:], shading='nearest', cmap='seismic', rasterized=True)
    heatmap2=ax1.pcolormesh(-tam,mu,w3d[it,:,e_pos,:], shading='nearest', cmap='seismic', rasterized=True)
    ####__________Time,mu, Energy, Pphi

    ax1.set_xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
    ax1.set_ylabel(r"$E/T_e$", fontsize=16)
    ax1.set_ylabel(r"$\mu$", fontsize=16)
    #ax1.set_ylim(0,30)
    #ax1.set_xlim(-1.8,1.15)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)
    fig1.tight_layout()"""