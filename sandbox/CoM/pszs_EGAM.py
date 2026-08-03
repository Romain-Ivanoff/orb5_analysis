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
from CoM_trajectories_universal import *
path='/media/test-Samsung-SSD/ruwu/PSZS/JPP2017_case/nEP176_lesszoom/matrix_out.h5'

path='/media/test-Samsung-SSD/ruwu/PSZS/JPP2017_case/nEP176-higher-resolu/matrix_out.h5'

def pszs(path):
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
    """print(np.shape(w3d))
    print(np.shape(time))
    print(np.shape(tam))
    print(np.shape(ke))
    print(np.shape(mu))"""
    return f3d, w3d, time, tam, ke, mu

f3d, w3d, time, tam, ke, mu=pszs(path)



if __name__ == "__main__":
    #FILE_PATH = 'ITER_magnetic_geometry_data.npz'  
    #FILE_PATH = 'ogyropsi.h5'  
    FILE_PATH = 'adhoc'
    REGIME = 'const_mu'     
       

    

    mu_pos= 15
    it=-1#47
    e_pos=-20
    Te=2060 #eV
    MU_PARAM=mu[mu_pos]*Te
    ENERGY_PARAM = ke[e_pos]*Te
    #MU_PARAM = 8675#1 * 10**7 #8675#
    
    computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species="H",
        P_phi_min=-2, 
        P_phi_max=1,
       
        q_coeff_arr=[2.0],
        B0_adhoc=1.9, 
        a_adhoc=0.3125, 
        R0_adhoc=1.0 
    )
    
    my_heatmap = {
        "x": -tam,
        "y": (ke / MU_PARAM * Te),
        "z": w3d[it, mu_pos, :, :],
        "cmap": "seismic",
        "colorbar": True,
        "cbar_label": "w3d"
    }

    plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        heatmap_data=my_heatmap,
        save_plot=False
    )
