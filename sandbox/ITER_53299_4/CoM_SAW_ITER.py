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
#from CoM_trajectories_universal import *
#from CoM_resonances import plot_resonances, coordinate_convertion
from amplitude_phi import *
from CoM_general import calculate_magnetic_diagnostic, convert_coordinates, plot_magnetic_diagnostic



#path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/n30_high_res/matrix_out.h5'
path_ogyro='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/n_20_short/ogyropsi.h5'
path_npz='/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/CoM/ITER_magnetic_geometry_data.npz'

init_path_pass="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/init_points.json"
freq_path_pass="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/frequencies.json"

init_path_count="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_counter_pass/init_points.json"
freq_path_count="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_counter_pass/frequencies.json"

path_init='/media/test-Samsung-SSD/roma/Work/falcon/pyIOF/examples/numerical_equilibria/Bfield_representation/init_points.json'
path_freq='/media/test-Samsung-SSD/roma/Work/falcon/pyIOF/examples/numerical_equilibria/Bfield_representation/frequencies.json'


path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/n20_1e0/matrix_out.h5'
path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/reduced_rad/n20/matrix_out.h5'
path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/reduced_rad/n30/matrix_out.h5'
path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/reduced_rad/n20_high_pszs_res/matrix_out.h5'

def pszs(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(pathITG,'r')
    #w3d=array(struct["/He_fast/w3d/w3d"])
    f3d=array(struct["/T/f3d/f3d"])
    w3d=array(struct["/T/w3d/w3d"])
    time=array(struct["/T/f3d/time"])
    tam=array(struct["/T/f3d/coord1"])
    ke=array(struct["/T/f3d/coord2"])
    mu=array(struct["/T/f3d/coord3"])

    
    struct.close()
    
    return f3d, w3d, time, tam, ke, mu

def pszs_f(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(pathITG,'r')
    #w3d=array(struct["/He_fast/w3d/w3d"])
    f3d=array(struct["/He_fast/f3d/f3d"])
    w3d=array(struct["/He_fast/w3d/w3d"])
    time=array(struct["/He_fast/f3d/time"])
    tam=array(struct["/He_fast/f3d/coord1"])
    ke=array(struct["/He_fast/f3d/coord2"])
    mu=array(struct["/He_fast/f3d/coord3"])
    struct.close()
    
    return f3d, w3d, time, tam, ke, mu

if __name__ == "__main__":
    e_charge = 1.602176634e-19
    m = 1.67262192e-27
    Te=31948.98043413 #eV 
    
    it=-1
    mu_pos=61
    e_pos=10
    f3d, w3d, time, tam, ke, mu=pszs_f(path_ITER)
    print(mu[mu_pos]*Te/1000)
    #FILE_PATH = 'ITER_magnetic_geometry_data.npz'  
    FILE_PATH = path_ogyro  

    REGIME = 'const_mu'        
    ENERGY_PARAM = ke[e_pos]*Te
    MU_PARAM=mu[mu_pos]*Te
    a=-1
    #print(mu[a], mu[a]/ENERGY_PARAM*Te)
    #print(np.shape(tam), np.shape(ke), np.shape(mu), np.shape(w3d))
    
    """computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,    
        species="alpha",
        P_phi_min=-1, 
        P_phi_max=0.1,
    )"""
    #for ke / MU_PARAM * Te
    """hz=w3d[it,:,e_pos,:]
    hy=(mu/ENERGY_PARAM*Te)
    """
    hz=w3d[it,mu_pos,:,:]
    hy=ke / MU_PARAM * Te
    my_heatmap = {
        "x": -tam,
        "y": hy,
        "z": hz,
        "cmap": "seismic",
        "colorbar": True,
        "cbar_label": "w3d",
    
    }
    
    """computed_data=coordinate_convertion(
            init_path=init_path_count, 
            npz_path=path_npz,
            freq_path=freq_path_count, 
            regime='const_mu', 
            species="alpha"
            )"""
    """my_heatmap1 = {
            "x": data_dict["P_phi"],
            "y": data_dict["E_total_norm"],
            "z": data_dict["omega_tor"],
            "cmap": "seismic",
            "colorbar": True,
            "cbar_label": r"$\omega_{\text{tor}}$ (kHz)",
        }"""
    data_dict = convert_coordinates(
        init_path=path_init,
        npz_path=path_npz,
        freq_path=path_freq,
        regime="const_mu",
        species="alpha",
    )
    
    # 2. Compute background magnetic diagnostic boundaries
    computed_data = calculate_magnetic_diagnostic(
        data_path=path_npz,
        regime=data_dict["regime"],
        muB0=data_dict["MU_PARAM"],
        species=data_dict["species"],
        P_phi_min=-1.5,
        P_phi_max=0.5,
    )

    # Combine extracted frequency arrays for the contour engine
    computed_data["P_phi_scatter"] = data_dict["P_phi"]  # length 5000
    computed_data["E_total_norm"] = data_dict["E_total_norm"]  # length 5000
    computed_data["omega_tor"] = data_dict["omega_tor"]  # length 5000
    computed_data["omega_pol"] = data_dict["omega_pol"]
    # 3. Setup Heatmap Configuration
        

    # 4. Render and Save Output
    """plot_magnetic_diagnostic(
    data=computed_data,
    muB0=data_dict["MU_PARAM"],
    heatmap_data=None,  # Disabled
    p_list=None,  # Disabled
    xlim=(-1.2, 0.2),  # Custom X limits
    ylim=(0.9, 2.8),  # Custom Y limits
    save_plot="CoM_boundaries_only.pdf",
    )"""

    plot_magnetic_diagnostic(
    data=computed_data,
    muB0=data_dict["MU_PARAM"],
    heatmap_data=my_heatmap,
    p_list=[-21,-20,-19,20,21],
    n_tor=20,
    omega_mode_kHz=0.57 * 165.34993136,
    xlim=(-1.25, 0.25),  # Zooms into specific P_phi range
    ylim=(0, 14),  # Zooms into specific Energy range
    save_plot=False #"ITER_alpha_resonances_zoomed.png",
    )    

    
    """plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        heatmap_data=my_heatmap,
        save_plot=False 
    )"""
    """P_phi=computed_data["P_phi"]
    E_total_norm=computed_data["E_total_norm"]
    omega_tor=computed_data["omega_tor"]"""

    #plot_resonances(computed_data, p_list=[20,21,22],save_plot=True,heatmap_data=my_heatmap,n_tor=20, omega_mode_kHz=0.54743708*165.34993136)
    #plot_resonances(computed_data, p_list=[30,31,32],save_plot=True,heatmap_data=my_heatmap,n_tor=30, omega_mode_kHz=0.32320257*165.34993136)

    #omega_30=0.32320257
    #omega_20=0.54743708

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