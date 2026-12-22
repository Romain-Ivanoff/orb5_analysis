import sys
import numpy as np
import matplotlib.pyplot as plt
import h5py
from scipy.interpolate import RegularGridInterpolator
from matplotlib.ticker import ScalarFormatter
import scipy as sp
import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from CoM_trajectories_universal import *

ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"}
}


def kappa_parameter(regime = 'const_E',muB0=1e3, E0=2e6, species="H", mass_number=2, charge_number=1, P_phi_min=-2.0, P_phi_max=2.0, q_coeff_arr=[2.0], B0=1.9, a=0.3125, R0=1.0):
    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number
    e_charge = 1.6022e-19
    m = m_num * 1.67262192e-27
    q = q_num * e_charge

    N=500
   
    P_phi = np.linspace(P_phi_min, P_phi_max, N)
    eps0=a/R0
    
    #psi_w=a**2*B0/2/q_coeff_arr[0]*(1+a/R0*2/3)
    eps=eps0*np.sqrt(abs(P_phi))
    Te=2060
    omega_GAM=np.sqrt(2)*np.sqrt(Te*e_charge/m)/R0
    print(omega_GAM/1e6)
    if regime == 'const_E':
        # Y is mu*B0 / E (ranges from 0 up to trapped limit ~ 1 + epsilon)
        muB0 = np.linspace(0, 1.4, N+1)*E0 
        kappa2=np.zeros((len(P_phi),len(muB0)))
        omega_bounce=np.zeros_like(kappa2)
        omega_transit=np.zeros_like(kappa2)
        K=np.zeros_like(kappa2)
        
        for i in range(len(P_phi)):
            for j in range(len(muB0)):
                kappa2[i,j]=(1+eps[i]-muB0[j]/E0)/2/eps[i]

                K[i,j]=sp.special.ellipk(kappa2[i,j])

                qbar=q_coeff_arr[0]/np.sqrt(1-eps[i]**2)
                
                
                omega_transit[i,j]=np.sqrt(kappa2[i,j])*np.pi/2/sp.special.ellipk(kappa2[i,j]**(-1))*np.sqrt(eps[i]*E0*e_charge/m)/qbar/R0  

                if (P_phi[i]>-1) & (P_phi[i]<0):
                    omega_bounce[i,j]=np.pi/2/sp.special.ellipk(kappa2[i,j])*np.sqrt(eps[i]*E0*e_charge/m)/qbar/R0  

        
        
        

        return {
            "kappa2": kappa2, "mu_norm": muB0/E0, "P_phi":P_phi, "K": K, "omega_bounce": omega_bounce, "omega_transit": omega_transit, "omega_GAM": omega_GAM

        }
    elif regime == 'const_mu':
        # Y is E / mu*B0 (ranges from ~0.5 up to high energies)
        E = np.linspace(0.5, 3.0, N+1)*muB0
        kappa2=np.zeros((len(P_phi),len(E)))
        for i in range(len(P_phi)):
            for j in range(len(E)):
                kappa2[i,j]=(1+eps[i]-muB0/E[j])/2/eps[i]
        K=sp.special.ellipk(kappa2)

   
        return {
            "kappa2": kappa2, "mu_norm": E/muB0, "P_phi":P_phi, "K": K
    

        }
    
    else: 
        print('Incorrect regime, choose betwen const_mu or const_E')
        """print(np.shape(kappa2))
        fig1, ax1 = plt.subplots(figsize=(7, 6))
        
        condition = (kappa2 <= 1) & (kappa2 >= 0)
        kappa2_masked = np.ma.masked_where(~condition, kappa2)
        muB0,P_phi=np.meshgrid(muB0,P_phi)
        heatmap = ax1.pcolormesh(P_phi,muB0, kappa2_masked, shading='nearest', cmap="seismic", rasterized=True)
        
        #ax1.plot(muB0,kappa2)
        #ax1.axhline(1, color='r')"""
        return 0




if __name__ == "__main__":
    #FILE_PATH = 'ITER_magnetic_geometry_data.npz'  
    #FILE_PATH = 'ogyropsi.h5'  
    FILE_PATH = 'adhoc'
    REGIME = 'const_E'        
    ENERGY_PARAM = 2e5
    MU_PARAM=10e4
    computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species="H",
        P_phi_min=-2.0, 
        P_phi_max=2.0,
        q_coeff_arr=[2.0],
        B0_adhoc=1.9, 
        a_adhoc=0.3125, 
        R0_adhoc=1.0 
    )
    
    heatmap_data= kappa_parameter(
        regime = REGIME,
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM
    )
    kappa2=heatmap_data["kappa2"] 
    mu_norm=heatmap_data["mu_norm"]
    P_phi=heatmap_data["P_phi"]
    K=heatmap_data["K"]
    omega_bounce=heatmap_data["omega_bounce"]
    omega_transit=heatmap_data["omega_transit"]
    omega_GAM=heatmap_data["omega_GAM"]
    condition = (kappa2 <= 1) & (kappa2 >= 0)  
    kappa2_masked = np.ma.masked_where(~condition, kappa2)
    omega_bounce=np.ma.masked_where(~condition, omega_bounce)
    omega_transit=np.ma.masked_where(condition, omega_transit)
    
    omega_total = np.ma.where(condition, omega_bounce, omega_transit)

    
    df=1e5
    harmonics = [1, 2, 3, 4, 5, 6]
    keep_condition = np.zeros_like(omega_total, dtype=bool)

    # 3. Loop through each harmonic to find matching pixels
    for p in harmonics:
        # Resonance condition for the p-th harmonic: omega_theta = omega_GAM / p
        frequency_distance = np.abs(omega_total - (omega_GAM / p))
        
        # Accumulate the pixels that fall within the tolerance band 'df'
        keep_condition |= (frequency_distance <= df*(p+2)/8)

    # 4. Since np.ma.masked_where hides where the mask is True,
    # we invert 'keep_condition' so we HIDE everything we don't want to keep.
    hide_condition = ~keep_condition

    # 5. Apply the final combined mask
    omega_total_resonance = np.ma.masked_where(hide_condition, omega_total)

    mu_norm,P_phi=np.meshgrid(mu_norm,P_phi)
    my_heatmap = {
        "x": P_phi,
        "y": mu_norm,
        "z": omega_total_resonance/1e6,
        "cmap": "plasma",
        "colorbar": True,
        "cbar_label": r"$\omega_b$ or $\omega_t, s^{-1}\cdot10^6$"
    }

    plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        heatmap_data=my_heatmap,
        save_plot=False
    )