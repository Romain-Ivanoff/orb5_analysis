import numpy as np
import matplotlib.pyplot as plt
from h5py import *
from scipy.interpolate import RegularGridInterpolator

ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"}
}


def calculate_magnetic_diagnostic(q_coeff_arr=[2],B0=1.9,a=0.3125,R0=1,regime='const_E', muB0=1, E0=2*10**6, species="D",mass_number=2, charge_number=1,P_phi_min=-3, P_phi_max=3):
    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number
    m = m_num * 1.67 * 10**(-27)
    q = q_num * 1.6 * 10**(-19)
    N = 1000
    P_phi = np.linspace(P_phi_min, P_phi_max, N)
    
    if regime=='const_E':
        E0=E0*1.6 * 10**(-19)
        qmax=2
        r=np.linspace(0,a, 100)
        q=np.zeros_like(r)
        for i in range(0,len(q_coeff_arr)):
            q+=q_coeff_arr[i]*(r/a)**i

            
        integrand = (B0 * r) / q *(1+r/R0)
        psi_w = np.trapezoid(integrand, x=r)

        #psi_w=a**2*B0/2/qmax*(1+a/R0/3*2)
    
        kappa = q**2 * psi_w**2/2/m/E0
        eps=a/R0
        mu_outer = np.zeros(N)
        mu_inner = np.zeros(N)
        mu_center = np.zeros(N)
        mu_ban_0 = np.zeros(N)
        mu_ban_pi = np.zeros(N)
        for i in range(N):
            # Main parabolas passing through min R, max R and magnetic axis
            mu_inner[i] = 1+eps+(1-eps)*(1+P_phi[i])**2*kappa/R0**2
            mu_outer[i] = 1-eps+(1+eps)**2*(1+P_phi[i])**2*a/R0**2
            mu_center[i] = 1-kappa/R0**2*P_phi[i]**2
            mu_ban_0[i]=(1+eps*np.sqrt(-P_phi[i]))
            mu_ban_pi[i]=(1-eps*np.sqrt(-P_phi[i]))
        
        return {
            "P_phi": P_phi,
            "mu_outer": mu_outer,
            "mu_inner": mu_inner,
            "mu_center": mu_center,
            "mu_ban_0": mu_ban_0,
            "mu_ban_pi": mu_ban_pi,
        }
    elif regime=='const_mu':
        muB0=muB0*1.6 * 10**(-19)
        psi_w=a**2*B0/2/qmax*(1+a/R0/3)
        kappa = q**2 * psi_w**2/2/m/muB0
        eps=a/R0
        E_outer = np.zeros(N)
        E_inner = np.zeros(N)
        E_center = np.zeros(N)
        E_ban_0 = np.zeros(N)
        E_ban_pi = np.zeros(N)
    
        for i in range(N):
            # Main parabolas passing through min R, max R and magnetic axis
            E_inner[i] = 1+eps+(1+eps)**2*(1+P_phi[i])**2*kappa/R0**2
            E_outer[i] = 1-eps+(1-eps)**2*(1+P_phi[i])**2*kappa/R0**2
            E_center[i] = 1+kappa/R0**2*P_phi[i]**2
            E_ban_0[i]=(1-eps*np.sqrt(-P_phi[i]))
            E_ban_pi[i]=(1+eps*np.sqrt(-P_phi[i]))
        return {
            "P_phi": P_phi,
            "E_outer": E_outer,
            "E_inner": E_inner,
            "E_center": E_center,
            "E_ban_0": E_ban_0,
            "E_ban_pi": E_ban_pi
        } 

    