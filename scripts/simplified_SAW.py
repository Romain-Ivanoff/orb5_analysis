from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from scipy.stats import linregress
from numpy.random import randint
from matplotlib.ticker import ScalarFormatter
import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
path_ITER='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/Thomas_AE/orb5_res.h5'


def get_ion_name_auto(path):
    """
    Automatically detects the species in the parameters group 
    and returns its atomic mass.
    """
    # List of possible species names your simulations might use
    known_species = ['H','hydrogen', 'deuterium', 'D', 'H', 'tritium', 'T']
    # Access the parameters group
    struct=File(path,'r')
    parameters_group = struct["/parameters"]
    # Check the keys inside the parameters group to find a match
    for key in parameters_group.keys():
        if key in known_species:
            path = f"/parameters/{key}/atomic_mass_number"
            #print(f"Detected species: {key}")
            return str(key)
    struct.close()        
    # If the loop finishes without returning, no known species was found
    raise KeyError("Could not find any known species in the '/parameters/' group.")

def omega2(path,m1,m2,n, nsel_BAE=True):
    '''Function to calculate the toroidicity SAW continuum from the quadratic eq. with BAE correction'''
    ion_name=get_ion_name_auto(path)

    struct=File(path,'r') 
    atomic_mass=array(struct["/parameters/"+ion_name+"/atomic_mass_number"])
    index_mass=array(struct["/parameters/"+ion_name+"/mass"])
    Bc=array(struct["/equil/sc/B_c"])
    q=array(struct["/equil/profiles/generic/q"])#[0:-1]  sgrid_eq
    s=array(struct["/equil/profiles/generic/sgrid_eq"])#[0:-1]  

    ne=array(struct["/equil/profiles/electrons/n_pic"])#[0:-1]  
    rho=array(struct["/equil/profiles/"+ion_name+"/rho_prof"])#[0:-1] 
    B_norm=array(struct["/equil/scalars/generic/b_norm"])
    d_norm=array(struct["/equil/scalars/generic/d_norm"])
    Te_speak=array(struct["parameters/electrons/T_speak"])
    ne_speak=array(struct["parameters/electrons/n_speak"])
    beta_el=array(struct["/equil/profiles/electrons/beta"])
    beta_D=array(struct["/equil/profiles/D/beta"])
    beta_T=array(struct["/equil/profiles/T/beta"])
    beta_Ne=array(struct["/equil/profiles/Ne/beta"])
    beta_He=array(struct["/equil/profiles/He/beta"])
    beta_fast=array(struct["/equil/profiles/He_fast/beta"])
    rho_psi=array(struct["/equil/profiles/electrons/psi_prof"])
    s_el=array(struct["equil/profiles/electrons/s_prof"])
    r0_mid=array(struct["equil/scalars/generic/r0_mid"])
    a_mid=array(struct["equil/scalars/generic/a_mid"])
    struct.close()
    beta_tot=beta_D+beta_T+beta_He+beta_fast+beta_el+beta_Ne
    #____________________constants:____________________
    e=1.6*10**(-19)
    mi=1.67*10**(-27)*index_mass*atomic_mass
    mu0=4*pi*10**(-7)

    #_____________suprafusion case parameters:_________
    
    R0=r0_mid/d_norm
    a=a_mid/d_norm
    B0=Bc[0,0]/B_norm
    #Omega_alfven=1/R0*B0/sqrt(mu0*ni_speak*mi)
    
    r=rho*a
    #r=a
    
    #normalized k^2 numbers:
    k12=(m1/q-n)**2
    k22=(m2/q-n)**2
    eps2=(3*r/2/R0)**2

    

    omega2p=((k12+k22)+sqrt((k12-k22)**2+4*eps2*k12*k22))/2/(1-eps2)   
    omega2m=((k12+k22)-sqrt((k12-k22)**2+4*eps2*k12*k22))/2/(1-eps2)   
    #beta_el=(2*mu0*e*ne_speak*Te_speak/B0**2)[0]
    
    if nsel_BAE==False:
        beta_tot=0*beta_tot
    omega2p=(1)*omega2p+beta_tot
    omega2m=(1)*omega2m+beta_tot
    #print(beta_tot[0])


    return omega2p, omega2m, q,s

"""fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-2, 2))
ax.yaxis.set_major_formatter(formatter)
"""
def SAW_all(path, n=20):
    struct=File(path,'r') 
    q=array(struct["/equil/profiles/generic/q"])#[0:-1]  sgrid_eq
    s=array(struct["/equil/profiles/generic/sgrid_eq"])#[0:-1]  
    struct.close()
    if n=='all':
        for n in range(21):
            for m in range(0, 80):
                kpar=(m/q-n)
                plot(s, abs(kpar), color='white',linewidth=1/(n+1))
    if type(n)==int:
        for m in range(0, 80):
            
            kpar=(m/q-n)
            plot(s, abs(kpar), color='white',linewidth=1/4)
    return

def plot_SAW_old(path,n_tor=2, nsel_BAE=True):
    #n_tor =2  # Toroidal mode number
    for m in range(0, 80):
        omega2p, omega2m, q, s = omega2(path_ITER,m, m+1, n_tor, nsel_BAE=nsel_BAE)
        
        # Mathematical resonance center
        q_res = (m + 0.5) / n_tor
        
        # Automated delta based on n
        delta = 0.8 / n_tor
        
        # Masking
        mask = (q > q_res - delta) & (q < q_res + delta)
        
        # Plotting
        plot(s[mask], sqrt(omega2m[mask]), color='white', linewidth=1, marker='o', markersize=0.5)
        plot(s[mask], sqrt(omega2p[mask]), color='white', linewidth=1, marker='o', markersize=0.5)
    plot(s[mask], sqrt(omega2p[mask]), color='w',label=r'$n = $'+str(n_tor))
    return 1


def plot_SAW(path, n_tor=2, nsel_BAE=True):
    for m in range(0, 80):
        omega2p, omega2m, q, s = omega2(path, m, m+1, n_tor, nsel_BAE=nsel_BAE)
        
        q_res = (m + 0.5) / n_tor
        delta = 0.8 / n_tor
        
        mask = (q > q_res - delta) & (q < q_res + delta)
        
        # Keep full array dimensions; replace masked-out points with NaN
        w_m = np.where(mask, np.sqrt(omega2m), np.nan)
        w_p = np.where(mask, np.sqrt(omega2p), np.nan)
        
        # Plot using full 's' array; NaNs naturally split the line segments
        plot(s, w_m, color='white', linewidth=1, marker='o', markersize=0.5)
        plot(s, w_p, color='white', linewidth=1, marker='o', markersize=0.5)

    plot([], [], color='w', label=rf'$n = {n_tor}$')
    return 1
"""ax.grid()
ax.legend(fontsize=15)
ax.set_xlabel(r'$s$', fontsize=18)
ax.set_ylabel(r"$\omega\cdot\omega_{A0,D}^{-1}$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)

#ax.set_xlim(1.9,2.6)
ax.set_ylim(0,1.3)


fig.tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/supra/noEP/SAW/SAW_continuum_supra_2761_n'+str(n_tor)+'.pdf')
"""