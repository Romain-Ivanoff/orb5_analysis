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
from matplotlib.ticker import MaxNLocator
import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from temp_convertion import temperature_fin
from ITG_peakfinder import *

def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    return idx

def phi_extraction(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(pathITG,'r')
    phi_sc=array(struct["/data/var2d/generic/potsc/data"])
    phi_t=array(struct["/data/var2d/generic/potsc/time"])
    phi_s=array(struct["/data/var2d/generic/potsc/coord1"])
    phi_theta=array(struct["/data/var2d/generic/potsc/coord2"])
    struct.close()
    return phi_sc, phi_t,phi_s,phi_theta

def phi_3d_extraction(path):
    if path[0:6]=='/media':
        path=path
    else:
        path='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(path,'r')
    phi_3d=array(struct["/data/var3d/generic/pot3d/data"])
    time=array(struct["/data/var3d/generic/pot3d/time"])
    m=array(struct["/data/var3d/generic/pot3d/coord1"])
    mmin=array(struct["/data/var3d/generic/pot3d/mmin"])
    s=array(struct["/data/var3d/generic/pot3d/coord2"])
    n=array(struct["/data/var3d/generic/pot3d/coord3"])
    struct.close()
    return phi_3d, time,m,s,n,mmin

def main_mode(path):
    phi_3d, time,m,s,n,mmin=phi_3d_extraction(path)
    phi_complex = phi_3d['real'] + 1j * phi_3d['imaginary']
    phi_max = np.max(np.abs(phi_complex), axis=2)
    o_pos=int((len(m)/2))
    phi_main=phi_max[:,0,o_pos]
    #fig, ax = subplots(figsize=(8, 6))
    #ax.semilogy(time,phi_main, marker=".", markersize=0.5)
    return time,phi_main

def all_modes_plot(path):
    phi_3d, time,m,s,n,mmin=phi_3d_extraction(path)
    phi_complex = phi_3d['real'] + 1j * phi_3d['imaginary']
    phi_max = np.max(np.abs(phi_complex), axis=2)
    fig, ax = subplots(figsize=(8, 6))
    for i in range (len(m)):
        label=str(m[i])
        ax.semilogy(time,phi_max[:,0,i], label=label, marker='.')
    ax.legend()
    return

def fit_slope_logA(t, phi, tmin=None, tmax=None):
    """
    Fit log(A_t) = gamma * t + intercept.
    Returns slope (gamma), std_err, intercept, r^2.
    """
    # mask time window
    mask = (phi > 0)  # avoid log of non-positive
    if tmin is not None:
        mask &= (t >= tmin)
    if tmax is not None:
        mask &= (t <= tmax)

    tt = t[mask]
    yy = np.log(phi[mask])

    slope, intercept, r_value, p_value, std_err = linregress(tt, yy)
    return slope, std_err, intercept, r_value**2

def process_temperature_folders(base_path, target_temps=None):
    """
    Scans subfolders named like THxx, extracts temperatures, and applies a function.
    
    Parameters:
    - base_path (str): Path containing THxx subfolders.
    - target_temps (list or array, optional): Only process folders with these temperatures.
    - func (callable, optional): Function to apply to each folder. Must take folder_path as input.
    
    Returns:
    - dict: {temperature: result of func(folder_path)}
    """
    pattern = re.compile(r"TH(\d+)")
    temps_and_folders = []

    # Scan folders
    for folder in os.listdir(base_path):
        full_path = os.path.join(base_path, folder)
        if os.path.isdir(full_path):
            match = pattern.search(folder)
            if match:
                temp_value = int(match.group(1))
                temps_and_folders.append((temp_value, full_path))

    # Sort by temperature
    temps_and_folders.sort(key=lambda x: x[0])
    
    # Extract paths
    results = {}
    for temp, folder_path in temps_and_folders:
        if target_temps is None or temp in target_temps:
            results[temp] = folder_path
    
    return results

def process_toroidal_n_folders(base_path, target_ns=None):
    """
    Scans subfolders named like nxx, extracts ns, and applies a function.
    
    Parameters:
    - base_path (str): Path containing nxx subfolders.
    - target_ns (list or array, optional): Only process folders with these ns.
    - func (callable, optional): Function to apply to each folder. Must take folder_path as input.
    
    Returns:
    - dict: {n: result of func(folder_path)}
    """
    pattern = re.compile(r"n(\d+)")
    ns_and_folders = []

    # Scan folders
    for folder in os.listdir(base_path):
        full_path = os.path.join(base_path, folder)
        if os.path.isdir(full_path):
            match = pattern.search(folder)
            if match:
                n_value = int(match.group(1))
                ns_and_folders.append((n_value, full_path))

    # Sort by n
    ns_and_folders.sort(key=lambda x: x[0])
    
    # Extract paths
    results = {}
    for n, folder_path in ns_and_folders:
        if target_ns is None or n in target_ns:
            results[n] = folder_path
    
    return results

def gamma_box_slopes(path,i_s=0, tmin=None, tmax=None, nsel_itg_loc='max_all_space', n_boxes=4, min_pts_per_box=8):
    
    if nsel_itg_loc == 'max_mode':
        phi_t, phi_signal = main_mode(path)
    else:
        phi_sc, phi_t, phi_s, phi_theta = phi_extraction(path)

        if nsel_itg_loc == 'max_s':
            i_s = ITG_peak_finder(path, tmin, tmax)
            # Vectorized max across poloidal direction at radial index i_s
            phi_signal = np.max(phi_sc[:, :, i_s], axis=1)

        elif nsel_itg_loc == 'max_all_space':
            # Vectorized max across both spatial dimensions (poloidal & radial)
            phi_signal = np.max(phi_sc, axis=(1, 2))
        elif nsel_itg_loc == 'loc_s':
            phi_signal = np.max(phi_sc[:, :, i_s], axis=1)

    tmin = tmin if tmin is not None else phi_t[0]
    tmax = tmax if tmax is not None else phi_t[-1]
    # Masking and extraction
    mask = (phi_t >= tmin) & (phi_t <= tmax)
    tt = phi_t[mask]
    N = len(tt)
    y = np.log(phi_signal[mask])
    if N < n_boxes * min_pts_per_box:
        n_boxes = max([1, N // min_pts_per_box])
    if n_boxes == 0:
        raise ValueError("Not enough points for segmentation")
        
    edges = np.linspace(0, N, n_boxes+1, dtype=int)
    slopes, stderrs = [], []
    

    for i in range(n_boxes):
        i0, i1 = edges[i], edges[i+1]
        if i1 - i0 < 3:
            continue
        slope, err, _, _ = fit_slope_logA(tt[i0:i1], np.exp(y[i0:i1]))
        slopes.append(slope)
        stderrs.append(err)
    slopes, stderrs=np.array(slopes), np.array(stderrs)
    gamma,error=slopes.mean(),slopes.std()
    if n_boxes == 1:
        error=stderrs.std()
    return gamma,error/sqrt(n_boxes)

def gamma_temp_scan(base_path,i_s=0, tmin=None, tmax=None, nsel_itg_loc='max_all_space', n_boxes=4, min_pts_per_box=8, nl_slowingdown=False):
    arr=process_temperature_folders(base_path)
    gamma_scan=np.zeros(len(arr))
    err_scan=np.zeros(len(arr))
    TH=np.zeros(len(arr))
    
    it=0
    for temps in arr:
        
        gamma_scan[it],err_scan[it] = gamma_box_slopes(path=arr[temps]+'/orb5_res.h5',i_s=i_s, tmin=tmin, tmax=tmax, nsel_itg_loc=nsel_itg_loc, n_boxes=n_boxes, min_pts_per_box=min_pts_per_box)
        TH[it]=temps
        it+=1
        
    
    ########________________######
    #Following section is dedicated to the recalculation of a SD tmperature.
    #For the moment the case with E_birth=5 parameter was taken for the adhoc Alexey-2022 case 
    #One needs to CORRECT this function in order to use it for different cases
    ########________________######

    if nl_slowingdown == True:
        E_birth=5
        for i in range(len(TH)):
            TH[i]=temperature_fin(1,TH[i]*E_birth) 
            
    return TH, gamma_scan, err_scan

def gamma_toroidal_scan(base_path,i_s=0, tmin=None, tmax=None, nsel_itg_loc='max_all_space',  n_boxes=4, min_pts_per_box=8, nsel_sound_units=False):
    arr=process_toroidal_n_folders(base_path)
    gamma_scan=np.zeros(len(arr))
    err_scan=np.zeros(len(arr))
    n_arr=np.zeros(len(arr))
    it=0
    for ns in arr:
        gamma_scan[it],err_scan[it] = gamma_box_slopes(path=arr[ns]+'/orb5_res.h5',i_s=i_s, tmin=tmin, tmax=tmax, nsel_itg_loc=nsel_itg_loc, n_boxes=n_boxes, min_pts_per_box=min_pts_per_box)
        n_arr[it]=ns
        it+=1
    
    if nsel_sound_units==True:
        factor=gamma_renormalization(arr[ns]+'/orb5_res.h5')
        gamma_scan, err_scan=gamma_scan*factor, err_scan*factor
        
    return n_arr, gamma_scan, err_scan

def gamma_profile(path, tmin=None, tmax=None,n_boxes=4, min_pts_per_box=8,n_samples=64):   # <- number of phi_s points you want
    phi_sc, phi_t, phi_s, phi_theta = phi_extraction(path)
    # choose evenly spaced indices across phi_s
    if n_samples is None or n_samples >= len(phi_s):
        idx = np.arange(len(phi_s))
    else:
        idx = np.linspace(0, len(phi_s)-1, n_samples).astype(int)

    phi_s_sparse = phi_s[idx]
    gamma_arr = np.zeros(len(idx))

    for j, i_s in enumerate(idx):
        slopes, stderrs= gamma_box_slopes(path=path, i_s=i_s, tmin=tmin, tmax=tmax,nsel_itg_loc='loc',n_boxes=n_boxes, min_pts_per_box=min_pts_per_box)
        gamma_arr[j] = slopes.mean()

    return phi_s_sparse, gamma_arr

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


def gamma_renormalization(path):
    ion_name=get_ion_name_auto(path)

    struct=File(path,'r') 
    atomic_mass=array(struct["/parameters/"+ion_name+"/atomic_mass_number"])
    index_mass=array(struct["/parameters/"+ion_name+"/mass"])
    Bc=array(struct["/equil/sc/B_c"])
    B_norm=array(struct["/equil/scalars/generic/b_norm"])
    d_norm=array(struct["/equil/scalars/generic/d_norm"])
    Te_speak=array(struct["parameters/electrons/T_speak"])
    r0_mid=array(struct["equil/scalars/generic/r0_mid"])
    struct.close()
    
    #____________________constants:____________________
    e=1.6*10**(-19)
    mi=1.67*10**(-27)*index_mass*atomic_mass
    mu0=4*pi*10**(-7)

    #_____________suprafusion case parameters:_________
    Te_speak=Te_speak*1.6*10**(-19)
    B0=Bc[0,0]/B_norm
    R0=r0_mid/d_norm
    
    factor=e*B0*R0/sqrt(Te_speak*mi)

    return factor
