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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from temp_convertion import *
from ITG_peakfinder import *
from gamma import main_mode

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


def omega(path, i_s, tmin, tmax, nsel_itg_loc='loc_s'):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    
    if nsel_itg_loc=='max_s':
        i_s=ITG_peak_finder(path, tmin=tmin,tmax=tmax)
        #print('max ITG: i_s, s=', i_s,phi_s[i_s])
        pot=phi_sc[:, :, i_s]
    elif nsel_itg_loc=='aver_s':
        pot=np.mean(phi_sc, axis=-1)
    elif nsel_itg_loc=='max_all_space':
        for i_t in range(len(phi_t)):
            phi_max=np.zeros(len(phi_t))
            phi_max[i_t]=np.max(phi_sc[i_t])
        pot=np.mean(phi_sc, axis=-1)
        print('diag not finished, plotting for aver_s')
    elif nsel_itg_loc=='loc_s':
        pot=phi_sc[:, :, i_s]

    dt = phi_t[1]-phi_t[0]             # time step (adjust to your data)
    i_tmin = np.argmin(np.abs(phi_t - tmin))
    i_tmax = np.argmin(np.abs(phi_t - tmax))
    phi_t_sliced=phi_t[i_tmin:i_tmax]
    pot=pot[i_tmin:i_tmax]
    # Average over theta, or pick a specific theta depending on what you want
    
    
    
    
    phi_time_series = np.mean(pot, axis=1)   # shape (Nt,)
    peaks, _ = find_peaks(phi_time_series)
    if len(peaks) < 2:
        print("Not enough peaks found to calculate frequency. Check time window.")
        return None

    #Calculate real frequency (omega)
    #The time difference between peaks is the period T
    peak_times = phi_t_sliced[peaks]
    periods = np.diff(peak_times)
    mean_period = np.mean(periods)
    omega_val = 2 * np.pi / mean_period
    #semilogy(phi_t_sliced, phi_time_series)
    #plot(peaks)
    return omega_val


def omega_fft_inconsistent(path, i_s, tmin, tmax, nsel_itg_loc='loc_s'):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)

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
    
    """dt = phi_t[1]-phi_t[0]             # time step (adjust to your data)

    tmin = tmin if tmin is not None else phi_t[0]
    tmax = tmax if tmax is not None else phi_t[-1]
    mask = (phi_t >= tmin) & (phi_t <= tmax)

    phi_t = phi_t[mask]
    phi_signal = phi_signal[mask]

    
    freqs = np.fft.fftfreq(phi_signal.size, d=dt)
    fft_vals = np.fft.fft(phi_signal)

    # Only keep positive frequencies
    pos_mask = freqs > 0
    freqs = freqs[pos_mask]
    fft_vals = np.abs(fft_vals[pos_mask])

    #omega=freqs[np.argmax(fft_vals)]*2*pi
    return freqs*2*pi, fft_vals"""
    # 1. Apply time mask first
    tmin = tmin if tmin is not None else phi_t[0]
    tmax = tmax if tmax is not None else phi_t[-1]
    mask = (phi_t >= tmin) & (phi_t <= tmax)
    
    phi_t_sub = phi_t[mask]
    phi_signal_sub = phi_signal[mask]
    
    N = phi_signal_sub.size
    if N < 2:
        raise ValueError("Selected time range contains fewer than 2 points for FFT.")
    
    # 2. Compute dt from the sliced time array
    dt = np.mean(np.diff(phi_t_sub))  # handles minor numerical jitter safely
    
    # 3. FFT Computation
    freqs = np.fft.fftfreq(N, d=dt)
    fft_vals = np.fft.fft(phi_signal_sub)
    
    # 4. Single-sided spectrum (positive frequencies)
    pos_mask = freqs >= 0  # Include 0 if you want DC offset, or > 0 for AC only
    freqs = freqs[pos_mask]
    
    # Normalize by N and scale non-DC components by 2 for real signals
    fft_abs = np.abs(fft_vals[pos_mask]) / N
    fft_abs[1:] = 2.0 * fft_abs[1:]  # Scale non-zero frequencies
    
    # Return angular frequency omega = 2*pi*f and normalized FFT amplitudes
    omega = freqs * 2 * np.pi
    return omega, fft_abs

def omega_fft(path, i_s, tmin, tmax, nsel_itg_loc='loc_s', phi_data=None):
    if phi_data is not None:
        phi_sc, phi_t, phi_s, phi_theta = phi_data
    else:
        phi_sc, phi_t, phi_s, phi_theta = phi_extraction(path)
    i_tmin = np.argmin(np.abs(phi_t - tmin))
    i_tmax = np.argmin(np.abs(phi_t - tmax))
    # Extract the data at the desired radius
    phi_sc = phi_sc[i_tmin:i_tmax]
    if nsel_itg_loc == 'max_mode':
        phi_t, phi_signal = main_mode(path)
    else:
        if nsel_itg_loc == 'max_s':
            i_s = ITG_peak_finder(path, tmin, tmax)
            phi_signal = phi_sc[:, 0, i_s]
        elif nsel_itg_loc == 'max_all_space':
            phi_signal = np.max(phi_sc, axis=(1, 2))
        elif nsel_itg_loc == 'loc_s':
            phi_signal = phi_sc[:, 0, i_s]

    dt = phi_t[1] - phi_t[0]            
    # Fourier Transform in time
    freqs = np.fft.fftfreq(phi_signal.size, d=dt)
    fft_vals = np.fft.fft(phi_signal - np.mean(phi_signal))
    # Only keep positive frequencies
    pos_mask = freqs > 0
    freqs = freqs[pos_mask]
    fft_vals = np.abs(fft_vals[pos_mask])

    omega = freqs[np.argmax(fft_vals)] * 2 * pi

    return freqs * 2 * pi, fft_vals

def omega_fft_max(path, i_s, tmin, tmax, nsel_itg_loc='loc_s'):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)

    if nsel_itg_loc == 'max_mode':
            phi_t, phi_signal = main_mode(path)
    else:
        phi_sc, phi_t, phi_s, phi_theta = phi_extraction(path)
    
        if nsel_itg_loc == 'max_s':
            i_s = ITG_peak_finder(path, tmin, tmax)
            # Vectorized max across poloidal direction at radial index i_s
            phi_signal = phi_sc[:, 0, i_s]
    
        elif nsel_itg_loc == 'max_all_space':
            # Vectorized max across both spatial dimensions (poloidal & radial)
            phi_signal = np.max(phi_sc, axis=(1, 2))
        elif nsel_itg_loc == 'loc_s':
            phi_signal = phi_sc[:, 0, i_s]
    
    dt = phi_t[1]-phi_t[0]             # time step (adjust to your data)

    tmin = tmin if tmin is not None else phi_t[0]
    tmax = tmax if tmax is not None else phi_t[-1]
    mask = (phi_t >= tmin) & (phi_t <= tmax)

    phi_t = phi_t[mask]
    phi_signal = (phi_signal[mask])

    
    freqs = np.fft.fftfreq(phi_signal.size, d=dt)
    fft_vals = np.fft.fft(phi_signal)

    # Only keep positive frequencies
    pos_mask = freqs > 0
    freqs = freqs[pos_mask]
    fft_vals = np.abs(fft_vals[pos_mask])

    #omega=freqs[np.argmax(fft_vals)]*2*pi
    #return freqs*2*pi, fft_vals
    omega_peak=2*np.pi*freqs[np.where(fft_vals==max(fft_vals))[0].item()]
    return omega_peak

def omega_plot(path, i_s):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    dt = phi_t[1]-phi_t[0]             # time step (adjust to your data)

    # Extract the data at the desired radius
    phi_at_r = phi_sc[:, :, i_s]   # shape (Nt, Ntheta)

    # Average over theta, or pick a specific theta depending on what you want
    phi_time_series = np.mean(phi_sc[:, :, i_s], axis=1)   # shape (Nt,)
    #phi_time_series=phi_sc[:, 0, radial_index]
    # Fourier Transform in time
    freqs = np.fft.fftfreq(phi_time_series.size, d=dt)
    fft_vals = np.fft.fft(phi_time_series)

    # Only keep positive frequencies
    pos_mask = freqs > 0
    freqs = freqs[pos_mask]
    fft_vals = np.abs(fft_vals[pos_mask])

    # Plot spectrum
    figure(figsize=(8,5))
    plot(freqs*2*pi, fft_vals, label=f'Radial index {i_s}')
    xlabel('Frequency [Omeca_ci]')
    ylabel('Amplitude')
    title('Fourier Transform of phi_sc at max mode amplitude location')
    legend()
    grid(True)
    show()
    omega=freqs[np.argmax(fft_vals)]*2*pi
    return omega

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

def mass_density(path):
    """
    Calculates the total plasma mass density profile from an H5 file by 
    dynamically identifying species and extracting their masses and profiles.
    """
    total_mass_density = None

    # Open the HDF5 file
    with File(path, 'r') as struct:
    
        # 1. Get all available species under equil/profiles
        profiles_group = struct["equil/profiles"]
        species_list = list(profiles_group.keys())
        
        print(f"Found species/profiles: {species_list}")
        
        # === NEW: Find the first valid ion species to establish the reference mass ===
        first_ion = None
        for species in species_list:
            if species not in ['generic', 'electrons']:
                first_ion = species
                break
                
        if first_ion is None:
            print("Error: No valid ion species found to define the reference mass.")
            return None
            
        # Compute the physical mass of the first species
        try:
            first_atomic_mass = np.array(struct[f"parameters/{first_ion}/atomic_mass_number"])[0]
            mass_of_first_specie = first_atomic_mass * 1.67 * 10**(-27) # Mass in kg
            print(f"Reference species: '{first_ion}' | Baseline Mass = {mass_of_first_specie:.4e} kg")
        except KeyError as e:
            print(f"Error: Could not read reference mass from '{first_ion}'. Details: {e}")
            return None
        # ============================================================================
        
        # 2. Iterate through species and calculate mass density
        for species in species_list:
            # Skip the 'generic' and 'electrons' profiles
            if species in ['generic', 'electrons']:
                print(f"Skipping '{species}' profile...")
                continue
            
            # Define paths for density profile and parameters
            n_speak_path = f"parameters/{species}/n_speak"
            atomic_mass_path = f"parameters/{species}/atomic_mass_number"
            mass_path = f"parameters/{species}/mass"
            
            # Check if the expected density profile exists for this species
            if n_speak_path not in struct:
                print(f"Warning: No density profile (n_speak) found for '{species}'. Skipping.")
                continue
                
            # Extract the number density profile
            n_speak = np.array(struct[n_speak_path])
            
            # Extract mass parameters dynamically using the species name
            try:
                atomic_mass = np.array(struct[atomic_mass_path])[0]
                index_mass = np.array(struct[mass_path])[0]
                
                print(f"Processing '{species}': Atomic Mass No = {atomic_mass}, Mass Parameter = {index_mass}, Actual mass ={index_mass * mass_of_first_specie} Density on axis = {n_speak[0]}")
            except KeyError as e:
                print(f"Warning: Could not find mass parameters for '{species}'. Error: {e}. Skipping.")
                continue
            
            # 3. Compute contribution to the total mass density
            # Physical mass = current index_mass * mass of the first species
            physical_mass = index_mass * mass_of_first_specie
            
            species_mass_density = n_speak * physical_mass
            
            if total_mass_density is None:
                # Initialize the array with the same shape as the profiles
                total_mass_density = np.zeros_like(n_speak, dtype=float)
                
            total_mass_density += species_mass_density

    return total_mass_density 

def omega_renormalization(path, convention='sound'):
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
    mi=mi[0]
    mu0=4*pi*10**(-7)
    #_____________suprafusion case parameters:_________
    Te_speak=Te_speak*1.6*10**(-19)
    B0=Bc[0,0]/B_norm
    R0=r0_mid/d_norm
    rho_m=mass_density(path)[0]
    Omega_ci=e*B0/mi
    #rho_m=5.502767624972403*10**19*3.340000094850832*10**(-27)
    omega_a=B0/R0/sqrt(mu0*rho_m)
    print("mass density=", rho_m)
    if convention=='sound':
        factor=e*B0*R0/sqrt(Te_speak*mi)
    elif convention=='alfven':
        factor=Omega_ci/omega_a
        print('omega_a in kHz, Va/R0 =', omega_a/1000/(2*np.pi))
    return factor

def omega_scan(base_path,i_s=140, nsel_itg_loc='loc_s', tmin=10000, tmax=30000, nl_slowingdown=False, nsel_mode='peak'):
    arr=process_temperature_folders(base_path)
    omega_scan=np.zeros(len(arr))
    TH=np.zeros(len(arr))
    it=0
    for temps in arr:
        if nsel_mode =='peak':
            omega_scan[it] = omega(path=arr[temps]+'/orb5_res.h5',i_s=i_s,tmin=tmin,tmax=tmax, nsel_itg_loc=nsel_itg_loc)
        elif nsel_mode =='fft':
            omega_scan[it] = omega_fft_max(path=arr[temps]+'/orb5_res.h5',i_s=i_s,tmin=tmin,tmax=tmax, nsel_itg_loc=nsel_itg_loc)
        TH[it]=temps
        it+=1
        #print(ITG_peak_finder(arr[temps]+'/orb5_res.h5'))###TO CORRECT
    if nl_slowingdown == True:
        E_birth=5
        for i in range(len(TH)):
            TH[i]=temperature_fin(1,TH[i]*E_birth) ###TO CORRECT

    return TH, omega_scan

def omega_toroidal_scan(base_path, i_s, tmin, tmax, nsel_sound_units=False, nsel_itg_loc='loc_s', nsel_mode='peak'):
    arr=process_toroidal_n_folders(base_path)
    omega_scan=np.zeros(len(arr))
    n_arr=np.zeros(len(arr))
    it=0
    for ns in arr:
        if nsel_mode =='peak':
            omega_scan[it] = omega(path=arr[ns]+'/orb5_res.h5',i_s=i_s, tmin=tmin, tmax=tmax, nsel_itg_loc=nsel_itg_loc)
        elif nsel_mode =='fft':
            omega_scan[it] = omega_fft_max(path=arr[ns]+'/orb5_res.h5',i_s=i_s,tmin=tmin,tmax=tmax, nsel_itg_loc=nsel_itg_loc)
        n_arr[it]=ns
        it+=1
    
    if nsel_sound_units==True:
        factor=omega_renormalization(arr[ns]+'/orb5_res.h5')
        omega_scan=omega_scan*factor
        
    return n_arr, omega_scan

def omega_radial(path, tmin, tmax, num_points=None):
    """
    Computes omega_r with adjustable discretization.
    
    Parameters:
    - path, tmin, tmax: Passed to helper functions.
    - num_points: Int. The number of discretization points desired. 
                  If None, it evaluates every point in phi_s.
    """
    phi_sc, phi_t, phi_s, phi_theta = phi_extraction(path)
    total_points = len(phi_s)
    
    # 1. Define the indices based on the desired discretization
    if num_points is None or num_points >= total_points:
        indices = np.arange(total_points)
    else:
        # Generate 'num_points' evenly spaced integers across the array length
        indices = np.linspace(0, total_points - 1, num=num_points, dtype=int)
        # Ensure indices are unique (handles edge cases with small arrays)
        indices = np.unique(indices)
    
    # 2. Initialize the array with the new reduced size
    omega_r = np.zeros(len(indices))
    
    # 3. Loop only over the selected indices
    for idx, i_s in enumerate(indices):
        omega_r[idx] = omega(path, i_s, tmin, tmax)
        
    # Returning both omega_r and the corresponding phi_s points for accurate mapping
    return omega_r, phi_s[indices]