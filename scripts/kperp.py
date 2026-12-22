from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts')
#from amplitude_phi import ITG_peak_finder
from gamma import process_toroidal_n_folders
from ITG_peakfinder import ITG_peak_s
path='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/shaped/n_scan/resolution_test/n110_dt10_ntot7/orb5_res.h5'

path_circ='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/inputs/ogyropsi.h5_Roman_circ_zerobeta'
path_res='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/test/n80/orb5_res.h5'
path_shaped='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/inputs/ogyropsi.h5_Roman_shaped_zerobeta'
path_high='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/shaped/n_scan/resolution_test/n130_dt10_ntot7/orb5_res.h5'
base_path_high='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/PEPR_SUPRA/shaped/n_scan/resolution_test/'
adhoc_path='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/adhoc/noEP/toroidal_scan/lx360/n50/orb5_res.h5'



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

def n_kperp_convertion(path, pathogropsi,tmin,tmax,smin=None,smax=None):
    ion_name=get_ion_name_auto(path)
    struct=File(pathogropsi,'r')
    R=array(struct["/data/var2d/R"])
    struct.close()
    r_norm=(R[0]-R[0,0])/(R[0,-1]-R[0,0])
    R_len=len(r_norm)
    s=np.linspace(0,1,R_len)
    
    struct=File(path,'r')
    q=array(struct["/equil/profiles/generic/q"])
    #Ti=array(struct["/equil/profiles/"+ion_name+"/t_pic"])
    Te=array(struct["/equil/profiles/electrons/t_pic"])
    atomic_mass=array(struct["/parameters/"+ion_name+"/atomic_mass_number"])
    index_mass=array(struct["/parameters/"+ion_name+"/mass"])
    n=array(struct["/parameters/fields/nfilt1"])
    Te_speak=array(struct["parameters/electrons/T_speak"])
    Bc=array(struct["/equil/sc/B_c"])
    B_norm=array(struct["/equil/scalars/generic/b_norm"])
    d_norm=array(struct["/equil/scalars/generic/d_norm"])
    s_el=array(struct["equil/profiles/electrons/s_prof"])
    s_q=array(struct["equil/profiles/generic/sgrid_eq"])
    r_s=array(struct["equil/sc/r_c"])
    s_r=array(struct["equil/sc/coord1"])
    B=Bc[0,0]/B_norm
    R0=array(struct['/equil/scalars/generic/r0_mid'])
    struct.close()
    
    
    mi=1.67*10**(-27)*index_mass*atomic_mass
    e=1.6*10**(-19)
    idx_q = np.argmin(np.abs(ITG_peak_s(path,tmin,tmax,smin,smax)-s_q))
    idx_s = np.argmin(np.abs(ITG_peak_s(path,tmin,tmax,smin,smax)-s_r))
    q=q[idx_q]
    r_itg=r_s[0,idx_s]/d_norm-R0/d_norm
    kperprhoi=(n*q*sqrt(mi/e*Te_speak)/B/r_itg)[0] #minor radius in meters
    '''#plot(s_r,r_s[0]/d_norm-6)
    print('n=',n)
    print('s=',ITG_peak_s(path,tmin,tmax))
    print('q=',q)
    print('mi=',mi)
    print('Te_speak=',Te_speak)
    print('B=',B)
    print('r_itg=',r_itg)
    print('k_perp', q*n/r_itg)
    print('________')'''
    return kperprhoi

def n_kperp_convertion_adhoc(path,tmin,tmax):
    struct=File(path,'r')
    q=array(struct["/equil/profiles/generic/q"])
    Ti=array(struct["/equil/profiles/deuterium/t_pic"])

    Bc=array(struct["/equil/sc/B_c"])
    rsc=array(struct["/equil/sc/r_c"])
    s_extr=array(struct["/equil/sc/coord1"])

    d_norm=array(struct["/equil/scalars/generic/d_norm"])
    B_norm=array(struct["/equil/scalars/generic/b_norm"])
    R0=array(struct["/equil/scalars/generic/r0_mid"])/d_norm
    a=array(struct["/equil/scalars/generic/a_mid"])/d_norm

    lx=array(struct["/parameters/equil/lx"])
    n=array(struct["/parameters/fields/nfilt1"])
    struct.close()

    s_ITG=ITG_peak_s(path,tmin,tmax)
    idx_s=np.argmin(np.abs(s_ITG-s_extr))
    r=rsc[0]/d_norm-R0
    r_itg=r[idx_s]

    B=Bc[0]/B_norm
    q_itg=q[idx_s]
    Bspeak=B[len(B)// 2]
    Tispeak=Ti[len(Ti)// 2]

    kperprhoi=2*n/lx*q_itg*Bspeak/(B[idx_s])*sqrt(Ti[idx_s]/Tispeak)*a/r_itg
    #kperprhoi=2*n/lx*q_itg*Bspeak/(B[idx_s])*sqrt(Ti[idx_s]/Tispeak)*a/0.5
    #print(r_itg)
    return kperprhoi

def n_kperp_convertion_folder(base_path, pathogropsi,tmin,tmax):
    arr=process_toroidal_n_folders(base_path)
    k_perp_arr=np.zeros(len(arr))
    n_arr=np.zeros(len(arr))
    it=0
    for ns in arr:
        n_arr[it]=ns
        k_perp_arr[it]=n_kperp_convertion(arr[ns]+'/orb5_res.h5', pathogropsi,tmin,tmax)
        it+=1
    return k_perp_arr

def n_kperp_convertion_folder_adhoc(base_path,tmin,tmax):
    arr=process_toroidal_n_folders(base_path)
    k_perp_arr=np.zeros(len(arr))
    n_arr=np.zeros(len(arr))
    it=0
    for ns in arr:
        n_arr[it]=ns
        k_perp_arr[it]=n_kperp_convertion_adhoc(arr[ns]+'/orb5_res.h5',tmin,tmax)
        it+=1
    return k_perp_arr

"""def n_kperp_convertion_folder(case, base_path, pathogropsi,tmin,tmax):
    arr=process_toroidal_n_folders(base_path)
    k_perp_arr=np.zeros(len(arr))
    n_arr=np.zeros(len(arr))
    it=0
    for ns in arr:
        n_arr[it]=ns
        if case=='adhoc':
            k_perp_arr[it]=n_kperp_convertion_adhoc(arr[ns]+'/orb5_res.h5',tmin,tmax)
        elif case=='supra_3201':
            k_perp_arr[it]=n_kperp_convertion(arr[ns]+'/orb5_res.h5', pathogropsi,tmin,tmax)
        elif case=='supra_2761':
            k_perp_arr[it]=n_kperp_convertion(arr[ns]+'/orb5_res.h5', pathogropsi,tmin,tmax)
            
        it+=1
    return k_perp_arr"""