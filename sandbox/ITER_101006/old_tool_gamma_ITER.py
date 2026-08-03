from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks

def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    return idx

def phi_extraction(path):
    pathITG='/media/test-Samsung-SSD/roma/EP_profiles/ITG_from_Alexey/Simulations/'+path
    struct=File(pathITG,'r')
    phi_sc=array(struct["/data/var2d/generic/potsc/data"])
    phi_t=array(struct["/data/var2d/generic/potsc/time"])
    phi_s=array(struct["/data/var2d/generic/potsc/coord1"])
    phi_theta=array(struct["/data/var2d/generic/potsc/coord2"])
    struct.close()
    

    return phi_sc, phi_t,phi_s,phi_theta
 
#Function to calculate the growthrate
def gamma_averaged(path, time_start, time_end): 
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    s=101 #ITER case
    s=120 #Alexey case

    # max_pol_av_s: evolution in time by taking maximum value of the phi in poloidal direction and averaging it in radial scan
    max_pol_av_s=np.zeros(len(phi_t))
    #max_pol_130: evolution in time by taking maximum value of phi in poloidal direction at the s[130]
    max_pol_130=np.zeros(len(phi_t))
    
    for i in range(len(phi_t)):
        for j in range (len(phi_s)):
            max_pol_av_s[i]+=np.max(phi_sc[i,:,j])
        max_pol_130[i]=np.max(phi_sc[i,:,s])
    
    max_pol_av_s=max_pol_av_s/len(phi_s)
    
    d=1

    timestep=(phi_t[2]-phi_t[1])
    i_start=int(find_nearest(phi_t, time_start))
    i_finish=int(find_nearest(phi_t, time_end))
    delta=int((i_finish-i_start)/d)
    

    gamma_max_pol_av_s_arr=np.zeros(d)
    gamma_max_pol_130_arr=np.zeros(d)
    for jd in range (d):
        a=i_start+jd*delta
        b=min(i_finish,i_start+(jd+1)*delta)
        gamma_max_pol_av_s_arr[jd]=np.polyfit(phi_t[a:b],np.log(max_pol_av_s[a:b]),1)[0]
        gamma_max_pol_130_arr[jd]=np.polyfit(phi_t[a:b],np.log(max_pol_130[a:b]),1)[0]

    
    err_max_pol_av_s=std(gamma_max_pol_av_s_arr)/sqrt(d)
    err_max_pol_130=std(gamma_max_pol_130_arr)/sqrt(d)
    
    gamma_max_pol_av_s=mean(gamma_max_pol_av_s_arr)
    gamma_max_pol_130=mean(gamma_max_pol_130_arr)

    if d==1:
        gamma_max_pol_av_s,cov_max_pol_av_s= np.polyfit(phi_t[i_start:i_finish],np.log(max_pol_av_s[i_start:i_finish]),1, cov=True)
        gamma_max_pol_130,cov_max_pol_130= np.polyfit(phi_t[i_start:i_finish],np.log(max_pol_130[i_start:i_finish]),1, cov=True)
        gamma_max_pol_130=gamma_max_pol_130[0]
        gamma_max_pol_av_s=gamma_max_pol_av_s[0]
        err_max_pol_av_s=sqrt(diag(cov_max_pol_av_s))[0]
        err_max_pol_130=sqrt(diag(cov_max_pol_130))[0]



    return gamma_max_pol_av_s, err_max_pol_av_s, gamma_max_pol_130, err_max_pol_130


def e_rad_tot_max(path):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)

    Er = -gradient(phi_sc, axis=2)  # radial gradient
    Er_mean_theta = mean(Er, axis=1)  
    Er_mean_s = mean(Er, axis=2)
    Er_max = np.max(np.abs(Er), axis=(1, 2))
    Er_global = mean(Er, axis=(1, 2))  # 1D array over time
    return phi_t,phi_s,Er_max

def gamma_E(path, time_start, time_end,s): 
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    Er = -gradient(phi_sc, axis=2)
    #s=101 #ITER case
    #s=120 #Alexey case

    # max_pol_av_s: evolution in time by taking maximum value of the phi in poloidal direction and averaging it in radial scan
    max_pol_av_s=np.zeros(len(phi_t))
    #max_pol_130: evolution in time by taking maximum value of phi in poloidal direction at the s[130]
    max_pol_130=np.zeros(len(phi_t))
    
    for i in range(len(phi_t)):
        for j in range (len(phi_s)):
            max_pol_av_s[i]+=np.max(Er[i,:,j])
        max_pol_130[i]=np.max(Er[i,:,s])
    
    max_pol_av_s=max_pol_av_s/len(phi_s)
    
    d=1

    timestep=(phi_t[2]-phi_t[1])
    i_start=int(find_nearest(phi_t, time_start))
    i_finish=int(find_nearest(phi_t, time_end))
    delta=int((i_finish-i_start)/d)
    

    gamma_max_pol_av_s_arr=np.zeros(d)
    gamma_max_pol_130_arr=np.zeros(d)
    for jd in range (d):
        a=i_start+jd*delta
        b=min(i_finish,i_start+(jd+1)*delta)
        gamma_max_pol_av_s_arr[jd]=np.polyfit(phi_t[a:b],np.log(max_pol_av_s[a:b]),1)[0]
        gamma_max_pol_130_arr[jd]=np.polyfit(phi_t[a:b],np.log(max_pol_130[a:b]),1)[0]

    
    err_max_pol_av_s=std(gamma_max_pol_av_s_arr)/sqrt(d)
    err_max_pol_130=std(gamma_max_pol_130_arr)/sqrt(d)
    
    gamma_max_pol_av_s=mean(gamma_max_pol_av_s_arr)
    gamma_max_pol_130=mean(gamma_max_pol_130_arr)

    if d==1:
        gamma_max_pol_av_s,cov_max_pol_av_s= np.polyfit(phi_t[i_start:i_finish],np.log(max_pol_av_s[i_start:i_finish]),1, cov=True)
        gamma_max_pol_130,cov_max_pol_130= np.polyfit(phi_t[i_start:i_finish],np.log(max_pol_130[i_start:i_finish]),1, cov=True)
        gamma_max_pol_130=gamma_max_pol_130[0]
        gamma_max_pol_av_s=gamma_max_pol_av_s[0]
        err_max_pol_av_s=sqrt(diag(cov_max_pol_av_s))[0]
        err_max_pol_130=sqrt(diag(cov_max_pol_130))[0]



    return gamma_max_pol_av_s, err_max_pol_av_s, gamma_max_pol_130, err_max_pol_130