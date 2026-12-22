from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
from matplotlib.ticker import ScalarFormatter

import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from ITG_peakfinder import ITG_peak_finder,ITG_peak_s


def find_nearest(array, value):
    array = np.asarray(array)
    idx = (np.abs(array - value)).argmin()
    return idx

def phi_extraction(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    #pathITG='/media/test-Samsung-SSD/roma/ITG_from_Alexey/Simulations/'+path
    struct=File(pathITG,'r')
    phi_sc=array(struct["/data/var2d/generic/potsc/data"])
    phi_t=array(struct["/data/var2d/generic/potsc/time"])
    phi_s=array(struct["/data/var2d/generic/potsc/coord1"])
    phi_theta=array(struct["/data/var2d/generic/potsc/coord2"])
    #dt=array(struct['/parameters/basic/dt'])
    struct.close()
    #print(dt)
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

def ampltude_phi(path):#Extract the growth evolution of the scalar potential
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    s=120
    #s=101 #ITER
    # max_pol_av_s: evolution in time by taking maximum value of the phi in poloidal direction and averaging it in radial scan
    max_pol_av_s=np.zeros(len(phi_t))
    #max_pol_130: evolution in time by taking maximum value of phi in poloidal direction at the s[130]
    max_pol_130=np.zeros(len(phi_t))
    #av_pol_130: evolution in time by taking average in theta at the s[130]
    av_pol_130=np.zeros(len(phi_t))

    for i in range(len(phi_t)):
        for j in range (len(phi_s)):
            max_pol_av_s[i]+=np.max(phi_sc[i,:,j])
        max_pol_130[i]=np.max(phi_sc[i,:,s])

        for j in range (len(phi_theta)):
            av_pol_130[i]+=phi_sc[i,j,s]
    
    av_pol_130=av_pol_130/len(phi_theta)
    
    max_pol_av_s=max_pol_av_s/len(phi_s)
   
   
    semilogy(phi_t,max_pol_130)
    xlabel(r'$t\cdot\Omega_{ci}$', fontsize=18)
    ylabel(r'$log\phi$', fontsize=18)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)

    formatter1 = ScalarFormatter(useMathText=True)
    formatter1.set_powerlimits((-3, 3))
    


    return phi_t, max_pol_av_s, max_pol_130

def amplitude_phi_legend(path, legend,i_s, color='null'):#Extract the growth evolution of the scalar potential
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    #s=120
    #s=100 #ITER
    #s=372 #ITER outmost initial pert
    #s=140
    # max_pol_av_s: evolution in time by taking maximum value of the phi in poloidal direction and averaging it in radial scan
    max_pol_av_s=np.zeros(len(phi_t))
    #max_pol_130: evolution in time by taking maximum value of phi in poloidal direction at the s[130]
    max_pol_130=np.zeros(len(phi_t))
    #av_pol_130: evolution in time by taking average in theta at the s[130]
    av_pol_130=np.zeros(len(phi_t))
    #print(phi_s[i_s])
    for i in range(len(phi_t)):
        for j in range (len(phi_s)):
            max_pol_av_s[i]+=np.max(phi_sc[i,:,j])
        max_pol_130[i]=np.max(phi_sc[i,:,i_s])

        for j in range (len(phi_theta)):
            av_pol_130[i]+=phi_sc[i,j,i_s]
    
    av_pol_130=av_pol_130/len(phi_theta)
    
    max_pol_av_s=max_pol_av_s/len(phi_s)
   
    if color=='null':
        semilogy(phi_t,max_pol_130, label=legend)
    else: 
        semilogy(phi_t,max_pol_130, label=legend, color=color)
    
    xlabel(r'$t\Omega_{ci}$', fontsize=18)
    ylabel(r'$log\phi$', fontsize=18)
    
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)

    formatter1 = ScalarFormatter(useMathText=True)
    formatter1.set_powerlimits((-3, 3))
    
    return phi_t, max_pol_av_s, max_pol_130

def amplitude_phi_max(path,legend, color='null'):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    phi_max=np.zeros(len(phi_t))
    for i_t in range(len(phi_t)):
        phi_max[i_t]=np.max(phi_sc[i_t])
    if color=='null':
        semilogy(phi_t,phi_max,label=legend)
    else: 
        semilogy(phi_t,phi_max,label=legend, color=color)
    xlabel(r'$t\cdot\Omega_{ci}$', fontsize=18)
    ylabel(r'$log\phi$', fontsize=18)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)
    
    formatter1 = ScalarFormatter(useMathText=True)
    formatter1.set_powerlimits((-3, 3))

    return phi_t,phi_max

def phi_space_plot(path, i_t=-1, smin=None, smax=None):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
    istart=0
    ifin=-1
    if smin!=None and smax!=None:
        istart=np.argmin(np.abs(phi_s-smin))
        ifin=np.argmin(np.abs(phi_s-smax))

    
    fig,ax=subplots(figsize=(10,5))
    heatmap = ax.pcolormesh(phi_s[istart:ifin],phi_theta, phi_sc[i_t,:,istart:ifin], shading='auto', cmap='RdBu_r', rasterized=True)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)
    ax.set_xlabel(r"s", fontsize=18)
    ax.set_ylabel(r"$\theta$", fontsize=18)
    fig.tight_layout()
    return 1

def q_extraction(path):
    if path[0:6]=='/media':
        path=path
    else:
        path='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    struct=File(path,'r')
    q=array(struct["equil/profiles/generic/q"])
    sq=array(struct["equil/profiles/generic/sgrid_eq"])

    return sq, q

def find_resonance_positions(path, n=40, delta_m=9, s_ref=0.5):
    """
    Calculates the radial positions of rational surfaces for a given toroidal 
    mode n and poloidal filter window delta_m.
    """
    # 1. Extract radial grid (sq) and q-profile (your starting code)
    sq, q = q_extraction(path)
    qn = q * n
    
    # 2. Determine the central poloidal mode m0 at the mode's radial location
    # (Update s_ref to match where your mode actually peaks, e.g., 0.5)
    q_ref = np.interp(s_ref, sq, q)
    m0 = int(np.round(q_ref * n))
    
    # 3. Complete your m_arr logic
    # This replaces np.zeros with a direct array of integers
    m_arr = np.arange(m0 - delta_m, m0 + delta_m + 1)
    
    # 4. Find the radial positions (sq) where qn = m
    resonance_dict = {}
    
    for m in m_arr:
        # Find indices where the array (qn - m) crosses zero
        crossings = np.where(np.diff(np.sign(qn - m)))[0]
        
        s_res_list = []
        for idx in crossings:
            # Linear interpolation to find the exact sub-grid radial position
            s1, s2 = sq[idx], sq[idx + 1]
            qn1, qn2 = qn[idx], qn[idx + 1]
            
            s_res = s1 + (s2 - s1) * (m - qn1) / (qn2 - qn1)
            s_res_list.append(s_res)
        
        # Only store m values that actually exist inside your radial domain
        if s_res_list:
            resonance_dict[m] = s_res_list
            
    return resonance_dict, sq


def phi_space_plot_res(path, i_t=-1,n=40,delta_m=9, smin=None, smax=None, tmin=None, tmax=None):
    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)    
    istart=0
    ifin=-1
    if smin!=None and smax!=None:
        istart=np.argmin(np.abs(phi_s-smin))
        ifin=np.argmin(np.abs(phi_s-smax))

    s_ref= ITG_peak_s(path=path,tmin=tmin, tmax=tmax)
    fig,ax=subplots(figsize=(10,5))
    heatmap = ax.pcolormesh(phi_s[istart:ifin],phi_theta, phi_sc[i_t,:,istart:ifin], shading='auto', cmap='RdBu_r', rasterized=True)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)

    resonance_dict, sq=find_resonance_positions(path, n, delta_m, s_ref)
    for m, positions in resonance_dict.items():
        for s in positions:
            print(f"Mode m={m} has a rational surface at s={s:.4f}")
            ax.vlines(s, 0, 2*np.pi)
    ax.set_xlabel(r"s", fontsize=18)
    ax.set_ylabel(r"$\theta$", fontsize=18)
    ax.set_xlim(phi_s[0],phi_s[-1])
    fig.tight_layout()
    return 1


def Apar_extraction(path):
    if path[0:6]=='/media':
        pathITG=path
    else:
        pathITG='/media/test-Samsung-SSD/roma/Work/simulations/'+path
    #pathITG='/media/test-Samsung-SSD/roma/ITG_from_Alexey/Simulations/'+path
    struct=File(pathITG,'r')
    Apar_sc=array(struct["/data/var2d/generic/potsc2/data"])
    Apar_t=array(struct["/data/var2d/generic/potsc2/time"])
    Apar_s=array(struct["/data/var2d/generic/potsc2/coord1"])
    Apar_theta=array(struct["/data/var2d/generic/potsc2/coord2"])
    #dt=array(struct['/parameters/basic/dt'])
    struct.close()
    #print(dt)
    return Apar_sc, Apar_t,Apar_s,Apar_theta

def amplitude_Apar_max(path,legend, color='null'):
    Apar_sc, Apar_t,Apar_s,Apar_theta=Apar_extraction(path)
    Apar_max=np.zeros(len(Apar_t))
    for i_t in range(len(Apar_t)):
        Apar_max[i_t]=np.max(Apar_sc[i_t])
    if color=='null':
        semilogy(Apar_t,Apar_max,label=legend)
    else: 
        semilogy(Apar_t,Apar_max,label=legend, color=color)
    xlabel(r'$t\cdot\Omega_{ci}$', fontsize=18)
    ylabel(r'$log A_\parallel$', fontsize=18)
    rc('xtick', labelsize=16)
    rc('ytick', labelsize=16)
    
    formatter1 = ScalarFormatter(useMathText=True)
    formatter1.set_powerlimits((-3, 3))

    return Apar_t,Apar_max