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
from ITG_peakfinder import ITG_peak_finder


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

def ampltude_phi_legend(path, legend,i_s, color='null'):#Extract the growth evolution of the scalar potential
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
        semilogy(phi_t/10000,max_pol_130, label=legend)
    else: 
        semilogy(phi_t/10000,max_pol_130, label=legend, color=color)
    
    xlabel(r'$t\cdot10^4\,\Omega_{ci}$', fontsize=18)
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
    return 1

