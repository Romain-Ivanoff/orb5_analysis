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
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from omega import omega_fft
from omega import phi_extraction, omega_renormalization
from simplified_SAW import plot_SAW, SAW_all
rcParams.update({

    "font.family": "serif",
    "mathtext.fontset": "cm",
    "font.size": 9,

    "axes.labelsize": 11,
    "axes.titlesize": 10,

    "legend.fontsize": 9,

    "xtick.labelsize": 9,
    "ytick.labelsize": 9,

    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,

    "axes.linewidth": 0.7,
    "lines.linewidth": 1.0,
})
fig_width = 3.35   # inches ≈ 85 mm
fig_height = 2.8
"""

rcParams.update(
    {
        # Fonts & Math
        "font.family": "serif",
        "mathtext.fontset": "cm",
        "font.size": 7,
        # Axes & Titles
        "axes.labelsize": 11,
        "axes.titlesize": 8,
        "axes.linewidth": 0.6,
        # Ticks
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        # Legend & Lines
        "legend.fontsize": 7.0,
        "legend.frameon": False,
        "lines.linewidth": 0.8,
        # Vector Export Settings
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }
)

# Figure dimensions for a single 1/3-width panel
fig_width = 2.33  # 1/3 of standard 7.0-inch text width
fig_height = 2.3

"""
#path_sim='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/n30/orb5_res.h5'
#path_sim='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/n20_1e0/orb5_res.h5'

path_falcon='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/falcon_results/density_test_falcon/n20_EP/alfvenicity_full.npz'


path_sim='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/n20/orb5_res.h5'
#path_sim='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4_smooth_q/n20_1e0/orb5_res.h5'


path_falcon_slowsound='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/falcon_results/n20_slowsound/branches_with_freq_NTOR_20.npz'

#path_sim='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/SAW/NL_fast/reduced_rad/n20_optimized/orb5_res.h5'
def freq_heatmap_falcon(path_sim=path_sim, path_falcon=path_falcon, path_falcon_slowsound=path_falcon_slowsound, n=20, resolution_s=100,tmin=25000, tmax=50000, nsel_falcon=True, nsel_slowsound=False, nsel_simpl=False, nsel_saw_all=False, plot_dominant_freq=False):
    falcon_data = np.load(path_falcon)
    s_falcon = falcon_data['rho_pol']    
    omegas_falcon = falcon_data['omegas']
    alfvenicity = falcon_data['alfvenicity']

    phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path_sim)
    num_radial_points = len(phi_s)
    reduced_num_points = resolution_s
    selected_indices = np.linspace(0, num_radial_points - 1, reduced_num_points, dtype=int)
    selected_phi_s=phi_s[selected_indices]

    fft_matrix = []
    freqs_grid = None

    phi_data = (phi_sc, phi_t, phi_s, phi_theta)

    for i_s in selected_indices:
        freqs, fft_vals = omega_fft(path=path_sim, i_s=int(i_s), tmin=tmin, tmax=tmax, phi_data=phi_data)
        fft_vals=fft_vals#/max(fft_vals)
        # Save frequencies from the first successful run
        if freqs_grid is None:
            freqs_grid = freqs
            
        # Append the magnitude of the FFT (absolute value)
        fft_matrix.append(np.abs(fft_vals))

    # 3. Convert to 2D array 
    # Shape: (len(selected_indices), len(freqs))
    fft_matrix = np.array(fft_matrix)

    freqs_grid=freqs_grid*omega_renormalization(path_sim, convention='alfven')

    dominant_freq_indices = np.argmax(fft_matrix, axis=1)
    dominant_freqs = freqs_grid[dominant_freq_indices]


    
    fig, ax = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

    formatter = ScalarFormatter(useMathText=True)
    formatter.set_powerlimits((-3, 3))
    gca().yaxis.set_major_formatter(formatter)
    # X-axis: Frequencies, Y-axis: Radial Coordinate Indices
    # Note: transpose (fft_matrix.T) if you prefer Radial on X and Freq on Y
    extent = [selected_phi_s[0], selected_phi_s[-1], freqs_grid[0], freqs_grid[-1]]

    ax.imshow(
        fft_matrix.T, 
        origin='lower', 
        extent=extent, 
        aspect='auto', 
        interpolation='bilinear',
        cmap='twilight', # 'inferno' or 'magma' work great for FFT intensities
        rasterized=True
    )
    
    if plot_dominant_freq:
        ax.plot(selected_phi_s, dominant_freqs, color='red', linestyle='--', linewidth=1.5, label='Dominant Mode')
        scatter(selected_phi_s, dominant_freqs, color='red', s=12, zorder=5)

    # 5. Formatting
    ax.set_xlabel(r'$s=_\sqrt{\Psi_n}$')
    ax.set_ylabel(r'$\omega\cdot \omega_{A0}^{-1}$')
    ax.set_ylim(0,1)
    #ylim(0.5,0.6)
    #ylim(0.001,0.002)

    ax.set_xlim(0.1,0.6)
    #cbar = colorbar(im)
    #cbar.set_label('FFT Amplitude')
    #ax.rc('xtick')
    #ax.rc('ytick')

    
    if nsel_saw_all==True:
        SAW_all(path_sim,n=n)
    if nsel_falcon==True:
        ax.scatter(s_falcon, omegas_falcon, c=alfvenicity, cmap='Greys', s=0.2, alpha=0.7)
    if nsel_simpl==True:
        plot_SAW(path_sim,n_tor=n,nsel_BAE=True)
    if nsel_slowsound == True:
        falcon_data_slowsound = np.load(path_falcon_slowsound)
        s_falcon_slowsound = falcon_data_slowsound['rho_pol']    
        omegas0_falcon_slowsound = falcon_data_slowsound['arr_0']
        omegas1_falcon_slowsound = falcon_data_slowsound['arr_1']
        print(shape(omegas1_falcon_slowsound[:,1]))
        plot(s_falcon_slowsound,omegas0_falcon_slowsound[:,1], color='r')
        plot(s_falcon_slowsound,omegas1_falcon_slowsound[:,1], color='r')

    return selected_phi_s, dominant_freqs



selected_phi_s, dominant_freqs= freq_heatmap_falcon(tmin=5000, tmax=20000, plot_dominant_freq=True)
selected_phi_s, dominant_freqs= freq_heatmap_falcon(tmin=25000, tmax=35000, plot_dominant_freq=True)
selected_phi_s, dominant_freqs= freq_heatmap_falcon(tmin=35000, tmax=50000, plot_dominant_freq=True)
selected_phi_s, dominant_freqs= freq_heatmap_falcon(tmin=0, tmax=50000, plot_dominant_freq=True)

#savefig("/media/test-Samsung-SSD/roma/Work/Pictures/SAW/FFT_scan/SAW_FFT_falcon_n20_slowsound.pdf", dpi=300)
#savefig("/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/Varenna/SAW_FFT_falcon_n20_tex_wsimp.pdf", dpi=300)



"""
falcon_data = np.load(path_falcon)
# Inspect the keys to see what is inside
print(falcon_data.files)
s_falcon = falcon_data['rho_pol']    
omegas_falcon = falcon_data['omegas']
alfvenicity = falcon_data['alfvenicity']

phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
# 1. Setup your reduced radial index scan
# Let's say you have 20 total points, but want to scan a reduced set (e.g., 10 points)
num_radial_points = len(phi_s)  
reduced_num_points = 100
selected_indices = np.linspace(0, num_radial_points - 1, reduced_num_points, dtype=int)
selected_phi_s=phi_s[selected_indices]
# Alternatively, if you just want every 2nd point, you could use:
# selected_indices = range(0, num_radial_points, 2)

# 2. Collect FFT data across the radial scan
fft_matrix = []
freqs_grid = None

for i_s in selected_indices:
    freqs, fft_vals = omega_fft(path=path, i_s=int(i_s), tmin=15000, tmax=100000)
    fft_vals=fft_vals#/max(fft_vals)
    # Save frequencies from the first successful run
    if freqs_grid is None:
        freqs_grid = freqs
        
    # Append the magnitude of the FFT (absolute value)
    fft_matrix.append(np.abs(fft_vals))

# 3. Convert to 2D array 
# Shape: (len(selected_indices), len(freqs))
fft_matrix = np.array(fft_matrix)

#Transformation to Alfven units:
freqs_grid=freqs_grid*omega_renormalization(path, convention='alfven')
# 4. Plot the Heatmap
figure(figsize=(7, 6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
gca().yaxis.set_major_formatter(formatter)
# X-axis: Frequencies, Y-axis: Radial Coordinate Indices
# Note: transpose (fft_matrix.T) if you prefer Radial on X and Freq on Y
extent = [selected_phi_s[0], selected_phi_s[-1], freqs_grid[0], freqs_grid[-1]]

im = imshow(
    fft_matrix.T, 
    origin='lower', 
    extent=extent, 
    aspect='auto', 
    interpolation='bilinear',
    cmap='viridis', # 'inferno' or 'magma' work great for FFT intensities
    rasterized=True
)

# 5. Formatting
xlabel('s', fontsize=18)
ylabel(r'$\omega\cdot \omega_{A0}^{-1}$', fontsize=18)
ylim(0,1.2)
xlim(0.1,0.9)
#cbar = colorbar(im)
#cbar.set_label('FFT Amplitude')
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)

#plot_SAW(path,n_tor=15,nsel_BAE=True)
SAW_all(path,n=20)


#scatter(s_falcon, omegas_falcon, c=alfvenicity, cmap='gray', s=0.5, alpha=0.7)


#alfven_mask = alfvenicity > 0.5
# scatter(s_falcon[alfven_mask], omegas_falcon[alfven_mask], color='w', s=0.5, alpha=0.7)

tight_layout()

#for i in range(100):
    #plot(s_falcon, omegas_falcon, color='black', linewidth=0, alpha=0.8, marker='o', markersize=1)
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/SAW/AE_fft_wSAW_falcon_peak.pdf', dpi=300)
#savefig("/media/test-Samsung-SSD/roma/Work/Pictures/SAW/FFT_scan/SAW_FFT_falcon_n45.pdf", dpi=300)"""