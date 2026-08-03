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
path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/EM/Thomas_AE/orb5_res.h5'
#path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/inputs/results_new/orb5_res.h5'
#path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n100/orb5_res.h5'
path_falcon='/media/test-Samsung-SSD/roma/Work/simulations/falcon_results/ITER_53299_4/n20/alfvenicity_full.npz'
falcon_data = np.load(path_falcon)

# Inspect the keys to see what is inside
print(falcon_data.files)
s_falcon = falcon_data['rho_pol']       # This is your 's' coordinate
omegas_falcon = falcon_data['omegas']
alfvenicity = falcon_data['alfvenicity']

phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)
# 1. Setup your reduced radial index scan
# Let's say you have 20 total points, but want to scan a reduced set (e.g., 10 points)
num_radial_points = len(phi_s)  
reduced_num_points = 50
selected_indices = np.linspace(0, num_radial_points - 1, reduced_num_points, dtype=int)
selected_phi_s=phi_s[selected_indices]
# Alternatively, if you just want every 2nd point, you could use:
# selected_indices = range(0, num_radial_points, 2)

# 2. Collect FFT data across the radial scan
fft_matrix = []
freqs_grid = None

for i_s in selected_indices:
    freqs, fft_vals = omega_fft(path=path, i_s=int(i_s), tmin=20000, tmax=100000)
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
    cmap='viridis', # 'inferno' or 'magma' work great for FFT intensities
    rasterized=True
)

# 5. Formatting
xlabel('s', fontsize=18)
ylabel(r'$\omega\cdot \omega_{A0}^{-1}$', fontsize=18)
ylim(0.01,1.2)
xlim(0.1,0.9)
#cbar = colorbar(im)
#cbar.set_label('FFT Amplitude')
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)

#plot_SAW(path,n_tor=20,nsel_BAE=True)
#SAW_all(path,n=20)


scatter(s_falcon, omegas_falcon, c=alfvenicity, cmap='gray', s=0.5, alpha=0.7)
#alfven_mask = alfvenicity > 0.5
# scatter(s_falcon[alfven_mask], omegas_falcon[alfven_mask], color='w', s=0.5, alpha=0.7)

#SAW_all(path,n=2)
#plot_SAW(path,n_tor=3,nsel_BAE=False)
#print(np.shape(omegas_falcon))
tight_layout()

#for i in range(100):
    #plot(s_falcon, omegas_falcon, color='black', linewidth=0, alpha=0.8, marker='o', markersize=1)
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/SAW/AE_fft_wSAW_falcon_peak.pdf', dpi=300)