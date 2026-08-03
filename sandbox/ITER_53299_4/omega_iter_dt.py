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
from omega import omega_radial
from gamma import gamma_profile
ES_dt10_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt10_ntot7_s03_08/orb5_res.h5'
n40='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n40/orb5_res.h5'
n60='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n60/orb5_res.h5'
n80='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n80/orb5_res.h5'
n80_dt10='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n80_dt10/orb5_res.h5'
n100='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt10_ntot7_s03_08/orb5_res.h5'
n120='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n120/orb5_res.h5'
n140='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n160/orb5_res.h5'
n160='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n140/orb5_res.h5'
n180='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/toroidal_scan/n180/orb5_res.h5'
path_n=[n40,n60,n80,n100,n120,n140,n160,n180]
path_n_names=['n40','n60','n80','n100','n120','n140','n160','n180']

"""i=0
for path in path_n:
    profile,s=omega_radial(path=path,tmin=20000, tmax=200000, num_points=20)
    #s,profile=gamma_profile(path, tmin=20000, tmax=200000,n_boxes=4, min_pts_per_box=8,n_samples=32)
    #plot(s, profile, label=path_n_names[i])
    i+=1
legend()"""

profiles_list = []
s_grid =[]
# Your existing loop modified to collect data
for i, path in enumerate(path_n):
    profile, s = omega_radial(path=path, tmin=20000, tmax=200000, num_points=20)
    
    s_grid = s
        
    profiles_list.append(profile)

# 2. Convert collected list to a 2D NumPy array
# Shape will be (len(path_n), len(s)) -> Y-axis: Modes, X-axis: Radial position
omega_matrix = np.array(profiles_list)

# 3. Plot the 2D Heatmap
figure(figsize=(10, 6))

# extent defines the bounding box in data coordinates: [xmin, xmax, ymin, ymax]
# We use the min/max of 's' and the indices or actual values of your mode numbers
extent = [s_grid[0], s_grid[-1], 0, len(path_n) - 1]

im =imshow(
    omega_matrix, 
    origin='lower', 
    extent=extent, 
    aspect='auto', 
    cmap='viridis'
)

# 4. Labels and Formatting
xlabel('Radial Coordinate ($s$)')
ylabel('Toroidal Mode Index ($i$)')
title('2D Omega Profile Heatmap')

# Add a colorbar to show the magnitude of omega
cbar = colorbar(im)
cbar.set_label(r'$\Omega$ Profile Value')

# Optional: Set custom Y-ticks if you have specific mode names (like path_n_names)
yticks(range(len(path_n)), path_n_names)

tight_layout()
show()