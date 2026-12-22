from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import sys

import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from potential_space import *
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
# Final physical size in journal
fig_width = 3.35   # inches ≈ 85 mm
fig_height = 2.8

fig, ax = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

path_TH00='ITER/Relevant/TH00-dt50/orb5_res.h5'
path_TH100_nH01='ITER/Relevant/nH10/TH100-dt50/orb5_res.h5'
path_TH00='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_101006/no-EP/ES_adiabatic/dt50_2species/orb5_res.h5'
path=path_TH00
r_sc, z_sc=shape_extraction(path)
phi_sc, phi_t,phi_s,phi_theta=phi_extraction(path)

struct=File(path,'r')
	
r_sc_0=array(struct["/equil/sc/r_c"])
z_sc_0=array(struct["/equil/sc/z_c"])
struct.close()


norm=292.6
r_sc =r_sc/norm 
z_sc=z_sc/norm

r_sc_0 =r_sc_0/norm 
z_sc_0=z_sc_0/norm
#plot(r_sc, z_sc, linewidth=0.1)  # vessel outline in black

  # keep aspect ratio correct

t_index = 30   # choose time snapshot
phi_snapshot = phi_sc[t_index,:, : ]
phi_snapshot=phi_snapshot/max(phi_snapshot)
def old_pot_plot():
  figure(figsize=(7,6))
  plot(r_sc[:,0], z_sc[:,0], 'k', linewidth=1, label="Vessel boundary")
  plot(r_sc[:,-1], z_sc[:,-1], 'k', linewidth=1, label="Vessel boundary")
  plot(r_sc_0[:,-1], z_sc_0[:,-1], 'k', linewidth=1, label="Vessel boundary")

  pcm = pcolormesh(r_sc, z_sc, phi_snapshot, cmap="seismic", shading="auto")

  #plot(r_sc[-1, :], z_sc[-1, :], 'k', linewidth=1.0)  # vessel outline
  cbar=colorbar(pcm, label=r"$\phi$")
  cbar.set_label(r"$\phi$", fontsize=16)
  xlabel("R, m", fontsize=18)
  ylabel("z, m", fontsize=18)
  axis("equal")
  xlim(7,7.5)
  ylim(4,5)
  rc('xtick', labelsize=16)
  rc('ytick', labelsize=16)
  tight_layout()
  #savefig('../ITER/Pictures/ITER-phi-space.pdf')
  #savefig('../ITER/Pictures/ITER-phi-space.png')
  return 0
def plot_q():
  s,q=q_extraction(path)
  fig,ax1=subplots(figsize=(7,6))

  ax1.plot(s,q, label=r'q')
  ax1.set_xlabel("s", fontsize=18)
  ax1.set_ylabel("q", fontsize=18)
  ax1.grid()
  rc('xtick', labelsize=16)
  rc('ytick', labelsize=16)
  #savefig('../ITER/Pictures/ITER-q.pdf')
  return 0

import matplotlib.pyplot as plt
from matplotlib import rc

# 1. Initialize figure and main axes using the object-oriented approach
#fig, ax = plt.subplots(figsize=(7, 6))
ds = 2
# Plot on the main axes
ax.plot(r_sc[:,0], z_sc[:,0], 'k', linewidth=1, label="Vessel boundary")
ax.plot(r_sc[:,-1], z_sc[:,-1], 'k', linewidth=1, label="Vessel boundary")
ax.plot(r_sc_0[:,-1], z_sc_0[:,-1], 'k', linewidth=1, label="Vessel boundary")

pcm = ax.pcolormesh(r_sc[::ds, ::ds], z_sc[::ds, ::ds], phi_snapshot[::ds, ::ds], cmap="RdYlBu", shading="gouraud", rasterized=True)
# Format main axes
cbar = fig.colorbar(pcm, ax=ax)
cbar.set_label(r"$\phi$")
ax.set_xlabel(r"$R, m$")
ax.set_ylabel(r"$z, m$")
ax.axis("equal")

rc('xtick')
rc('ytick')
cbar.locator = MaxNLocator(nbins=5)        # fewer ticks
cbar.formatter = FormatStrFormatter('%.1f')  # fewer decimals
cbar.update_ticks()
# ---------------------------------------------------------
# 2. Add the zoomed Inset Plot
# ---------------------------------------------------------
# Define position of the inset: [x0, y0, width, height]
# These are fractions from 0 to 1 relative to the main plot area. 
# You may need to tweak these numbers so the box doesn't cover your main data.
axins = ax.inset_axes([0.6, 0.05, 0.35, 0.35]) 

# Re-plot the exact same data onto the inset axes
axins.plot(r_sc[:,0], z_sc[:,0], 'k', linewidth=1)
axins.plot(r_sc[:,-1], z_sc[:,-1], 'k', linewidth=1)
axins.plot(r_sc_0[:,-1], z_sc_0[:,-1], 'k', linewidth=1)
axins.pcolormesh(r_sc, z_sc, phi_snapshot, cmap="RdYlBu", shading="gouraud", rasterized=True)

# Set the limits for the zoomed-in area
axins.set_xlim(6.9, 7.20)
axins.set_ylim(3.75, 4.10)

# Optional: Hide the tick labels on the small plot for a cleaner look
axins.set_xticklabels([])
axins.set_yticklabels([])

# Draw a box on the main plot to indicate the zoomed region and connect it
ax.indicate_inset_zoom(axins, edgecolor="black")
ax.text(
        0.03,
        0.96,
        'b)',
        transform=ax.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/ITER-phi-space-zoom.pdf')

# ---------------------------------------------------------

#tight_layout()
#show()
#savefig('/media/test-Samsung-SSD/roma/Work/Pictures/linear_ITG/ITER/maxwellian/potential/ITER-phi-space-zoom.pdf', dpi=300)
