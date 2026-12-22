from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

import sys
sys.path.append('/media/test-Samsung-SSD/roma/ITG_from_Alexey/Scripts/')
#from Space_profiles import *

#path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_3/inputs/ogyropsi.ITER_53299_3_1.0.h5'
#path='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_3/inputs/ogyropsi.h5'
ES_dt10_ntot7_s03_08='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/noEP/ES_adele/convergence/n100_dt10_ntot7_s03_08/orb5_res.h5'

path_supra='/media/test-Samsung-SSD/roma/Work/simulations/supra/2761_case/4_species_ES/toroidal_scan/n80/orb5_res.h5'
path=ES_dt10_ntot7_s03_08
struct=File(path,'r')
'''nf=array(struct["/equil/profiles/fast/n_pic"])
ni=array(struct["/equil/profiles/D/n_pic"])
nb=array(struct["/equil/profiles/beryllium/n_pic"])
ne=array(struct["/equil/profiles/electrons/n_pic"])
nn=array(struct["/equil/profiles/neon/n_pic"])

Tf=array(struct["/equil/profiles/fast/t_pic"])
Ti=array(struct["/equil/profiles/hydrogen/t_pic"])
Tb=array(struct["/equil/profiles/beryllium/t_pic"])
Tn=array(struct["/equil/profiles/neon/t_pic"])
Te=array(struct["/equil/profiles/electrons/t_pic"])
s=array(struct["/equil/profiles/hydrogen/s_prof"]) 

Bc=array(struct["/equil/sc/B_c"]) 	
r_sc=array(struct["/equil/sc/r_c"])
z_sc=array(struct["/equil/sc/z_c"])
'''
s_q=array(struct["equil/profiles/generic/sgrid_eq"])
q=array(struct["equil/profiles/generic/q"])
ni=array(struct["/equil/profiles/D/n_pic"])
ti=array(struct["/equil/profiles/D/t_pic"])
s=array(struct["/equil/profiles/D/s_prof"]) 
rho=array(struct["/equil/profiles/D/rho_prof"]) 
R=array(struct["equil/scalars/generic/r0_mid"])
a=array(struct["equil/scalars/generic/a_mid"])
#p=array(struct["data/var1d/p"])
struct.close()
eta=gradient(ti)/ti*ni/gradient(ni)
RLt=np.gradient(ti, rho)*R/a
RLn=np.gradient(ni, rho)*R/a
eta2=RLt/RLn
fig,ax=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax.yaxis.set_major_formatter(formatter)

#ax.plot(s,eta, linewidth=1,marker='.')
ax.plot(rho,eta2, linewidth=1,marker='.', label=r'$\eta_D$')
ax.plot(rho,-RLn, linewidth=1,marker='.', label=r'$-R/L_n$')
ax.plot(rho,-RLt, linewidth=1,marker='.', label=r'$-R/L_T$')

#ax.plot(s,-gradient(ti)/ti)

ax.grid()
ax.legend(fontsize=14)

ax.set_ylabel(r"$\eta_i$", fontsize=18)
ax.set_xlabel(r"$r/a$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)
ax.set_ylim(0,12)
#ax.set_xlim(0.3,0.5)

fig.tight_layout()

"""fig1,ax1=subplots(figsize=(7,6))
formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax1.yaxis.set_major_formatter(formatter)

ax1.plot(s_q,q, linewidth=1)
#ax.plot(s,-gradient(ti)/ti)

ax1.grid()
ax1.legend(fontsize=16)

ax1.set_ylabel(r"q", fontsize=18)
ax1.set_xlabel(r"$s$", fontsize=18)
rc('xtick', labelsize=16)
rc('ytick', labelsize=16)

#ax1.set_xlim(0.3,0.7)
#ax1.set_ylim(0.9,1.5)
fig.tight_layout()
"""


# Set up your main plot
fig1, ax1 = plt.subplots(figsize=(7, 6))

formatter = ScalarFormatter(useMathText=True)
formatter.set_powerlimits((-3, 3))
ax1.yaxis.set_major_formatter(formatter)

# Main q-profile plot
ax1.plot(s_q, q, linewidth=1, label="q-profile")

ax1.grid(True)
ax1.set_ylabel(r"$q$", fontsize=18)
ax1.set_xlabel(r"$s$", fontsize=18)
plt.tick_params(axis="both", labelsize=16)

# -------------------------------------------------------------
# 1. CREATE INSET ZOOM AXES
# width & height: percentage of main plot area (e.g., 40% width, 35% height)
# loc: placement inside main plot ('upper right', 'center right', 'lower left', etc.)
# -------------------------------------------------------------
ax_inset = inset_axes(ax1, width="54.5%", height="20%", loc=6, borderpad=2)

# 2. Plot the same data inside the inset box
ax_inset.plot(s_q, q, linewidth=1.5, color="C0")

# 3. Define the zoom limits for the core region (Adjust these values!)
ax_inset.set_xlim(0, 0.6)  # e.g., core radial range
ax_inset.set_ylim(0.96, 1.04)  # tight y-limits to highlight oscillations
ax_inset.axhline(y=1.0, color="k", linestyle="-", linewidth=.5, label="q=1")

ax_inset.grid(True, linestyle=":", alpha=0.7)
ax_inset.tick_params(labelsize=11)  # slightly smaller ticks for the inset
ax_inset.set_xticks([])
ax_inset.set_yticks([1])
# 4. Draw connecting lines/rectangle between main plot and inset box
# loc1=2 and loc2=4 specify which corners of the box connect
mark_inset(ax1, ax_inset, loc1=2, loc2=4, fc="none", ec="r", linestyle="--")
# -------------------------------------------------------------

#ax1.legend(fontsize=16)
fig1.tight_layout()
#plt.show()
#savefig("/media/test-Samsung-SSD/roma/Work/Pictures/SAW/q_profile.pdf", dpi=300)
