from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import sys
sys.path.append('/media/test-Samsung-SSD/roma/ITG_from_Alexey/Scripts/')
from Space_profiles import *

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



path_full='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/ITER/maxwellian-EP/T_prof/ES/nH01_dt20/orb5_res.h5'
#path_full='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/ITER/slowingdown-EP/test/EM_dt20_nH01/orb5_res.h5'
struct=File(path_full,'r')
nf=array(struct["/equil/profiles/fast/n_pic"])
ni=array(struct["/equil/profiles/hydrogen/n_pic"])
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

s_q=array(struct["equil/profiles/generic/sgrid_eq"])
q=array(struct["equil/profiles/generic/q"])

struct.close()
#__________________
#figure(figsize=(7,6))

norm=292.6
B_norm=0.3680
r_sc =r_sc/norm 
z_sc=z_sc/norm
#plot(r_sc, z_sc, linewidth=0.1)  # vessel outline in black

  # keep aspect ratio correct

t_index = -10   # choose time snapshot
#phi_snapshot = phi_sc[t_index,:, : ]

#plot(r_sc[:,0], z_sc[:,0], 'k', linewidth=1, label="Vessel boundary")
ax.plot(r_sc[:,-1], z_sc[:,-1], 'k', linewidth=1, label="Vessel boundary")

for i in range (9):    
    #print(i)
    idx=(-i)*20
    #print(idx)
    ax.plot(r_sc[:,idx], z_sc[:,idx], 'k', linewidth=0.5, label="Vessel boundary")
ax.plot(r_sc[:,-180], z_sc[:,-180], 'k', linewidth=1, label="Vessel boundary")
#plot(r_sc[-45,:], z_sc[-45,:], 'k', linewidth=1, label="Vessel boundary")

pcm = ax.pcolormesh(r_sc, z_sc, Bc/B_norm, cmap="viridis", shading="auto", rasterized=True)

#plot(r_sc[-1, :], z_sc[-1, :], 'k', linewidth=1.0)  # vessel outline
cbar=colorbar(pcm, label=r"$B$")
cbar.set_label(r"$B, T$")
xlabel(r"$R, m$")
ylabel(r"$z, m$")
axis("equal")

rc('xtick')
rc('ytick')
cbar.locator = MaxNLocator(nbins=5)        # fewer ticks
cbar.formatter = FormatStrFormatter('%.1f')  # fewer decimals
cbar.update_ticks()
ax.text(
        0.03,
        0.96,
        'a)',
        transform=ax.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/B_map_ITER.pdf')

#tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/maxwellian/eq_profiles/B_map_ITER.pdf', dpi=300)

#______________________
n_speak_i = 3.546110000000000000
T_speak_i = 7.846000000000000000e+03

n_speak_e = 4.258000000000000000
T_speak_e = 8.006000000000000000e+03

n_speak_b = 8.516000000000000000/100
T_speak_b = 7.846000000000000000e+03

n_speak_n = 3.286700000000000000/100
T_speak_n = 7.846000000000000000e+03

n_speak_f = 4.258000000000000000/100 
T_speak_f = 240.0000000000000000e+03

fig2, ax2 = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

ax2.plot(s, Te*T_speak_e/1000,linestyle='--', label=r'$T_e$')
ax2.plot(s, Ti*T_speak_i/1000,linestyle='--', label=r'$T_i$')

ax2.plot(s, Tn*T_speak_n/1000,linestyle='--', label=r'$T_n$')
ax2.plot(s, Tb*T_speak_b/1000,linestyle='--', label=r'$T_b$')
#ax2.plot(s, Tf*T_speak_f/1000/100,linestyle='--', label=r'$T_f\,/100$')
#ax2.plot(s, Tf*T_speak_f/100000,color='k', label=r'$T_f\,/100$')
ax3=ax2.twinx()
ax3.plot(s, ne*n_speak_e, label=r'$n_e$')
ax3.plot(s, ni*n_speak_i, label=r'$n_i$')
#ax3.plot(s, nf*n_speak_f, label=r'$n_f$')
ax3.plot(s, nn*n_speak_n, label=r'$n_n$')
ax3.plot(s, nb*n_speak_b, label=r'$n_b$')

ax2.set_xlabel(r"$s$")
ax2.set_ylabel(r"$T, keV$")
ax3.set_ylabel(r"$n, 10^{19}\, m^{-3}$")
ax2.set_ylim(0,8.9)
nmin=-n_speak_e*0.02
nmax=n_speak_e*1.1
ax3.set_ylim(nmin,nmax)
#ax2.grid()
ax2.legend(loc='lower left')
ax3.legend(loc='lower center')
rc('xtick')
rc('ytick')
ax2.text(
        0.03,
        0.96,
        'b)',
        transform=ax2.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig2.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/ITER-nT.pdf')

#fig2.tight_layout()
#savefig('/media/test-Samsung-SSD/roma/Work/orb5_analysis/Pictures/linear_ITG/ITER/maxwellian/eq_profiles/ITER-nT.pdf')

fig4, ax4 = subplots(figsize=(fig_width, fig_height), constrained_layout=True)

ax4.plot(s_q, q, label=r'$q$')
ax4.set_xlabel(r"$s$")
ax4.set_ylabel(r"$q$")
ax4.text(
        0.01,
        0.735,
        'a)',
        transform=ax2.transAxes,
        fontsize=8,
        va='top',
        ha='left',
        color='black'
    )
#fig4.savefig('/media/test-Samsung-SSD/roma/Work/Pictures/Latex_publication/ITER_q.pdf')
