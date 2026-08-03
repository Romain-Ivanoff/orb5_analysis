from h5py import *
from numpy import *
from numpy.matlib import *
from matplotlib.pyplot import *
from matplotlib.animation import FuncAnimation
from matplotlib.colors import LogNorm
from scipy.signal import find_peaks
import sys

n40='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/toroidal_scan/n40/orb5_res.h5'
n80='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/toroidal_scan/n80/orb5_res.h5'
n60_dt20_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e7_ns512_dt20/orb5_res.h5'


struct=File(n60_dt20_ntot7_s03_09,'r')
FT=array(struct["data/var2d/generic/phispecmn/data"])
m=array(struct["data/var2d/generic/phispecmn/coord2"])
pot3d=array(struct["data/var3d/generic/pot3d/data"])
n=array(struct["data/var2d/generic/phispecmn/coord1"])

struct.close()
print(np.shape(pot3d))
print(n)
