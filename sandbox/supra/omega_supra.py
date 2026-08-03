import os
import re
import sys
sys.path.append('/media/test-Samsung-SSD/roma/Work/orb5_analysis/scripts/')
from omega import *

n60_dt5_ntot6_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e6_ns512_dt5_full/orb5_res.h5'
n60_dt5_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e7_ns512_dt5_full/orb5_res.h5'
n60_dt20_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n60_smin03_smax09_ntot6e7_ns512_dt20/orb5_res.h5'


n100_dt10_ntot7_s04_08='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n100_smin04_smax08_ntot6e7_ns512_dt10/orb5_res.h5'
n100_dt10_ntot7_s03_09='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns512_dt10/orb5_res.h5'
n100_dt5_ntot7_s03_09_ns1024='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns1024_dt5/orb5_res.h5'
n100_dt5_ntot6_s03_09_ns512='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'
n100_dt5_ntot7_s03_09_ns512='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_ES/convergence_test/n100_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'



m200_n60_dt5_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'
m200_n60_dt5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'
m200_n60_dt2_5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt2_5/orb5_res.h5'
m200_n60_dt1_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt1/orb5_res.h5'
m200_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m200_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m200/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'


m400_n60_dt5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt5/orb5_res.h5'
m400_n60_dt2_5_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt2_5/orb5_res.h5'
m400_n60_dt1_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt1/orb5_res.h5'

m400_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m400_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m400/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'

m800_n60_dt05_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e6_ns512_dt05/orb5_res.h5'
m800_n60_dt05_ntot7='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e7_ns512_dt05/orb5_res.h5'
m800_n60_dt5_ntot6='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/supra/2761_case/4_species_EM/convergence_test/m800/n60_smin03_smax09_ntot6e6_ns512_dt5/orb5_res.h5'

ITER_ES_EP_adele='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/ITER/maxwellian-EP/T_prof/ES/nH01_dt20/orb5_res.h5'
ITER_EM_noEP='/media/test-Samsung-SSD/roma/Work/simulations/lin_ITG_EP/ITER/no-EP/EM_kinetic/dt20_4species/orb5_res.h5'

'''w_ITG_m800_EP=omega(n100_dt10_ntot7_s03_09, 0,1000,200000)

#w_ITG_m800_EP=omega(m200_n60_dt5_ntot6, 0,1000,200000)
w_ITG_m800_EP=omega(n60_dt20_ntot7_s03_09, 0,1000,200000)
w_ITG_m800_EP=omega(m800_n60_dt5_ntot6, 0,1000,200000)'''
w_ITG_m800_EP=omega(ITER_ES_EP_adele, 0,1000,100000)
w_ITG_m800_EP=omega(ITER_EM_noEP, 0,1000,100000)
print(w_ITG_m800_EP)
