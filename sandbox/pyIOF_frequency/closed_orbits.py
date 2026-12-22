"""
Uses numerical equilibrium in boozer coordinates to calculate closed orbits and orbital frequencies.
The equilibrium data were obtained with Falcon, by postprocessing the dtt eqdsk file provided in the Falcon package. 
The equilibrium data used for demonstration is stored in `equilibriumBoozer.nc`
"""

import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from pyiof.dynamics.gyrocenter.integrate import OrbitDidNotClose
from pyiof.equilibrium.equilibrium import make_equilibrium_from_normalized_dataset
from pyiof.io import get_numerical_equilibrium_data_from_nc

if __name__ == "__main__":
    CurrentPath = Path(__file__).parent.absolute()
    normalized_dataset = get_numerical_equilibrium_data_from_nc(
        CurrentPath / "ITER.nc"
    )

    eq = make_equilibrium_from_normalized_dataset(
        normalized_dataset, return_poloidal_models=True
    )
    
    psi_i = np.linspace(1e-6, normalized_dataset.psi[-1].item(), 1000)

    fig, axs = plt.subplots(1, 3, figsize=(15, 6))
    axs[0].plot(psi_i, eq.I(psi_i), "blue")
    axs[0].plot(
        normalized_dataset["I_norm"].coords["psi"].values,
        normalized_dataset["I_norm"].values,
        "r+",
    )
    axs[0].set_title("I")

    axs[1].plot(psi_i, eq.g(psi_i), "blue")
    axs[1].plot(
        normalized_dataset["g_norm"].coords["psi"].values,
        normalized_dataset["g_norm"].values,
        "r+",
    )
    axs[1].set_title("g")

    axs[2].plot(psi_i, 1 / eq.iota(psi_i), "blue")
    axs[2].plot(
        normalized_dataset["q"].coords["psi"].values,
        normalized_dataset["q"].values,
        "r+",
    )
    axs[2].set_title("q")

    mu = 4.5e-5
    ds = eq.make_dynamic_system(mu=mu)
    integr = ds.make_integrator(atol=1e-12, rtol=1e-12, max_period=1e4)
    orbit = integr.make_orbit(
        [-2.49999830e-05, 1.69927509e-02, 0.00000000e00, 0.00000000e00]
    )

    orbits = []
    orbit = integr.make_orbit(
            [0.00321739 ,0.00732009 ,0.       ,  0.        ]
        )
    orbits.append(orbit)
    orbit = integr.make_orbit(
                [0.00495652 ,0.01342008 ,0. ,        0.        ]
            )
    orbits.append(orbit)
    orbit = integr.make_orbit(
                [0.00332609 ,0.00610009 ,0.         ,0.        ]
            )
    
    orbits.append(orbit)
    orbit = integr.make_orbit(
                    [0.00680435 ,0.03172004 ,0.         ,0.        ]
                )
        
    orbits.append(orbit)
    psi=0
    #for psi in np.linspace(1e-5, eq.psi_w.item()*0.9, 4):
    for rho_par_values in np.linspace(0.0005, 0.008, 0):
        try:
            orbit = integr.make_orbit([rho_par_values, psi, 0.0000000e00, 0.00000000e00])
        
            orbits.append(orbit)
        except OrbitDidNotClose:
            warnings.warn(f"Orbit did not close for psi={psi}")
            pass
    
    fig, ax = plt.subplots()
    for orbit in orbits:
        _, psi_end, theta_end, *_ = orbit.end_point
        t, psi_start, theta_start, *_ = orbit.init_point
        #print(psi_end-psi_start)
        #  x_end, y_end = pol2cart(psi_end, theta_end)
        #  x_start, y_start = pol2cart(psi_start, theta_start)

        R_end, Z_end = eq.R(psi_end, theta_end), eq.Z(psi_end, theta_end)
        R_start, Z_start = eq.R(psi_start, theta_start), eq.Z(psi_start, theta_start)

        ax.plot(R_end, Z_end, "bo")
        ax.plot(R_start, Z_start, "go")

        t_interp = np.linspace(0, orbit.period_pol, 1000)
        s_interp = orbit.interp(t_interp)

        R, Z = eq.R(s_interp[1], s_interp[2]), eq.Z(s_interp[1], s_interp[2])

        ax.plot(R, Z, "r")
    ax.set_aspect("equal")
    
    r_lcfs, z_lcfs = eq.R(eq.psi_w, np.linspace(0, 2 * np.pi, 1000)), eq.Z(
        eq.psi_w, np.linspace(0, 2 * np.pi, 1000)
    )
    ax.plot(r_lcfs, z_lcfs, "k--", label="LCFS")
    #fig.savefig('poloidal_stagnation.pdf')
    fig, ax = plt.subplots()
    sorted_by_energy = sorted(orbits, key=lambda x: x.energy)

    ax.plot(
        [o.energy for o in sorted_by_energy],
        [o.omega.toroidal / o.omega.poloidal for o in sorted_by_energy],
    )
    ax.set_xlabel("Energy")
    ax.set_ylabel("q kinetic")

    plt.show()
