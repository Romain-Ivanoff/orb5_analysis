"""
Uses numerical equilibrium in boozer coordinates to orbital frequencies.
The equilibrium data were obtained with Falcon, by postprocessing the dtt eqdsk file provided in the Falcon package. 
For demonstration purposes, the data is stored in `equilibriumBoozer.nc`
"""
import itertools
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import pyiof.dynamics.gyrocenter.dynamic_system as dynamic_system
import pyiof.units as pu
from pyiof.equilibrium.equilibrium import \
    make_equilibrium_from_normalized_dataset
from pyiof.io import get_numerical_equilibrium_data_from_nc


def get_omega(eq, mu, r_par, psi, theta, integration_options):
    """
    Calculate the frequency (omega) for a given equilibrium and parameters.

    Parameters:
        eq:  The equilibrium object representing the magnetic field configuration.
        mu: float
            The magnetic moment of the particle (normalized)
        r_par: float
            The rho_parallel the initial point (normalized)
        psi: float
            The toroidal flux coordinate of the initial point (normalized)
        theta: float
            The Boozer poloidal angle coordinate of the initial point.
        integration_options: dict
            A dictionary of options for the integrator, which should include:
                - atol: float
                    Absolute tolerance for the integrator.
                - rtol: float
                    Relative tolerance for the integrator.
                - max_period: float
                    Maximum period for the integration (normalized)

    Returns:
        float
            The calculated frequency (omega) based on the initial conditions and integration. (normalized)
    """
    ds = eq.make_dynamic_system(mu=mu)
    integr = ds.make_integrator(**integration_options)
    init_point = [r_par, psi, theta, 0.0]
    return integr.calculate_omega(init_point)


if __name__ == "__main__":
    CurrentPath = Path(__file__).parent.absolute()
    folder_path_3345='/media/test-Samsung-SSD/roma/Work/falcon/examples/dtt_full_power_3345/'
    folder_path='/media/test-Samsung-SSD/roma/Work/falcon/examples/dtt_full_power/'
    eq_file = folder_path_3345+"dtt.nc"
    #eq_file='/media/test-Samsung-SSD/roma/Work/falcon/examples/dtt_full_power_3345/DTT_NT.nc'

    normalized_dataset = get_numerical_equilibrium_data_from_nc(
        CurrentPath / eq_file
    )

    unit_norm = pu.Normalization(
        B_0_tesla=normalized_dataset.Baxis.item(),
        R_0_meters=normalized_dataset.raxis.item(),
        particle="deuteron",
    )


    eq = make_equilibrium_from_normalized_dataset(
        normalized_dataset, return_poloidal_models=True
    )
    #beforre was
    #mu = 5e-5
    #mu = 5.9e-5/5.96 #for DTT 3345 case it corresponds to 230keV for alpha ions
    mu = 5.9e-5*2.675/5.96 #for DTT case it corresponds to 230keV for D ions
    #mu = 4.5559830112385765e-06/5.16
    #rho_par = 5.4e-03

    #mu = 5.9e-5*2.675/5.96*377.2/230 #for DTT case it corresponds to 377keV for D ions


    integration_options = {"atol": 1e-12, "rtol": 1e-12, "max_period": 1e6}

    ds = eq.make_dynamic_system(mu=mu)
    integr = ds.make_integrator(**integration_options)

    orbits = []



    # Scanning in v_par:
    #from here
    """
    init_points = np.vstack(
        [
            [rho_par, psi, 0.00000000e00, 0.00000000e00]
            for psi in np.linspace(1e-5, eq.psi_w / 2, 50)
        ]
    )
    """
    # Added to have full span: Scanning in psi and rho_par (2500 point grid):
    
    """psi_values = np.linspace(eq.psi_w.item()/50, eq.psi_w.item()/1.5 , 100)
    rho_par_values = np.linspace(-0.006,-0.001, 100)
    """
    
    psi_values = np.linspace(eq.psi_w.item()/100, eq.psi_w.item()/3.5 , 50)
    rho_par_values = np.linspace(-0.012,-0.004, 100)
    """

    psi_values = np.linspace(eq.psi_w.item()/50, eq.psi_w.item()/1.5 , 100)
    rho_par_values = np.linspace(-0.006,-0.001, 100)
    """

    safe_points = []
    for psi, r_par in itertools.product(psi_values, rho_par_values):
        # Stricter filter: As psi gets closer to the edge, 
        # aggressively shrink the allowed positive and negative rho_par bounds
        edge_proximity = psi / eq.psi_w
        
        if edge_proximity > 0.85:
            # Allow smaller velocity bounds near the edge
            max_allowed_rho = 0.001 * (1.0 - edge_proximity) / 0.1
            if abs(r_par) > max_allowed_rho:
                continue
                
        safe_points.append([r_par, psi, 0.0, 0.0])

    init_points = np.vstack(safe_points)
    #print(init_points[1878])
    #to here
    """energy = dynamic_system.energy(ds, init_points.T)

    omegas = [get_omega(eq, mu, *init_point[:3], integration_options) for init_point in init_points]

    sorted_energy_omega_pairs = sorted(zip(energy, omegas))
    sorted_energy, sorted_omega_by_energy = zip(*sorted_energy_omega_pairs)

    q_kinetic = [o.toroidal / o.poloidal for o in sorted_omega_by_energy]

    fig, ax = plt.subplots()
    ax.plot(sorted_energy, q_kinetic)
    ax.set_xlabel("Energy")
    ax.set_ylabel("q kinetic")"""

    mu_norm = mu * pu.registry.E_norm / pu.registry.B_norm

    mu_kEV_per_Tesla = np.full(len(init_points), mu_norm.to('keV/T', unit_norm).magnitude)
    #from here
    """
    rho_par_norm = rho_par * pu.registry.R_norm
    rho_par_meters = np.full(len(init_points), rho_par_norm.to('m', unit_norm).magnitude)
    """
    #added for full space

    rho_par_raw = init_points[:, 0]
    rho_par_norm = rho_par_raw * pu.registry.R_norm
    rho_par_meters = rho_par_norm.to('m', unit_norm).magnitude
    
    #to here
    psi_norm =  init_points[:, 1] * pu.registry.B_norm * pu.registry.R_norm**2

    psi_Tesla_meters_sq = psi_norm.to('T*m**2', unit_norm).magnitude


    theta_boozer_rad = init_points[:, 2]


    init_points_dict = {
        "psi_Tesla_meters_sq": psi_Tesla_meters_sq.tolist(),
        "theta_boozer_rad": theta_boozer_rad.tolist(),
        "rho_par_meters": rho_par_meters.tolist(),
        "mu_kEV_per_Tesla": mu_kEV_per_Tesla.tolist(),
    }

    coordinate_description = {
        "psi_Tesla_meters_sq": "toroidal flux over 2 pi",
        "theta boozer rad": "Boozer poloidal angle",
        "rho_par_meters": "rho parallel in meters",
        "mu_kEV_per_Tesla": "magnetic moment  in keV/T",
    }


    json_data = {
        "init_points": init_points_dict,
        "coordinate_description": coordinate_description,
        "particle": "deuteron",
        "integration_options": integration_options,
        "equilibrium_file": eq_file,
        }



    import json

    with open("init_points.json", "w") as f:
        json.dump(json_data, f)




    plt.show()
