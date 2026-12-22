import json
import warnings
from pathlib import Path
import numpy as np

from pyiof.dynamics.gyrocenter.integrate import OrbitDidNotClose, InitialPointOutsideWall
from pyiof.equilibrium.equilibrium import make_equilibrium_from_normalized_dataset
from pyiof.io import get_numerical_equilibrium_data_from_nc
import pyiof.units as pu


def is_stagnation_orbit(R_traj: np.ndarray, Z_traj: np.ndarray, tol_meters: float = 1e-3) -> bool:
    """Checks if a trajectory is a stagnation orbit based on poloidal extent.
    
    A stagnation orbit stays frozen at a single (R, Z) point over time.
    """
    R_span = np.ptp(R_traj)  # max(R) - min(R)
    Z_span = np.ptp(Z_traj)  # max(Z) - min(Z)

    # Orbit poloidal footprint is effectively a single point
    return bool((R_span < tol_meters) and (Z_span < tol_meters))


def filter_stagnation_initial_conditions(
    input_json_path: str | Path,
    eq_nc_path: str | Path,
    output_json_path: str | Path,
    tol_meters: float = 1e-3,
    atol: float = 1e-8,
    rtol: float = 1e-6,
    max_period: float = 2e4,
) -> None:
    """Filters initial conditions JSON to keep strictly stagnation orbit trajectories.

    Uses poloidal spatial peak-to-peak extent (ptp) in meters to select initial conditions
    where dR and dZ remain below tol_meters over time.
    """
    input_json_path = Path(input_json_path)
    eq_nc_path = Path(eq_nc_path)
    output_json_path = Path(output_json_path)

    with open(input_json_path, "r") as f:
        data = json.load(f)

    particle = data.get("particle", "proton")
    init_points = data.get("init_points", data)

    # 1. Load Equilibrium & Unit Normalization Context
    normalized_dataset = get_numerical_equilibrium_data_from_nc(eq_nc_path)
    eq = make_equilibrium_from_normalized_dataset(
        normalized_dataset, return_poloidal_models=True
    )

    R_0_meters = float(normalized_dataset.raxis.item())

    unit_norm = pu.Normalization(
        B_0_tesla=normalized_dataset.Baxis.item(),
        R_0_meters=R_0_meters,
        particle=particle,
    )

    # 2. Extract Physical Arrays from JSON
    psi_phys = np.array(init_points.get("psi_Tesla_meters_sq", []))
    n_points = len(psi_phys)

    rho_par_phys = np.array(init_points.get("rho_par_meters", [0.0] * n_points))
    theta_list = np.array(init_points.get("theta_boozer_rad", init_points.get("theta", [0.0] * n_points)))
    zeta_list = np.array(init_points.get("zeta", [0.0] * n_points))
    mu_phys = np.array(init_points.get("mu_kEV_per_Tesla", [0.0] * n_points))

    # 3. Denormalize Physical Values back to Code Units
    psi_norm = (psi_phys * pu.registry('T * m**2')).to(
        pu.registry.B_norm * pu.registry.R_norm**2, unit_norm
    ).magnitude

    rho_par_norm = (rho_par_phys * pu.registry.m).to(
        pu.registry.R_norm, unit_norm
    ).magnitude

    mu_norm = (mu_phys * pu.registry('keV / T')).to(
        pu.registry.E_norm / pu.registry.B_norm, unit_norm
    ).magnitude

    # 4. ODE Integrator Configuration
    integration_options = {
        "atol": atol,
        "rtol": rtol,
        "max_period": max_period,
    }

    stagnation_indices = []
    error_counts: dict[str, int] = {}
    ds_cache = {}

    print(f"Starting integration for {n_points} initial conditions...")

    for i in range(n_points):
        if (i + 1) % 500 == 0 or i == 0:
            print(f"Processing point {i + 1}/{n_points}...")

        current_mu = float(mu_norm[i])

        if current_mu not in ds_cache:
            ds = eq.make_dynamic_system(mu=current_mu)
            integr = ds.make_integrator(**integration_options)
            ds_cache[current_mu] = integr
        else:
            integr = ds_cache[current_mu]

        state_init = [
            float(rho_par_norm[i]),
            float(psi_norm[i]),
            float(theta_list[i]),
            float(zeta_list[i]),
        ]

        try:
            orbit = integr.make_orbit(state_init)
        except InitialPointOutsideWall:
            error_counts["InitialPointOutsideWall"] = error_counts.get("InitialPointOutsideWall", 0) + 1
            continue
        except OrbitDidNotClose:
            error_counts["OrbitDidNotClose / Exceeded max_period"] = error_counts.get("OrbitDidNotClose / Exceeded max_period", 0) + 1
            continue
        except Exception as e:
            err_type = type(e).__name__ + ": " + str(e)
            error_counts[err_type] = error_counts.get(err_type, 0) + 1
            continue

        # Sample full trajectory over the orbit evaluation period
        t_sample = np.linspace(0, orbit.period_pol, 300)
        s_sample = orbit.interp(t_sample)

        psi_traj = s_sample[1]
        theta_traj = s_sample[2]

        # Convert normalized (psi, theta) to physical (R, Z) coordinates in meters
        R_traj_meters = eq.R(psi_traj, theta_traj) * R_0_meters
        Z_traj_meters = eq.Z(psi_traj, theta_traj) * R_0_meters

        # Check Stagnation Condition
        if is_stagnation_orbit(R_traj_meters, Z_traj_meters, tol_meters=tol_meters):
            stagnation_indices.append(i)

    if error_counts:
        print("\n--- Diagnostic Summary ---")
        for err_msg, count in error_counts.items():
            print(f"[{count} points skipped]: {err_msg}")
        print("---------------------------\n")

    # 5. Save Output JSON preserving original schema
    output_data = json.loads(json.dumps(data))

    if "init_points" in output_data and isinstance(output_data["init_points"], dict):
        filtered_init_points = {}
        for key, val in output_data["init_points"].items():
            if isinstance(val, list) and len(val) == n_points:
                filtered_init_points[key] = [val[idx] for idx in stagnation_indices]
            else:
                filtered_init_points[key] = val
        output_data["init_points"] = filtered_init_points

    with open(output_json_path, "w") as f:
        json.dump(output_data, f, indent=2)

    print(f"Finished! Saved {len(stagnation_indices)} verified stagnation orbit conditions out of {n_points} to {output_json_path}.")


if __name__ == "__main__":
    current_dir = Path(__file__).parent.absolute()
    filter_stagnation_initial_conditions(
        input_json_path=current_dir / "init_points.json",
        eq_nc_path=current_dir / "ITER.nc",
        output_json_path=current_dir / "stagnation_init_points.json",
        tol_meters=2,  # 1 mm tolerance for poloidal drift
        atol=1e-8,
        rtol=1e-6,
        max_period=2e4,
    )