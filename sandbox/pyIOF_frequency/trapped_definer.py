import json
import warnings
from pathlib import Path
import numpy as np

from pyiof.dynamics.gyrocenter.integrate import OrbitDidNotClose, InitialPointOutsideWall
from pyiof.equilibrium.equilibrium import make_equilibrium_from_normalized_dataset
from pyiof.io import get_numerical_equilibrium_data_from_nc
import pyiof.units as pu


def filter_trapped_initial_conditions(
    input_json_path: str | Path,
    eq_nc_path: str | Path,
    output_json_path: str | Path,
    theta_threshold: float = 2 * np.pi,
    atol: float = 1e-8,
    rtol: float = 1e-6,
    max_period: float = 2e4,
) -> None:
    """Filters initial conditions JSON to keep only trapped trajectories.

    Uses realistic normalized orbit time bounds (max_period=2e4) and robust ODE
    tolerances to process orbits accurately without freezing.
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

    unit_norm = pu.Normalization(
        B_0_tesla=normalized_dataset.Baxis.item(),
        R_0_meters=normalized_dataset.raxis.item(),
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

    trapped_indices = []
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

        # Normalized state order: [rho_par, psi, theta, zeta]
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

        # Evaluate trajectory properties over one poloidal period
        t_sample = np.linspace(0, orbit.period_pol, 200)
        s_sample = orbit.interp(t_sample)
        
        rho_par_traj = s_sample[0]
        theta_traj = np.unwrap(s_sample[2])

        # 1. Check for parallel momentum sign change (bounce points)
        has_bounce = (np.min(rho_par_traj) * np.max(rho_par_traj)) <= 0

        # 2. Poloidal span with a safety margin (1.9 * pi instead of 2 * pi)
        theta_span = float(np.max(theta_traj) - np.min(theta_traj))
        is_angle_trapped = theta_span < (1.9 * np.pi)

        # Particle is trapped if it reverses parallel direction AND doesn't span full poloidal turn
        if has_bounce and is_angle_trapped:
            trapped_indices.append(i)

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
                filtered_init_points[key] = [val[idx] for idx in trapped_indices]
            else:
                filtered_init_points[key] = val
        output_data["init_points"] = filtered_init_points

    with open(output_json_path, "w") as f:
        json.dump(output_data, f, indent=2)

    print(f"Finished! Successfully identified and saved {len(trapped_indices)} trapped conditions out of {n_points} to {output_json_path}.")


if __name__ == "__main__":
    current_dir = Path(__file__).parent.absolute()
    filter_trapped_initial_conditions(
        input_json_path=current_dir / "init_points.json",
        eq_nc_path=current_dir / "ITER.nc",
        output_json_path=current_dir / "trapped_init_points.json",
        atol=1e-8,
        rtol=1e-6,
        max_period=1e5,
    )