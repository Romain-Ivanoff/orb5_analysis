import json
import sys
import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.ticker import ScalarFormatter
from scipy.interpolate import RegularGridInterpolator, griddata, interp1d
from scipy.spatial import Delaunay

# ==========================================
# CONSTANTS & DICTIONARIES
# ==========================================
ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"},
}


# ==========================================
# CORE COMPUTATIONAL FUNCTIONS
# ==========================================

def calculate_magnetic_diagnostic(
    data_path=None,
    regime="const_E",
    muB0=1,
    E0=2e6,
    species="D",
    mass_number=2,
    charge_number=1,
    P_phi_min=-3.0,
    P_phi_max=3.0,
    q_coeff_arr=[2.0],
    B0_adhoc=1.9,
    a_adhoc=0.3125,
    R0_adhoc=1.0,
):
    """Perform data loading, precomputations, and CoM boundary calculations."""
    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number

    e_charge = 1.602176634e-19
    m = m_num * 1.67262192e-27
    q = q_num * e_charge

    N = 500
    P_phi = np.linspace(P_phi_min, P_phi_max, N)

    # Branch 1: Ad-hoc calculation
    if data_path is None or data_path.lower() == "adhoc":
        r_grid = np.linspace(0, a_adhoc, N)
        rho_grid = r_grid / a_adhoc
        q_profile = np.zeros_like(r_grid)
        for idx, coeff in enumerate(q_coeff_arr):
            q_profile += coeff * (rho_grid**idx)

        integrand = (r_grid * B0_adhoc) / q_profile * (1 + a_adhoc / R0_adhoc / 3 * 2)
        psi_profile = np.zeros_like(r_grid)
        for i in range(1, len(r_grid)):
            psi_profile[i] = np.trapezoid(integrand[: i + 1], r_grid[: i + 1])

        psi_w = psi_profile[-1]
        eps = a_adhoc / R0_adhoc
        kappa_joules = (q**2 * psi_w**2) / (2 * m)

        if regime == "const_E":
            E_joules = E0 * e_charge
            term_center = kappa_joules / (E_joules * R0_adhoc**2)
            term_outer = kappa_joules / (E_joules * (R0_adhoc + a_adhoc) ** 2)
            term_inner = kappa_joules / (E_joules * (R0_adhoc - a_adhoc) ** 2)

            mu_center = 1.0 - term_center * P_phi**2
            mu_outer = (1.0 + eps) - term_outer * (P_phi + 1.0) ** 2
            mu_inner = (1.0 - eps) - term_inner * (P_phi + 1.0) ** 2

            P_phi_ban_0 = -psi_profile / psi_w
            mu_ban_0 = 1.0 - r_grid / R0_adhoc
            P_phi_ban_pi = P_phi_ban_0
            mu_ban_pi = 1.0 + r_grid / R0_adhoc

            return {
                "P_phi": P_phi,
                "mu_max": 0,
                "mu_min": 0,
                "mu_outer": mu_outer,
                "mu_inner": mu_inner,
                "mu_center": mu_center,
                "P_phi_ban_0": P_phi_ban_0,
                "mu_ban_0": mu_ban_0,
                "P_phi_ban_pi": P_phi_ban_pi,
                "mu_ban_pi": mu_ban_pi,
                "species": species,
                "regime": regime,
            }

        elif regime == "const_mu":
            muB0_joules = muB0 * e_charge
            term_center = kappa_joules / (muB0_joules * R0_adhoc**2)
            term_outer = kappa_joules / (muB0_joules * (R0_adhoc + a_adhoc) ** 2)
            term_inner = kappa_joules / (muB0_joules * (R0_adhoc - a_adhoc) ** 2)

            E_center = 1.0 + term_center * P_phi**2
            E_outer = 1.0 / (1.0 + eps) + term_outer * (P_phi + 1.0) ** 2
            E_inner = 1.0 / (1.0 - eps) + term_inner * (P_phi + 1.0) ** 2

            P_phi_ban_0 = -psi_profile / psi_w
            E_ban_0 = 1.0 / (1.0 + r_grid / R0_adhoc)
            P_phi_ban_pi = P_phi_ban_0
            E_ban_pi = 1.0 / (1.0 - r_grid / R0_adhoc)

            return {
                "P_phi": P_phi,
                "E_min": 0,
                "E_outer": E_outer,
                "E_inner": E_inner,
                "E_center": E_center,
                "P_phi_ban_0": P_phi_ban_0,
                "E_ban_0": E_ban_0,
                "P_phi_ban_pi": P_phi_ban_pi,
                "E_ban_pi": E_ban_pi,
                "species": species,
                "regime": regime,
            }

    # Branch 2: (.npz / .h5)
    if data_path.endswith(".npz"):
        data = np.load(data_path)
        B = np.sqrt(data["Bsq"])
        R = np.array(data["R"])
        Z = np.array(data["Z"])
        g11 = np.array(data["nabla_psi_sq"])
        psi = np.array(data["psi"])
        B0 = np.array(data["baxis"])
        R0 = np.array(data["raxis"])
        Z0 = np.array(data["zaxis"])
        theta = np.array(data["theta"])

        B_theta = np.sqrt(g11) / R
        B_phi = np.sqrt(B**2 - B_theta**2)
        psi_reshaped = abs(psi[:, np.newaxis]) * np.ones_like(R)
        psi_reshaped = psi_reshaped[::-1]

        theta0_dir = np.argmin(np.abs(theta - 0))
        thetapi_dir = np.argmin(np.abs(theta - np.pi))
        psi_ban_0 = psi_reshaped[:, theta0_dir]
        B_ban_0 = B[:, theta0_dir]
        psi_ban_pi = psi_reshaped[:, thetapi_dir]
        B_ban_pi = B[:, thetapi_dir]

    elif data_path.endswith(".h5"):
        with h5py.File(data_path, "r") as struct:
            B = np.array(struct["/data/var2d/B"])
            R = np.array(struct["/data/var2d/R"])
            Z = np.array(struct["/data/var2d/Z"])
            g11 = np.array(struct["/data/var2d/g11"])
            psi = np.array(struct["/data/var2d/psiRZ"])
            r_mesh = np.array(struct["/data/var1d/rmesh"])
            z_mesh = np.array(struct["/data/var1d/zmesh"])

        B_theta = np.sqrt(g11) / R
        B_phi = np.sqrt(B**2 - B_theta**2)
        B0, R0, Z0 = B[0, 0], R[0, 0], Z[0, 0]

        interp_psi = RegularGridInterpolator(
            (z_mesh, r_mesh), psi, method="linear", bounds_error=False, fill_value=None
        )
        target_points = np.column_stack((Z.flatten(), R.flatten()))
        psi_reshaped = interp_psi(target_points).reshape(B.shape)

        pi_pos = int(len(R[:, 0]) / 2)
        psi_ban_0 = psi_reshaped[0, :]
        B_ban_0 = B[0, :]
        psi_ban_pi = psi_reshaped[pi_pos, :]
        B_ban_pi = B[pi_pos, :]
    else:
        raise ValueError("Unsupported file format.")

    psi_w = np.max(np.abs(psi_reshaped))
    psi_norm = psi_reshaped / psi_w

    outer_x, outer_y = np.unravel_index(np.argmin(-R), R.shape)
    inner_x, inner_y = np.unravel_index(np.argmin(R), R.shape)
    diff_B = (B - B0) / np.std(B)
    diff_R = (R - R0) / np.std(R)
    diff_Z = (Z - Z0) / np.std(Z)
    center_x, center_y = np.unravel_index(
        np.argmin(diff_B**2 + diff_R**2 + diff_Z**2), B.shape
    )

    B0_over_B = B0 / B

    if regime == "const_E":
        E = E0 * e_charge
        kappa = (q**2) / (2 * m * E) * (psi_w**2) * B0
        mu_max, mu_min = np.zeros(N), np.zeros(N)
        mu_outer, mu_inner, mu_center = np.zeros(N), np.zeros(N), np.zeros(N)

        term_kappa = kappa * B / (R**2 * B_phi**2)
        for i in range(N):
            val = B0_over_B - term_kappa * (P_phi[i] + psi_norm) ** 2
            mu_max[i] = np.max(val)
            mu_min[i] = np.min(np.clip(val, 0, None))
            mu_outer[i], mu_inner[i], mu_center[i] = (
                val[outer_x, outer_y],
                val[inner_x, inner_y],
                val[center_x, center_y],
            )

        return {
            "P_phi": P_phi,
            "mu_max": mu_max,
            "mu_min": mu_min,
            "mu_outer": mu_outer,
            "mu_inner": mu_inner,
            "mu_center": mu_center,
            "P_phi_ban_0": -psi_ban_0 / psi_w,
            "mu_ban_0": B0 / B_ban_0,
            "P_phi_ban_pi": -psi_ban_pi / psi_w,
            "mu_ban_pi": B0 / B_ban_pi,
            "species": species,
            "regime": regime,
        }

    elif regime == "const_mu":
        muB0_joules = muB0 * e_charge
        eta = (q**2 * psi_w**2 / 2 / m / muB0_joules) * (B / R / B_phi) ** 2
        E_min, E_outer, E_inner, E_center = (
            np.zeros(N),
            np.zeros(N),
            np.zeros(N),
            np.zeros(N),
        )

        for i in range(N):
            val = B / B0 + (P_phi[i] + psi_reshaped / psi_w) ** 2 * eta
            E_min[i] = np.min(np.clip(val, 0, None))
            E_outer[i], E_inner[i], E_center[i] = (
                val[outer_x, outer_y],
                val[inner_x, inner_y],
                val[center_x, center_y],
            )

        return {
            "P_phi": P_phi,
            "E_min": E_min,
            "E_outer": E_outer,
            "E_inner": E_inner,
            "E_center": E_center,
            "P_phi_ban_0": -psi_ban_0 / psi_w,
            "E_ban_0": B_ban_0 / B0,
            "P_phi_ban_pi": -psi_ban_pi / psi_w,
            "E_ban_pi": B_ban_pi / B0,
            "species": species,
            "regime": regime,
        }


def convert_coordinates(
    init_path,
    npz_path,
    freq_path,
    regime="const_mu",
    species="D",
    mass_number=2,
    charge_number=1,
):
    """Convert raw simulation coordinates to P_phi, total energy, and extracted frequencies."""
    e_charge = 1.602176634e-19
    m_proton = 1.67262192e-27

    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number

    m = m_num * m_proton
    q = q_num * e_charge

    npz = np.load(npz_path)
    phi_edge = npz["phi_edge"].item()
    psi_t_grid = (npz["rhotor"] ** 2) * phi_edge
    psi_p_grid = npz["psi"][::-1]
    Bsq_2d = npz["Bsq"]
    theta_array = npz["theta"]
    B0 = npz["baxis"]
    psi_axis = npz["psi_axis"].item()
    psi_edge = npz["psi_edge"].item()

    psi_w = psi_edge - psi_axis
    idx_theta0 = np.argmin(np.abs(theta_array))
    B_theta0_grid = np.sqrt(Bsq_2d[:, idx_theta0])

    get_psi_p = interp1d(
        psi_t_grid, psi_p_grid, kind="cubic", fill_value="extrapolate"
    )
    get_Tmksa = interp1d(
        psi_t_grid, npz["T"], kind="cubic", fill_value="extrapolate"
    )
    get_B_local = interp1d(
        psi_t_grid, B_theta0_grid, kind="cubic", fill_value="extrapolate"
    )

    with open(init_path, "r") as f:
        init_data = json.load(f)

    points_dict = init_data.get("init_points", init_data)

    psi_t_inputs = np.array(points_dict["psi_Tesla_meters_sq"])
    rho_par_m = np.array(points_dict["rho_par_meters"])
    mu_keV_per_T = np.array(points_dict["mu_kEV_per_Tesla"])

    Tmksa_inputs = get_Tmksa(psi_t_inputs)
    psi_p_inputs = get_psi_p(psi_t_inputs)
    B_local = get_B_local(psi_t_inputs)

    P_phi = (psi_p_inputs + rho_par_m * Tmksa_inputs) / psi_w
    E_perp_keV = mu_keV_per_T * abs(B_local)
    E_par_J_init = (q * B_local * rho_par_m) ** 2 / (2 * m)
    E_par_keV = E_par_J_init / (e_charge * 1000.0)
    E_total_keV = E_perp_keV + E_par_keV
    E_total_norm = E_total_keV / mu_keV_per_T / B0

    MU_PARAM = mu_keV_per_T[0].item() * B0 * 1000

    with open(freq_path, "r") as f:
        freq_data = json.load(f)

    omega_pol = freq_data.get("omega_poloidal_kHz", init_data)
    omega_tor = freq_data.get("omega_toroidal_kHz", init_data)

    return {
        "P_phi": P_phi,
        "E_total_norm": E_total_norm,
        "omega_tor": omega_tor,
        "omega_pol": omega_pol,
        "MU_PARAM": MU_PARAM,
        "regime": regime,
        "species": species,
        "npz_path": npz_path,
    }


# ==========================================
# PLOTTING
# ==========================================
def plot_magnetic_diagnostic(
    data,
    muB0=1.0,
    E0=2e6,
    heatmap_data=None,
    p_list=None,
    n_tor=0,
    omega_mode_kHz=0.0,
    P_phi_min=-1.5,
    P_phi_max=0.5,
    xlim=None,
    ylim=None,
    save_plot=False,
):
    """Plot CoM boundaries, arbitrary heatmaps, and zero-resonance contours."""
    regime = data["regime"]
    P_phi = data["P_phi"]
    P_phi_ban_0 = data["P_phi_ban_0"]
    P_phi_ban_pi = data["P_phi_ban_pi"]
    species = data.get("species", "custom")

    def get_smart_string(val):
        if val >= 10**6:
            return f"{val/1e6:.1f}MeV"
        elif val >= 1e3:
            return f"{val/1e3:.1f}keV"
        else:
            return f"{val:.1f}eV"

    fig, ax = plt.subplots(figsize=(8, 6))
    
    # ==========================================
    # 1. OPTIONAL ARBITRARY HEATMAP LAYER
    # ==========================================
    if heatmap_data is not None:
        hx = np.asarray(heatmap_data.get("x"))
        hy = np.asarray(heatmap_data.get("y"))
        hz = np.asarray(heatmap_data.get("z"))
        cmap = heatmap_data.get("cmap", "seismic")
        hz = np.asarray(hz, dtype=float)
        max_val = np.nanmax(np.abs(hz))
        norm = Normalize(vmin=-max_val, vmax=max_val)

        formatter = ScalarFormatter(useMathText=True)
        formatter.set_powerlimits((-3, 3))
        ax.yaxis.set_major_formatter(formatter)

        if hz.ndim == 1:
            # 1D Scatter Points
            heatmap = ax.scatter(
                hx, hy, c=hz, cmap=cmap, s=15, edgecolors="none", norm=norm
            )
        else:
            # 2D Grid / Matrix (e.g., w3d[it, mu_pos, :, :])
            if hx.ndim == 1 and hy.ndim == 1:
                HX, HY = np.meshgrid(hx, hy)
            else:
                HX, HY = hx, hy

            heatmap = ax.pcolormesh(
                HX, HY, hz, shading="auto", cmap=cmap, norm=norm
            )

        if heatmap_data.get("colorbar", True):
            fig.colorbar(heatmap, ax=ax, label=heatmap_data.get("cbar_label", ""))

    # ==========================================
    # 2. OPTIONAL RESONANCES LAYER
    # ==========================================
    if p_list is not None and "omega_tor" in data and "omega_pol" in data:
        # Strictly use particle dataset coordinates matching omega_tor/omega_pol length
        arr_p_phi = np.array(data.get("P_phi_scatter", data.get("P_phi")))
        arr_e_norm = np.array(data["E_total_norm"])
        arr_tor = np.array(data["omega_tor"])
        arr_pol = np.array(data["omega_pol"])

        # Guard against size mismatch between P_phi and E_total_norm
        if len(arr_p_phi) != len(arr_e_norm):
            raise ValueError(
                f"Resonance calculation shape mismatch: P_phi array has size {len(arr_p_phi)} "
                f"while E_total_norm has size {len(arr_e_norm)}. "
                "Ensure computed_data['P_phi_scatter'] contains the particle P_phi array matching E_total_norm."
            )

        E_min_res, E_max_res = np.nanmin(arr_e_norm), np.nanmax(arr_e_norm)
        grid_p = np.linspace(P_phi_min, P_phi_max, 800)
        grid_e = np.linspace(E_min_res, E_max_res, 800)
        GP, GE = np.meshgrid(grid_p, grid_e)

        pts = np.column_stack((arr_p_phi, arr_e_norm))
        hull = Delaunay(pts)
        in_hull = (
            hull.find_simplex(np.column_stack((GP.ravel(), GE.ravel()))) >= 0
        )
        hull_mask = in_hull.reshape(GP.shape)

        G_tor = griddata(
            (arr_p_phi, arr_e_norm), arr_tor, (GP, GE), method="linear"
        )
        G_pol = griddata(
            (arr_p_phi, arr_e_norm), arr_pol, (GP, GE), method="linear"
        )

        G_tor[~hull_mask] = np.nan
        G_pol[~hull_mask] = np.nan

        colors = plt.cm.plasma(np.linspace(0, 1, len(p_list)))

        for i, p_val in enumerate(p_list):
            G_omega_p = n_tor * G_tor + p_val * G_pol - omega_mode_kHz
            ax.contour(
                GP,
                GE,
                G_omega_p,
                levels=[0],
                colors=[colors[i]],
                linewidths=1.2,
                zorder=10,
            )
            ax.plot(
                [], [], color=colors[i], linewidth=1.2, label=f"$p={p_val}$"
            )

    # ==========================================
    # 3. DIAGNOSTIC BOUNDARIES LAYER
    # ==========================================
    if regime == "const_E":
        mu_max, mu_min = data["mu_max"], data["mu_min"]
        mu_outer, mu_inner, mu_center = (
            data["mu_outer"],
            data["mu_inner"],
            data["mu_center"],
        )
        mu_ban_0, mu_ban_pi = data["mu_ban_0"], data["mu_ban_pi"]

        with np.errstate(invalid="ignore"):
            pos_mask_o, pos_mask_i, pos_mask_c = (
                mu_outer > 0,
                mu_inner > 0,
                mu_center > 0,
            )
            pos_mask = mu_max > 0
            pos_mask2 = mu_min > 0

        ax.plot(
            P_phi[pos_mask_o], mu_outer[pos_mask_o], label="Outer", linestyle="--"
        )
        ax.plot(
            P_phi[pos_mask_i], mu_inner[pos_mask_i], label="Inner", linestyle="--"
        )
        ax.plot(
            P_phi[pos_mask_c],
            mu_center[pos_mask_c],
            label="Center",
            linestyle="--",
        )

        if np.any(pos_mask) and len(mu_max) != 1:
            ax.plot(
                P_phi[pos_mask],
                mu_max[pos_mask],
                color="k",
                linestyle="-",
                label="CoM boundaries",
            )
        if np.any(pos_mask2) and len(mu_max) != 1:
            ax.plot(P_phi[pos_mask2], mu_min[pos_mask2], color="k", linestyle="-")

        mu_vert = np.linspace(
            np.nanmax(mu_inner[pos_mask_i]),
            np.nanmax(mu_outer[pos_mask_o]),
            100,
        )
        ax.plot(-np.ones(100), mu_vert, color="gray", label="Trapped region")
        ax.plot(P_phi_ban_0, mu_ban_0, color="gray")
        ax.plot(P_phi_ban_pi, mu_ban_pi, color="gray")

        ax.set_xlabel(r"$P_\phi/q\Psi_m$", fontsize=14)
        ax.set_ylabel(r"$\mu B_0/E$", fontsize=14)
        default_filename = f"CoM_E_{get_smart_string(E0)}_{species}.pdf"

    elif regime == "const_mu":
        E_min = data["E_min"]
        E_outer, E_inner, E_center = (
            data["E_outer"],
            data["E_inner"],
            data["E_center"],
        )
        E_ban_0, E_ban_pi = data["E_ban_0"], data["E_ban_pi"]

        with np.errstate(invalid="ignore"):
            pos_mask_o, pos_mask_i, pos_mask_c = (
                E_outer > 0,
                E_inner > 0,
                E_center > 0,
            )
            pos_mask2 = E_min > 0

        ax.plot(
            P_phi[pos_mask_o], E_outer[pos_mask_o], label="Outer", linestyle="--"
        )
        ax.plot(
            P_phi[pos_mask_i], E_inner[pos_mask_i], label="Inner", linestyle="--"
        )
        ax.plot(
            P_phi[pos_mask_c],
            E_center[pos_mask_c],
            label="Center",
            linestyle="--",
        )
        if np.any(pos_mask2) and len(E_min) != 1:
            ax.plot(P_phi[pos_mask2], E_min[pos_mask2], color="k", linestyle="-")

        E_vert = np.linspace(np.nanmin(E_ban_0), np.nanmax(E_ban_pi), 100)
        ax.plot(-np.ones(100), E_vert, color="gray", label="Trapped region")
        ax.plot(P_phi_ban_0, E_ban_0, color="gray")
        ax.plot(P_phi_ban_pi, E_ban_pi, color="gray")

        ax.set_xlabel(r"$P_\phi/q\Psi_m$", fontsize=14)
        ax.set_ylabel(r"$E/\mu B_0$", fontsize=14)
        default_filename = f"CoM_muB0_{get_smart_string(muB0)}_{species}.pdf"

    # Title & Formatting
    if regime == "const_mu":
        ax.set_title(rf"$\mu B_0$={muB0/1e3:.1f}keV")
    elif regime == "const_E":
        ax.set_title(rf"$E_0$={E0/1e3:.1f}keV")

    if xlim is not None:
        ax.set_xlim(xlim)
    else:
        ax.set_xlim(P_phi_min, P_phi_max)

    if ylim is not None:
        ax.set_ylim(ylim)
    elif heatmap_data is not None:
        ax.set_ylim(np.nanmin(heatmap_data["y"]), np.nanmax(heatmap_data["y"]))
    elif regime == "const_mu":
        ax.set_ylim(0.8 * np.nanmin(E_ban_0), 2.1 * np.nanmax(E_ban_pi))

    ax.legend(loc="upper right", framealpha=0.9)
    ax.tick_params(axis="both", labelsize=14)

    # Save logic
    if save_plot:
        out_filename = (
            save_plot if isinstance(save_plot, str) else default_filename
        )
        fig.canvas.draw()
        fig.savefig(
            out_filename,
            dpi=300,
            bbox_inches="tight",
            facecolor="white",
            transparent=False,
        )
        print(f"Plot saved successfully as: {out_filename}")

    plt.show()
    plt.close("all")

# ==========================================
# EXECUTION ENTRY POINT
# ==========================================
if __name__ == "__main__":
    npz_path = "/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/magnetic_geometry_data.npz"
    init_path = "/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/init_points.json"
    freq_path = "/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/frequencies.json"

    # 1. Convert simulation outputs
    data_dict = convert_coordinates(
        init_path=init_path,
        npz_path=npz_path,
        freq_path=freq_path,
        regime="const_mu",
        species="alpha",
    )

    # 2. Compute background magnetic diagnostic boundaries
    computed_data = calculate_magnetic_diagnostic(
        data_path=npz_path,
        regime=data_dict["regime"],
        muB0=data_dict["MU_PARAM"],
        species=data_dict["species"],
        P_phi_min=-1.5,
        P_phi_max=0.5,
    )

    # Combine extracted frequency arrays for the contour engine
    computed_data["omega_tor"] = data_dict["omega_tor"]
    computed_data["omega_pol"] = data_dict["omega_pol"]
    computed_data["E_total_norm"] = data_dict["E_total_norm"]

    # 3. Setup Heatmap Configuration
    my_heatmap = {
        "x": data_dict["P_phi"],
        "y": data_dict["E_total_norm"],
        "z": data_dict["omega_tor"],
        "cmap": "seismic",
        "colorbar": True,
        "cbar_label": r"$\omega_{\text{tor}}$ (kHz)",
    }

    # 4. Render and Save Output
    """plot_magnetic_diagnostic(
    data=computed_data,
    muB0=data_dict["MU_PARAM"],
    heatmap_data=None,  # Disabled
    p_list=None,  # Disabled
    xlim=(-1.2, 0.2),  # Custom X limits
    ylim=(0.9, 2.8),  # Custom Y limits
    save_plot="CoM_boundaries_only.pdf",
    )"""

    plot_magnetic_diagnostic(
    data=computed_data,
    muB0=data_dict["MU_PARAM"],
    heatmap_data=my_heatmap,
    p_list=[-25, -24, -23, -22, -21, -20],
    n_tor=20,
    omega_mode_kHz=0.55 * 165.34993136,
    xlim=(-1.1, 0.1),  # Zooms into specific P_phi range
    ylim=(1.0, 20),  # Zooms into specific Energy range
    save_plot="ITER_alpha_resonances_zoomed.png",
)