import json
import h5py
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize
from matplotlib.ticker import ScalarFormatter
from scipy.interpolate import RegularGridInterpolator, interp1d, griddata
from scipy.spatial import Delaunay

# ==========================================
# CONSTANTS
# ==========================================
E_CHARGE = 1.602176634e-19
M_PROTON = 1.67262192e-27

ION_SPECIES = {
    "D": {"mass": 2, "charge": 1},
    "T": {"mass": 3, "charge": 1},
    "alpha": {"mass": 4, "charge": 2},
    "H": {"mass": 1, "charge": 1},
    "Ne": {"mass": 20, "charge": 10},
    "Be": {"mass": 9, "charge": 4},
}

def _get_species_constants(species):
    info = ION_SPECIES.get(species, {"mass": 2, "charge": 1})
    return info["mass"] * M_PROTON, info["charge"] * E_CHARGE


# ==========================================
# CALCULATION 
# ==========================================
def _load_geometry(data_path, N=500):
    
    if data_path.endswith(".npz"):
        data = np.load(data_path)
        B, R, Z = np.sqrt(data["Bsq"]), np.array(data["R"]), np.array(data["Z"])
        g11 = np.array(data["nabla_psi_sq"])
        psi = np.array(data["psi"])
        B_theta = np.sqrt(g11) / R
        B_phi = np.sqrt(B**2 - B_theta**2)
        psi_reshaped = abs(psi[:, np.newaxis]) * np.ones_like(R)
        psi_reshaped = psi_reshaped[::-1]

        t0 = np.argmin(np.abs(data["theta"]))
        tpi = np.argmin(np.abs(data["theta"] - np.pi))

        return {
            "type": "grid", "B": B, "R": R, "Z": Z, "B_phi": B_phi,
            "B0": np.array(data["baxis"]), "R0": np.array(data["raxis"]), "Z0": np.array(data["zaxis"]),
            "psi_reshaped": psi_reshaped,
            "psi_ban_0": psi_reshaped[:, t0], "B_ban_0": B[:, t0],
            "psi_ban_pi": psi_reshaped[:, tpi], "B_ban_pi": B[:, tpi],
        }

    raise ValueError("Unsupported format. Use .npz")


def _compute_boundaries(geom, regime, muB0, E0, species, P_phi):
    m, q = _get_species_constants(species)
    N = len(P_phi)

    # Grid processing
    B, R, Z, B_phi = geom["B"], geom["R"], geom["Z"], geom["B_phi"]
    B0, R0, Z0 = geom["B0"], geom["R0"], geom["Z0"]
    psi_reshaped = geom["psi_reshaped"]
    psi_w = np.max(np.abs(psi_reshaped))
    psi_norm = psi_reshaped / psi_w

    outer_x, outer_y = np.unravel_index(np.argmin(-R), R.shape)
    inner_x, inner_y = np.unravel_index(np.argmin(R), R.shape)
    diff = ((B - B0)/np.std(B))**2 + ((R - R0)/np.std(R))**2 + ((Z - Z0)/np.std(Z))**2
    center_x, center_y = np.unravel_index(np.argmin(diff), B.shape)

    if regime == "const_E":
        kappa = (q**2) / (2.0 * m * E0 * E_CHARGE) * (psi_w**2) * B0
        term_k = kappa * B / (R**2 * B_phi**2)
        mu_max, mu_min = np.zeros(N), np.zeros(N)
        mu_o, mu_i, mu_c = np.zeros(N), np.zeros(N), np.zeros(N)

        for i in range(N):
            val = (B0 / B) - term_k * (P_phi[i] + psi_norm)**2
            mu_max[i], mu_min[i] = np.max(val), np.min(np.clip(val, 0, None))
            mu_o[i], mu_i[i], mu_c[i] = val[outer_x, outer_y], val[inner_x, inner_y], val[center_x, center_y]

        return {
            "mu_max": mu_max, "mu_min": mu_min, "mu_outer": mu_o, "mu_inner": mu_i, "mu_center": mu_c,
            "P_phi_ban_0": -geom["psi_ban_0"] / psi_w, "mu_ban_0": B0 / geom["B_ban_0"],
            "P_phi_ban_pi": -geom["psi_ban_pi"] / psi_w, "mu_ban_pi": B0 / geom["B_ban_pi"],
        }
    else:
        eta = (q**2 * psi_w**2 / (2.0 * m * muB0 * E_CHARGE)) * (B / (R * B_phi))**2
        E_min, E_o, E_i, E_c = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)

        for i in range(N):
            val = (B / B0) + ((P_phi[i] + psi_norm)**2) * eta
            E_min[i] = np.min(np.clip(val, 0, None))
            E_o[i], E_i[i], E_c[i] = val[outer_x, outer_y], val[inner_x, inner_y], val[center_x, center_y]

        return {
            "E_min": E_min, "E_outer": E_o, "E_inner": E_i, "E_center": E_c,
            "P_phi_ban_0": -geom["psi_ban_0"] / psi_w, "E_ban_0": geom["B_ban_0"] / B0,
            "P_phi_ban_pi": -geom["psi_ban_pi"] / psi_w, "E_ban_pi": geom["B_ban_pi"] / B0,
        }


# ==========================================
# SINGLE FUNCTION FOR USERS
# ==========================================

def plot_com_diag(
    npz_path,
    init_path=None,
    freq_path=None,
    regime="const_mu",
    species="D",
    muB0=None,
    E0=None,
    p_list=None,
    n_tor=0,
    omega_mode_kHz=0.0,
    heatmap_data=None,
    P_phi_min=-1.5,
    P_phi_max=0.5,
    xlim=None,
    ylim=None,
    show_heatmap=True,
    save_plot=False,
):
    """Single entry-point to load data, run diagnostic math, and draw plots."""
    m, q = _get_species_constants(species)
    P_phi_grid = np.linspace(P_phi_min, P_phi_max, 500)

    # 1. Automatic Coordinate & Particle Conversion 
    # STRICTLY limited to the const_mu regime!
    particle_data = None
    if regime == "const_mu" and init_path and freq_path and npz_path:
        npz = np.load(npz_path)
        phi_edge = npz["phi_edge"].item()
        psi_t = (npz["rhotor"]**2) * phi_edge
        psi_p = npz["psi"][::-1]
        psi_w = npz["psi_edge"].item() - npz["psi_axis"].item()
        B0 = npz["baxis"]

        t0_idx = np.argmin(np.abs(npz["theta"]))
        B_t0 = np.sqrt(npz["Bsq"][:, t0_idx])

        f_psi_p = interp1d(psi_t, psi_p, fill_value="extrapolate")
        f_Tmksa = interp1d(psi_t, npz["T"], fill_value="extrapolate")
        f_B_local = interp1d(psi_t, B_t0, fill_value="extrapolate")

        with open(init_path, "r") as f:
            init_json = json.load(f).get("init_points", {})
        with open(freq_path, "r") as f:
            freq_json = json.load(f)

        psi_in = np.array(init_json["psi_Tesla_meters_sq"])
        rho_par = np.array(init_json["rho_par_meters"])
        mu_keV = np.array(init_json["mu_kEV_per_Tesla"])

        p_phi_particles = (f_psi_p(psi_in) + rho_par * f_Tmksa(psi_in)) / psi_w
        B_loc = f_B_local(psi_in)
        E_tot_keV = (mu_keV * abs(B_loc)) + (((q * B_loc * rho_par)**2 / (2.0 * m)) / (E_CHARGE * 1000.0))
        
        # Y-Axis calculation (E / mu B0) - Valid only for const_mu
        E_norm_particles = E_tot_keV / mu_keV / B0

        if muB0 is None:
            muB0 = mu_keV[0].item() * B0 * 1000.0

        particle_data = {
            "P_phi": p_phi_particles,
            "E_norm": E_norm_particles,
            "omega_tor": freq_json.get("omega_toroidal_kHz", []),
            "omega_pol": freq_json.get("omega_poloidal_kHz", []),
        }

    # Fallback default if muB0 wasn't extracted from files
    if muB0 is None:
        muB0 = 1000.0

    # 2. Geometry & Boundary Calculations
    geom = _load_geometry(npz_path)
    bounds = _compute_boundaries(geom, regime, muB0, E0, species, P_phi_grid)

    # 3. Create Plot Window
    fig, ax = plt.subplots(figsize=(7, 6))

    # Heatmap (Custom External Data OR Internal Particle Data)
    if show_heatmap:
        if heatmap_data is not None:
            # Render explicitly provided external heatmap (user's responsibility to match regime coords)
            hx, hy, hz = np.asarray(heatmap_data["x"]), np.asarray(heatmap_data["y"]), np.asarray(heatmap_data["z"], dtype=float)
            cmap = heatmap_data.get("cmap", "seismic")
            hz = np.asarray(hz, dtype=float)
            max_val = np.nanmax(np.abs(hz))
            norm = Normalize(vmin=-max_val, vmax=max_val)

            if hz.ndim == 1:
                im = ax.scatter(hx, hy, c=hz, cmap=cmap, s=15, norm=norm)
            else:
                HX, HY = np.meshgrid(hx, hy) if hx.ndim == 1 else (hx, hy)
                im = ax.pcolormesh(HX, HY, hz, shading="auto", cmap=cmap, norm=norm)

            if heatmap_data.get("colorbar", True):
                fig.colorbar(im, ax=ax, label=heatmap_data.get("cbar_label", ""))

        elif particle_data is not None:
            # Fallback to internal particle scatter plot (const_mu by the check above)
            particle_data["omega_tor"]=np.asarray(particle_data["omega_tor"], dtype=float)
            max_val = np.nanmax(np.abs(particle_data["omega_tor"]))
            norm = Normalize(vmin=-max_val, vmax=max_val)
            im = ax.scatter(particle_data["P_phi"], particle_data["E_norm"], c=particle_data["omega_tor"], cmap="seismic", s=15, norm=norm)
            fig.colorbar(im, ax=ax, label=r"$\omega_{\text{tor}}$ (kHz)")

    #  Resonance Lines ( const_mu by the particle_data check)
    if p_list is not None and particle_data is not None:
        pts = np.column_stack((particle_data["P_phi"], particle_data["E_norm"]))
        GP, GE = np.meshgrid(
            np.linspace(np.min(pts[:, 0]), np.max(pts[:, 0]), 300),
            np.linspace(np.min(pts[:, 1]), np.max(pts[:, 1]), 300)
        )
        hull = Delaunay(pts)
        mask = (hull.find_simplex(np.column_stack((GP.ravel(), GE.ravel()))) >= 0).reshape(GP.shape)

        G_tor = griddata(pts, particle_data["omega_tor"], (GP, GE), method="linear")
        G_pol = griddata(pts, particle_data["omega_pol"], (GP, GE), method="linear")
        G_tor[~mask], G_pol[~mask] = np.nan, np.nan

        colors = plt.cm.plasma(np.linspace(0, 1, len(p_list)))
        for idx, p_val in enumerate(p_list):
            G_res = n_tor * G_tor + p_val * G_pol - omega_mode_kHz
            ax.contour(GP, GE, G_res, levels=[0], colors=[colors[idx]], linewidths=1.2)
            ax.plot([], [], color=colors[idx], label=f"$p={p_val}$")

    # Diagnostic Boundaries
    if regime == "const_E":
        ax.plot(P_phi_grid[bounds["mu_outer"] > 0], bounds["mu_outer"][bounds["mu_outer"] > 0], "--", label="Outer")
        ax.plot(P_phi_grid[bounds["mu_inner"] > 0], bounds["mu_inner"][bounds["mu_inner"] > 0], "--", label="Inner")
        ax.plot(P_phi_grid[bounds["mu_center"] > 0], bounds["mu_center"][bounds["mu_center"] > 0], "--", label="Center")
        if np.any(bounds["mu_max"] > 0):
            ax.plot(P_phi_grid[bounds["mu_max"] > 0], bounds["mu_max"][bounds["mu_max"] > 0], "k-", label="CoM boundaries")
        ax.set_ylabel(r"$\mu B_0/E$", fontsize=14)
        ax.set_title(rf"$E_0$={E0/1e3:.1f}keV")
    elif regime == "const_mu":
        ax.plot(P_phi_grid[bounds["E_outer"] > 0], bounds["E_outer"][bounds["E_outer"] > 0], "--", label="Outer")
        ax.plot(P_phi_grid[bounds["E_inner"] > 0], bounds["E_inner"][bounds["E_inner"] > 0], "--", label="Inner")
        ax.plot(P_phi_grid[bounds["E_center"] > 0], bounds["E_center"][bounds["E_center"] > 0], "--", label="Center")
        if np.any(bounds["E_min"] > 0):
            ax.plot(P_phi_grid[bounds["E_min"] > 0], bounds["E_min"][bounds["E_min"] > 0], "k-")
        ax.set_ylabel(r"$E/\mu B_0$", fontsize=14)
        ax.set_title(rf"$\mu B_0$={muB0/1e3:.1f}keV")
    else:
        ValueError("Unsupported regime. Use const_mu or const_E")

    ax.plot(bounds["P_phi_ban_0"], bounds[f"{'mu' if regime == 'const_E' else 'E'}_ban_0"], color="gray", label="Trapped")
    ax.plot(bounds["P_phi_ban_pi"], bounds[f"{'mu' if regime == 'const_E' else 'E'}_ban_pi"], color="gray")

    ax.set_xlabel(r"$P_\phi/q\Psi_m$", fontsize=14)
    ax.set_xlim(xlim or (P_phi_min, P_phi_max))
    if ylim: ax.set_ylim(ylim)
    ax.legend(loc="upper right", framealpha=0.9)

    if save_plot:
        filename = save_plot if isinstance(save_plot, str) else "CoM_plot.pdf"
        fig.savefig(filename, dpi=300, bbox_inches="tight")

    return ax


# ==========================================
# USAGE EXAMPLE
# ==========================================
if __name__ == "__main__":
    plot_com_diag(
        npz_path="../examples/dtt_full_power/magnetic_geometry_data.npz",
        init_path="init_points.json",
        freq_path="frequencies.json",
        regime="const_mu",
        species="D",
        muB0=None,
        E0=None,
        p_list=[11, 10, 9, 8, -11],
        n_tor=11,
        omega_mode_kHz=0.0,
        heatmap_data=None,
        P_phi_min=-1.5,
        P_phi_max=0.5,
        xlim=(-1.25, 0.25),
        ylim=(0.5, 3),
        show_heatmap=True,
        save_plot=False
    )
    plt.legend()
    plt.show()

    plot_com_diag(
            npz_path="../examples/dtt_full_power/magnetic_geometry_data.npz",
            regime="const_mu",
            species="D",
            muB0=2.3e5,
            E0=None,
            P_phi_min=-1.5,
            P_phi_max=0.5,
            xlim=(-1.25, 0.25),
            ylim=(0.5, 3),
            show_heatmap=True,
            save_plot=False
        )
    plt.legend()
    plt.show()

    plot_com_diag(
            npz_path="../examples/dtt_full_power/magnetic_geometry_data.npz",
            init_path="/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/DTT_3345/trapped_init_points.json",
            freq_path='/media/test-Samsung-SSD/roma/Work/orb5_analysis/sandbox/DTT_3345/trapped_frequencies.json',
            regime="const_mu",
            species="D",
            muB0=None,
            E0=None,
            p_list=[-1/2,-1],
            n_tor=11,
            omega_mode_kHz=0.0,
            heatmap_data=None,
            P_phi_min=-1.5,
            P_phi_max=0.5,
            xlim=(-1.25, 0.25),
            ylim=(0.5, 3),
            show_heatmap=True,
            save_plot=False
        )
    plt.legend()
    plt.show()
 
