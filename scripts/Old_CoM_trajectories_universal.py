import sys
import numpy as np
import matplotlib.pyplot as plt
import h5py
from scipy.interpolate import RegularGridInterpolator
from matplotlib.ticker import ScalarFormatter
from matplotlib.colors import TwoSlopeNorm
from matplotlib.colors import Normalize, TwoSlopeNorm

ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"}
}

def calculate_magnetic_diagnostic(data_path=None, regime='const_E', muB0=1, E0=2e6, 
                                  species="D", mass_number=2, charge_number=1, 
                                  P_phi_min=-3.0, P_phi_max=3.0, 
                                  q_coeff_arr=[2.0], B0_adhoc=1.9, a_adhoc=0.3125, R0_adhoc=1.0):
    """
    Perform all data loading, precomputations, tracking loops, and boundary calculations.
    Automatically handles ORB5 .npz files, .h5 files, and 'adhoc' case with input parameters.
    
    Inputs:
    data_path: str or None
        Path to magnetic geometry file. If None or 'adhoc', uses analytical formulas.
    regime: str
        'const_E' or 'const_mu'
    muB0: float
        Value of mu*B0 in eV (used if regime=='const_mu')
    E0: float
        Value of E0 in eV (used if regime=='const_E')
    species: str
        Name of the species from ION_SPECIES list. Falls back to mass_number/charge_number if custom.
    P_phi_min, P_phi_max: float
        Values of min and max normalized P_phi bounds for the analytical scan.
    q_coeff_arr: list or np.ndarray
        Polynomial coefficients for the safety factor profile q(rho) where rho = r/a.
        Ordered from lowest degree to highest degree (e.g., [q0, q1, q2] -> q0 + q1*rho + q2*rho^2).
    B0_adhoc, a_adhoc, R0_adhoc: float
        Geometric constraints explicitly utilized when data_path is None.
    """

    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number

    # Fundamental constants
    e_charge = 1.602176634e-19
    m = m_num * 1.67262192e-27
    q = q_num * e_charge
    
    N = 500
    P_phi = np.linspace(P_phi_min, P_phi_max, N)

    # ==========================================
    # BRANCH 1: adhoc CALCULATION
    # ==========================================
    if data_path is None or data_path.lower() == 'adhoc':
        print("Running in adhoc mode: Integrating custom q-profile.")
        
        # 1. Build radial mesh and integrate q-profile to build Psi(r)
        r_grid = np.linspace(0, a_adhoc, N)
        rho_grid = r_grid / a_adhoc
        q_profile = np.zeros_like(r_grid)
        for idx, coeff in enumerate(q_coeff_arr):
            q_profile += coeff * (rho_grid ** idx)
            
        integrand = (r_grid * B0_adhoc) / q_profile*(1+a_adhoc/R0_adhoc/3*2)
        psi_profile = np.zeros_like(r_grid)
        for i in range(1, len(r_grid)):
            psi_profile[i] = np.trapezoid(integrand[:i+1], r_grid[:i+1])
            
        psi_w = psi_profile[-1]
        eps = a_adhoc / R0_adhoc
        kappa_joules = (q**2 * psi_w**2) / (2 * m)
        
        # 2. Track Diagnostics across Regimes
        if regime == 'const_E':
            E_joules = E0 * e_charge 
            
            term_center = kappa_joules / (E_joules * R0_adhoc**2)
            term_outer = kappa_joules / (E_joules * (R0_adhoc + a_adhoc)**2)
            term_inner = kappa_joules / (E_joules * (R0_adhoc - a_adhoc)**2)
            
            mu_center = 1.0 - term_center * P_phi**2
            mu_outer = (1.0 + eps) - term_outer * (P_phi + 1.0)**2
            mu_inner = (1.0 - eps) - term_inner * (P_phi + 1.0)**2
            
             
            
            # Dynamic trapped boundaries from integration profile
            P_phi_ban_0 = -psi_profile / psi_w
            mu_ban_0 = 1.0 - r_grid / R0_adhoc
            P_phi_ban_pi = P_phi_ban_0
            mu_ban_pi = 1.0 + r_grid / R0_adhoc
            
            mu_max=0
            mu_min=0
        
            return {
                "P_phi": P_phi, "mu_max": mu_max, "mu_min": mu_min,
                "mu_outer": mu_outer, "mu_inner": mu_inner, "mu_center": mu_center,
                "P_phi_ban_0": P_phi_ban_0, "mu_ban_0": mu_ban_0,
                "P_phi_ban_pi": P_phi_ban_pi, "mu_ban_pi": mu_ban_pi,
                "species": species, "regime": regime
            }
            
        elif regime == 'const_mu':
            muB0_joules = muB0 * e_charge
            
            term_center = kappa_joules / (muB0_joules * R0_adhoc**2)
            term_outer = kappa_joules / (muB0_joules * (R0_adhoc + a_adhoc)**2)
            term_inner = kappa_joules / (muB0_joules * (R0_adhoc - a_adhoc)**2)
            
            E_center = 1.0 + term_center * P_phi**2
            E_outer = 1.0 / (1.0 + eps) + term_outer * (P_phi + 1.0)**2
            E_inner = 1.0 / (1.0 - eps) + term_inner * (P_phi + 1.0)**2
            
    
            E_min=0
            # Dynamic trapped boundaries from integration profile
            P_phi_ban_0 = -psi_profile / psi_w
            E_ban_0 = 1.0 / (1.0 + r_grid / R0_adhoc)
            P_phi_ban_pi = P_phi_ban_0
            E_ban_pi = 1.0 / (1.0 - r_grid / R0_adhoc)

            return {
                "P_phi": P_phi, "E_min": E_min,
                "E_outer": E_outer, "E_inner": E_inner, "E_center": E_center,
                "P_phi_ban_0": P_phi_ban_0, "E_ban_0": E_ban_0,
                "P_phi_ban_pi": P_phi_ban_pi, "E_ban_pi": E_ban_pi,
                "species": species, "regime": regime
            }

    # ==========================================
    # BRANCH 2: NUMERICAL (.NPZ or .H5) LOADING
    # ==========================================
    print(f"Running in NUMERICAL mode: Loading {data_path}")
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
        with h5py.File(data_path, 'r') as struct:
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

        interp_psi = RegularGridInterpolator((z_mesh, r_mesh), psi, method='linear', bounds_error=False, fill_value=None)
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
    center_x, center_y = np.unravel_index(np.argmin(diff_B**2 + diff_R**2 + diff_Z**2), B.shape)

    B0_over_B = B0 / B

    if regime == 'const_E':
        E = E0 * e_charge
        kappa = (q**2) / (2 * m * E) * (psi_w**2) * B0
        mu_max, mu_min = np.zeros(N), np.zeros(N)
        mu_outer, mu_inner, mu_center = np.zeros(N), np.zeros(N), np.zeros(N)

        term_kappa = kappa * B / (R**2 * B_phi**2)
        for i in range(N):
            val = B0_over_B - term_kappa * (P_phi[i] + psi_norm)**2
            mu_max[i] = np.max(val)
            mu_min[i] = np.min(np.clip(val, 0, None))
            mu_outer[i], mu_inner[i], mu_center[i] = val[outer_x, outer_y], val[inner_x, inner_y], val[center_x, center_y]
            
        return {
            "P_phi": P_phi, "mu_max": mu_max, "mu_min": mu_min,
            "mu_outer": mu_outer, "mu_inner": mu_inner, "mu_center": mu_center,
            "P_phi_ban_0": -psi_ban_0 / psi_w, "mu_ban_0": B0 / B_ban_0,
            "P_phi_ban_pi": -psi_ban_pi / psi_w, "mu_ban_pi": B0 / B_ban_pi,
            "species": species, "regime": regime
        }
    
    elif regime == 'const_mu':
        muB0_joules = muB0 * e_charge
        eta = (q**2 * psi_w**2 / 2 / m / muB0_joules) * (B / R / B_phi)**2
        E_min, E_outer, E_inner, E_center = np.zeros(N), np.zeros(N), np.zeros(N), np.zeros(N)

        for i in range(N):
            val = B / B0 + (P_phi[i] + psi_reshaped / psi_w)**2 * eta
            E_min[i] = np.min(np.clip(val, 0, None))
            E_outer[i], E_inner[i], E_center[i] = val[outer_x, outer_y], val[inner_x, inner_y], val[center_x, center_y]
        
        return {
            "P_phi": P_phi, "E_min": E_min,
            "E_outer": E_outer, "E_inner": E_inner, "E_center": E_center,
            "P_phi_ban_0": -psi_ban_0 / psi_w, "E_ban_0": B_ban_0 / B0,
            "P_phi_ban_pi": -psi_ban_pi / psi_w, "E_ban_pi": B_ban_pi / B0,
            "species": species, "regime": regime
        }



def plot_magnetic_diagnostic(data, muB0=1.0, E0=2e6, heatmap_data=None, contour_data=None, save_plot=True):
    """
    Render and save diagnostic graphics for the Constants of Motion (CoM) space.
    Supports optional base layer heatmaps (pcolormesh) underneath boundary curves.
    """
    regime = data["regime"]
    P_phi = data["P_phi"]
    P_phi_ban_0 = data["P_phi_ban_0"]
    P_phi_ban_pi = data["P_phi_ban_pi"]
    species = data.get("species", "custom")

    # Helper inline function to parse clean string values for filenames
    def get_smart_string(val):
        if val >= 10**6:
            return f"{val/1e6:.1f}MeV"
        elif val >= 1e3:
            return f"{val/1e3:.1f}keV"
        else:
            return f"{val:.1f}eV"
        
    # Switched to object-oriented interface to cleanly support formatting engines
    fig1, ax1 = plt.subplots(figsize=(7, 6))

    # ==========================================
    # CORRECTION: HEATMAP BASE LAYER FROM PSZS
    # ==========================================
    if heatmap_data is not None:
        hx = np.asarray(heatmap_data.get("x"))
        hy = np.asarray(heatmap_data.get("y"))
        hz = np.asarray(heatmap_data.get("z"))
        cmap = heatmap_data.get("cmap", "seismic")

        vmin=hz.min()
        vmax=hz.max()
        max_val = np.max(np.abs(hz))

        # Set symmetric bounds around zero
        norm = Normalize(vmin=-max_val, vmax=max_val)

        """if vmin < 0 < vmax:
            # Data crosses zero -> use TwoSlopeNorm
            norm = TwoSlopeNorm(vcenter=0, vmin=vmin, vmax=vmax)
        else:
            # Data is purely positive or purely negative -> use standard Normalize
            norm = Normalize(vmin=vmin, vmax=vmax)"""


        # Apply scientific formatting to the distribution scales
        formatter = ScalarFormatter(useMathText=True)
        formatter.set_powerlimits((-3, 3))
        ax1.yaxis.set_major_formatter(formatter)
        
        # Automatically use scatter for 1D particle arrays or pcolormesh for 2D grids
        # Change line 286 in plot_magnetic_diagnostic to:
        if hz.ndim == 1:
            heatmap = ax1.scatter(hx, hy, c=hz, cmap=cmap, s=15, edgecolors='none', norm=norm, rasterized=True)
        else:
            heatmap = ax1.pcolormesh(hx, hy, hz, shading='nearest', cmap=cmap,norm=norm, rasterized=True)
        if heatmap_data.get("colorbar", True):
            fig1.colorbar(heatmap, ax=ax1, label=heatmap_data.get("cbar_label", ""))
    if contour_data is not None:
        ax = plt.gca()
        for item in contour_data:
            ax.contour(
                item["X"], item["Y"], item["Z"], 
                levels=[0], 
                colors=[item["color"]], 
                linewidths=1, 
                zorder=10
            )
            # Add a legend entry
            ax.plot([], [], color=item["color"], linewidth=1, label=item["label"])
        
        handles, labels = ax.get_legend_handles_labels()
        if handles:
            ax.legend(handles, labels, loc='upper right', framealpha=0.9)

    if regime == 'const_E':
        mu_max, mu_min = data["mu_max"], data["mu_min"]
        mu_outer, mu_inner, mu_center = data["mu_outer"], data["mu_inner"], data["mu_center"]
        mu_ban_0, mu_ban_pi = data["mu_ban_0"], data["mu_ban_pi"]
        
        with np.errstate(invalid='ignore'):
            pos_mask_o, pos_mask_i, pos_mask_c = mu_outer > 0, mu_inner > 0, mu_center > 0
            pos_mask = mu_max > 0
            pos_mask2 = mu_min > 0

        # Changed to ax1 to draw directly on top of the heatmap
        ax1.plot(P_phi[pos_mask_o], mu_outer[pos_mask_o], label='Outer', linestyle='--')
        ax1.plot(P_phi[pos_mask_i], mu_inner[pos_mask_i], label='Inner', linestyle='--')
        ax1.plot(P_phi[pos_mask_c], mu_center[pos_mask_c], label='Center', linestyle='--')

        if np.any(pos_mask) and (len(mu_max)!=1): ax1.plot(P_phi[pos_mask], mu_max[pos_mask], color='k', linestyle='-', label='CoM boundaries')
        if np.any(pos_mask2) and (len(mu_max)!=1): ax1.plot(P_phi[pos_mask2], mu_min[pos_mask2], color='k', linestyle='-')

        mu_vert = np.linspace(np.nanmax(mu_inner[pos_mask_i]), np.nanmax(mu_outer[pos_mask_o]), 100)
        ax1.plot(-np.ones(100), mu_vert, color='gray', label='Trapped region')
        ax1.plot(P_phi_ban_0, mu_ban_0, color='gray')
        ax1.plot(P_phi_ban_pi, mu_ban_pi, color='gray')
        
        ax1.set_xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
        ax1.set_ylabel(r"$\mu B_0/E$", fontsize=16)
        filename = f'CoM_E_{get_smart_string(E0)}_{species}.pdf'

    elif regime == 'const_mu':
        E_min = data["E_min"]
        E_outer, E_inner, E_center = data["E_outer"], data["E_inner"], data["E_center"]
        E_ban_0, E_ban_pi = data["E_ban_0"], data["E_ban_pi"]

        with np.errstate(invalid='ignore'):
            pos_mask_o, pos_mask_i, pos_mask_c = E_outer > 0, E_inner > 0, E_center > 0
            pos_mask2 = E_min > 0

        ax1.plot(P_phi[pos_mask_o], E_outer[pos_mask_o], label='Outer', linestyle='--')
        ax1.plot(P_phi[pos_mask_i], E_inner[pos_mask_i], label='Inner', linestyle='--')
        ax1.plot(P_phi[pos_mask_c], E_center[pos_mask_c], label='Center', linestyle='--')
        if np.any(pos_mask2) and (len(E_min)!=1): ax1.plot(P_phi[pos_mask2], E_min[pos_mask2], color='k', linestyle='-')

        E_vert = np.linspace(np.nanmin(E_ban_0), np.nanmax(E_ban_pi), 100)
        ax1.plot(-np.ones(100), E_vert, color='gray', label='Trapped region')
        ax1.plot(P_phi_ban_0, E_ban_0, color='gray')
        ax1.plot(P_phi_ban_pi, E_ban_pi, color='gray')

        ax1.set_ylim(0.8 * np.nanmin(E_ban_0), 2.1 * np.nanmax(E_ban_pi))
        ax1.set_xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
        ax1.set_ylabel(r"$E/\mu B_0$", fontsize=16)
        filename = f'CoM_muB0_{get_smart_string(muB0)}_{species}.pdf'

    # Set universal axis limit bounds if a heatmap is requested
    if heatmap_data is not None:
        if regime == 'const_mu': ax1.set_title(rf'$\mu B_0$={muB0/1e3:.1f}keV')
        elif regime == 'const_E': ax1.set_title(rf'$E_0$={E0/1e3:.1f}keV')

        #ax1.set_xlim(np.min(hx), np.max(hx))
        #ax1.set_ylim(np.min(hy), np.max(hy))
        if isinstance(hz, np.ndarray):
            hz = np.nan_to_num(hz, nan=0.0, posinf=0.0, neginf=0.0)
    else:
        ax1.grid(True, alpha=0.3)
    ax1.legend(loc='upper left')
    
    plt.tick_transform = [ax1.tick_params(axis='both', labelsize=16)]
    #fig1.tight_layout()
    fig1.canvas.draw()
    if save_plot:
        # bbox_inches='tight' guarantees text/legends aren't cropped out
        fig1.savefig(filename, dpi=200)
        print(f"Diagnostic plot successfully saved as: {filename}")
        
    plt.show()
    plt.close(fig1)

if __name__ == "__main__":
    #FILE_PATH = 'magnetic_geometry_data.npz'  
    #FILE_PATH = 'ogyropsi.h5'  
    FILE_PATH='/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/inputs/ogyropsi.h5'
    #FILE_PATH = 'adhoc'
    
    REGIME = 'const_mu'        
    ENERGY_PARAM = 2e6
    MU_PARAM = 5e7
    print('mu, keV/T', MU_PARAM/5.3/1000)
    computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species="D",
        P_phi_min=-2.0, 
        P_phi_max=2.0,
       
        q_coeff_arr=[2.0],
        B0_adhoc=1.9, 
        a_adhoc=0.3125, 
        R0_adhoc=1.0 
    )
 
    plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        save_plot=False
    )