import numpy as np
import matplotlib.pyplot as plt
from h5py import *
from scipy.interpolate import RegularGridInterpolator



ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"}
}


def calculate_magnetic_diagnostic(data_path="ogyropsi.h5", regime='const_E', muB0=1, E0=2*10**6, species="D",mass_number=2, charge_number=1,P_phi_min=-3, P_phi_max=3):
    """
    Perform all data loading, precomputations, tracking loops, and boundary calculations.
    
    Inputs:
    data_path: str
        path to ogyropsi.h5 file
    
    regime: str
        const_E or const_mu

    muB0: float
        value of mu*B0 in eV if regime=='const_mu'

    E0: float
        value of E0 in eV if regime=='const_E'

    species: str
        name of the specie from the list. If outside it will take mass_number and charge_number

    mass_number: int
        value of an ion mass number
    
    charge_number: int
        value of an ion charge number
    
    P_phi_min, P_phi_max: float
        values of min and max P_phi values in a scan

    Returns:
        dict: A dictionary containing all computed vectors and spatial matrices for plotting.
    """

    if species in ION_SPECIES:
        m_num = ION_SPECIES[species]["mass"]
        q_num = ION_SPECIES[species]["charge"]
    else:
        m_num = mass_number
        q_num = charge_number

    
    struct = File(data_path, 'r')
    B = np.array(struct["/data/var2d/B"])
    R = np.array(struct["/data/var2d/R"])
    Z = np.array(struct["/data/var2d/Z"])
    g11 = np.array(struct["/data/var2d/g11"])

    psi = np.array(struct["/data/var2d/psiRZ"])
    r_mesh = np.array(struct["/data/var1d/rmesh"])
    z_mesh = np.array(struct["/data/var1d/zmesh"])
    struct.close()
    
    B_theta = np.sqrt(g11) / R
    B_phi = np.sqrt(B**2 - B_theta**2)
    B0 = B[0, 0]
    R0 = R[0, 0]
    Z0 = Z[0, 0]

    assert psi.shape == (len(z_mesh), len(r_mesh)), "Mesh dimensions do not match psi shape!"


    # Set Up the 2D Interpolator
    interp_psi = RegularGridInterpolator(
        (z_mesh, r_mesh), 
        psi, 
        method='linear', 
        bounds_error=False, 
        fill_value=None
    )

    # Define the Target Points (B coordinates)
    target_points = np.column_stack((Z.flatten(), R.flatten()))

    # Interpolate and Reshape
    psi_reshaped = interp_psi(target_points).reshape(B.shape)

    psi_w = np.max(np.abs(psi_reshaped))
    psi_norm = psi_reshaped / psi_w

    m = m_num * 1.67 * 10**(-27)
    q = q_num * 1.6 * 10**(-19)

    N = 1000
    P_phi = np.linspace(P_phi_min, P_phi_max, N)

    # Points with min R, max R and magnetic axis
    outer_x, outer_y = np.unravel_index(np.argmin(-R), R.shape)
    inner_x, inner_y = np.unravel_index(np.argmin(R), R.shape)
    
    diff_B = (B - B0) / np.std(B)
    diff_R = (R - R0) / np.std(R)
    diff_Z = (Z - Z0) / np.std(Z)
    total_distance = diff_B**2 + diff_R**2 + diff_Z**2
    center_x, center_y = np.unravel_index(np.argmin(total_distance), B.shape)

    B0_over_B = B0 / B

    if regime=='const_E':

        E = E0 * q
        kappa = (q**2) / (2 * m * E) * (psi_w**2) * B0
    
   

        mu_max = np.zeros(N)
        mu_min = np.zeros(N)
        mu_outer = np.zeros(N)
        mu_inner = np.zeros(N)
        mu_center = np.zeros(N)

    
        term_kappa = kappa * B / (R**2 * B_phi**2)
        
        for i in range(N):
            val = B0_over_B - term_kappa * (P_phi[i] + psi_norm)**2
            
            mu_max[i] = np.max(val)
            mu_min[i] = np.min(np.clip(val, 0, None))

            # Main parabolas passing through min R, max R and magnetic axis
            mu_outer[i] = val[outer_x, outer_y]
            mu_inner[i] = val[inner_x, inner_y]
            mu_center[i] = val[center_x, center_y]
            
        
        P_phi_ban_0 = -psi_reshaped[0, :] / psi_w
        mu_ban_0 = B0 / B[0, :]

        pi_pos= int(len(R[:, 0]) / 2)
        P_phi_ban_pi = -psi_reshaped[pi_pos, :] / psi_w
        mu_ban_pi = B0 / B[pi_pos, :]

        # Return packed payload
        return {
            "P_phi": P_phi,
            "mu_max": mu_max,
            "mu_min": mu_min,
            "mu_outer": mu_outer,
            "mu_inner": mu_inner,
            "mu_center": mu_center,
            "P_phi_ban_0": P_phi_ban_0,
            "mu_ban_0": mu_ban_0,
            "P_phi_ban_pi": P_phi_ban_pi,
            "mu_ban_pi": mu_ban_pi,
            "R": R,
            "Z": Z,
            "B": B,
            "outer_x": outer_x,
            "outer_y": outer_y,
            "inner_x": inner_x,
            "inner_y": inner_y,
            "center_x": center_x,
            "center_y": center_y,
            "species": species
        }
    
    elif regime=='const_mu':
        muB0=muB0*q
        kappa = q**2 * psi_w**2/2/m/muB0
        eta=kappa*(B/R/B_phi)**2

        E_min = np.zeros(N)
        E_outer = np.zeros(N)
        E_inner = np.zeros(N)
        E_center = np.zeros(N)


        for i in range(N):
            val=B/B0+(P_phi[i]+psi_reshaped/psi_w)**2*eta
            
            E_min[i] = np.min(np.clip(val, 0, None))

            # Main parabolas passing through min R, max R and magnetic axis
            E_outer[i] = val[outer_x, outer_y]
            E_inner[i] = val[inner_x, inner_y]
            E_center[i] = val[center_x, center_y]

        
        P_phi_ban_0 = -psi_reshaped[0, :] / psi_w
        E_ban_0 = B[0, :]/B0

        pi_pos= int(len(R[:, 0]) / 2)
        P_phi_ban_pi = -psi_reshaped[pi_pos, :] / psi_w
        E_ban_pi = B[pi_pos, :]/B0


        return {
            "P_phi": P_phi,
            "E_min": E_min,
            "E_outer": E_outer,
            "E_inner": E_inner,
            "E_center": E_center,
            "P_phi_ban_0": P_phi_ban_0,
            "E_ban_0": E_ban_0,
            "P_phi_ban_pi": P_phi_ban_pi,
            "E_ban_pi": E_ban_pi,
            "R": R,
            "Z": Z,
            "B": B,
            "outer_x": outer_x,
            "outer_y": outer_y,
            "inner_x": inner_x,
            "inner_y": inner_y,
            "center_x": center_x,
            "center_y": center_y,
            "species": species
        }
    

def plot_magnetic_diagnostic(data,regime='const_E', muB0=1, E0=2*10**6, nsel_plot_poloidal=False):
    """
    Render and save diagnostic graphics using precalculated datasets.
    """
    P_phi = data["P_phi"]
    R = data["R"]
    Z = data["Z"]
    B = data["B"]
    outer_x, outer_y = data["outer_x"], data["outer_y"]
    inner_x, inner_y = data["inner_x"], data["inner_y"]
    center_x, center_y = data["center_x"], data["center_y"]
    
    P_phi_ban_0 = data["P_phi_ban_0"]
    P_phi_ban_pi = data["P_phi_ban_pi"]

    if regime=='const_E':
        mu_max = data["mu_max"]
        mu_min = data["mu_min"]
        mu_outer = data["mu_outer"]
        mu_inner = data["mu_inner"]
        mu_center = data["mu_center"]
        mu_ban_0 = data["mu_ban_0"]
        mu_ban_pi = data["mu_ban_pi"]
        
    
        # Generate layout masks
        pos_mask = mu_max > 0
        pos_mask2 = mu_min > 0
        pos_mask_o = mu_outer > 0
        pos_mask_i = mu_inner > 0
        pos_mask_c = mu_center > 0

        # Plot 1: Constants of Motion Space
        plt.figure(figsize=(7, 6))
        plt.plot(P_phi[pos_mask_o], mu_outer[pos_mask_o], label='Outer', linestyle='--')
        plt.plot(P_phi[pos_mask_i], mu_inner[pos_mask_i], label='Inner', linestyle='--')
        plt.plot(P_phi[pos_mask_c], mu_center[pos_mask_c], label='Center', linestyle='--')

        plt.plot(P_phi[pos_mask], mu_max[pos_mask], color='k', linestyle='-', label='CoM boundaries')
        plt.plot(P_phi[pos_mask2], mu_min[pos_mask2], color='k', linestyle='-')

        mu_vert = np.linspace(max(mu_inner[pos_mask_i]), max(mu_outer[pos_mask_i]), 100)
        plt.plot(-np.ones(100), mu_vert, color='gray', label='Trapepd region')
        plt.plot(P_phi_ban_0, mu_ban_0, color='gray')
        plt.plot(P_phi_ban_pi, mu_ban_pi, color='gray')
        
        plt.xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
        plt.ylabel(r"$\mu B_0/E$", fontsize=16)
        plt.legend(loc='best')
        plt.grid(True, alpha=0.3)
        
        species = data.get("species", "custom")
        
        filename = f'CoM_E_{E0/10**6:.1f}MeV_{species}.pdf'
        plt.savefig(filename)
        print(f"Diagnostic plot successfully saved as {filename}")


    elif regime=='const_mu':
        E_min = data["E_min"]
        E_outer = data["E_outer"]
        E_inner = data["E_inner"]
        E_center = data["E_center"]
        E_ban_0 = data["E_ban_0"]
        E_ban_pi = data["E_ban_pi"]

        # Generate layout masks
        pos_mask2 = E_min > 0
        pos_mask_o = E_outer > 0
        pos_mask_i = E_inner > 0
        pos_mask_c = E_center > 0

        # Plot 1: Constants of Motion Space
        plt.figure(figsize=(7, 6))
        plt.plot(P_phi[pos_mask_o], E_outer[pos_mask_o], label='Outer', linestyle='--')
        plt.plot(P_phi[pos_mask_i], E_inner[pos_mask_i], label='Inner', linestyle='--')
        plt.plot(P_phi[pos_mask_c], E_center[pos_mask_c], label='Center', linestyle='--')

        plt.plot(P_phi[pos_mask2], E_min[pos_mask2], color='k', linestyle='-')

        # Restored trapped region indicators
        E_vert = np.linspace(np.min(E_ban_0), np.max(E_ban_pi), 100)
        plt.plot(-np.ones(100), E_vert, color='gray', label='Trapped region')
        plt.plot(P_phi_ban_0, E_ban_0, color='gray')
        plt.plot(P_phi_ban_pi, E_ban_pi, color='gray')

        plt.ylim(0.8 * np.min(E_min), 1.5 * np.max(E_ban_pi))
        plt.xlabel(r'$P_\phi/q\Psi_m$', fontsize=16)
        plt.ylabel(r"$E/\mu B_0$", fontsize=16)
        plt.legend(loc='best')
        plt.grid(True, alpha=0.3)
        
        species = data.get("species", "custom")
        
        filename = f'CoM_muB0_{muB0/10**6:.1f}MeV_{species}.pdf'
        plt.savefig(filename)
        print(f"Diagnostic plot successfully saved as {filename}")


    # Plot 2: Poloidal Plane Map
    if nsel_plot_poloidal == True:
        plt.figure(figsize=(7, 6))
        pcm = plt.pcolormesh(R, Z, B, cmap="viridis", shading="auto", rasterized=True)
    
        plt.plot(R[-1, :], Z[-1, :], 'k', linewidth=1.0)  # vessel outline
        plt.plot(R[center_x, :], Z[center_x, :], 'w', linewidth=1.0)
        plt.plot(R[:, -1], Z[:, -1], 'k', linewidth=1.0)
        plt.plot(R[int(len(R[:, 0]) / 2), :], Z[int(len(R[:, 0]) / 2), :], 'w', linewidth=1.0)
        plt.plot(R[outer_x, outer_y], Z[outer_x, outer_y], marker='o')
        plt.plot(R[inner_x, inner_y], Z[inner_x, inner_y], marker='o')
        plt.plot(R[center_x, center_y], Z[center_x, center_y], marker='o')
        
        cbar = plt.colorbar(pcm, label=r"$B$")
        cbar.set_label(r"$B$", fontsize=16)
        plt.xlabel(r'$R, m$', fontsize=16)
        plt.ylabel(r'$z, m$', fontsize=16)
        plt.axis("equal")
        
        filename_pol = f'B_poloidal_plane.pdf'
        plt.savefig(filename_pol, dpi=400)
        print(f"Magnetic map successfully saved as {filename_pol}")
        plt.show()

if __name__ == "__main__":
    ENERGY_PARAM = 2 * 10**6
    MU_PARAM = 1 * 10**8
    REGIME='const_E'
    computed_data = calculate_magnetic_diagnostic(
        data_path="ogyropsi.h5",
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species="D",
        P_phi_min=-3, 
        P_phi_max=2 
    )

    plot_magnetic_diagnostic(computed_data, regime=REGIME, muB0=MU_PARAM, E0=ENERGY_PARAM, nsel_plot_poloidal=False)