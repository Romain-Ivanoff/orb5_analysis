import json
import numpy as np
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from CoM_trajectories_universal import *
from scipy.interpolate import griddata
ION_SPECIES = {
    "D": {"mass": 2, "charge": 1, "fullname": "Deuterium"},
    "T": {"mass": 3, "charge": 1, "fullname": "Tritium"},
    "alpha": {"mass": 4, "charge": 2, "fullname": "Alpha Particle"},
    "H": {"mass": 1, "charge": 1, "fullname": "Proton"},
    "Ne": {"mass": 20, "charge": 10, "fullname": "Neon"},
    "Be": {"mass": 9, "charge": 4, "fullname": "Beryllium"}
}

def coordinate_convertion(init_path=None, npz_path=None,freq_path=None, regime='const_mu', species="H", mass_number=2, charge_number=1):
    """function to perform convertion of coordinates from init file from psi_tor and mu to P_phi and Energy or mu

    Inputs:

    init_path: str
        path to the init_points.json
    npz_path: str
        path to the magnetic_geometry_data.npz
    freq_path: str
        path to frequencies.json
    regime: str
        'const_E' or 'const_mu'
    species: str
        Name of the species from ION_SPECIES list. Falls back to mass_number/charge_number if custom.


    """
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

    #Data extraction from .npz file
    npz = np.load(npz_path)
    phi_edge = npz["phi_edge"].item()
    psi_t_grid = (npz["rhotor"] ** 2) * phi_edge  # Toroidal flux array
    psi_p_grid = npz["psi"][::-1]  # Physical poloidal flux array
    Bsq_2d = npz["Bsq"]
    theta_array = npz["theta"]
    B0= npz["baxis"] 
    psi_axis = npz["psi_axis"].item()
    psi_edge = npz["psi_edge"].item()

    psi_w = psi_edge - psi_axis
    idx_theta0 = np.argmin(np.abs(theta_array))
    B_theta0_grid = np.sqrt(Bsq_2d[:, idx_theta0])

    #extrapolation functions

    get_psi_p = interp1d(psi_t_grid, psi_p_grid, kind="cubic", fill_value="extrapolate")
    get_Tmksa = interp1d(psi_t_grid, npz["T"], kind="cubic", fill_value="extrapolate")
    get_B_local = interp1d(psi_t_grid, B_theta0_grid, kind="cubic", fill_value="extrapolate")

    #Data extraction from init_points.json:

    with open(init_path, "r") as f:
        init_data = json.load(f)

    if "init_points" in init_data:
        points_dict = init_data["init_points"]
    else:
        points_dict = init_data

    psi_t_inputs = np.array(points_dict["psi_Tesla_meters_sq"])
    rho_par_m = np.array(points_dict["rho_par_meters"])
    mu_keV_per_T = np.array(points_dict["mu_kEV_per_Tesla"])

    Tmksa_inputs = get_Tmksa(psi_t_inputs)
    psi_p_inputs = get_psi_p(psi_t_inputs)
    B_local = get_B_local(psi_t_inputs)

    P_phi = (psi_p_inputs + rho_par_m * Tmksa_inputs)/psi_w
    E_perp_keV = mu_keV_per_T * abs(B_local)
    E_par_J_init = (q * B_local * rho_par_m)**2 / (2 * m)
    #E_par_J = ((P_phi * psi_w - psi_p_inputs)q*B_local/Tmksa_inputs)**2 / (2 * m)
    E_par_keV = E_par_J_init / (e_charge * 1000.0)
    E_total_keV = E_perp_keV + E_par_keV
    E_total_norm=E_total_keV/mu_keV_per_T/B0

    MU_PARAM=mu_keV_per_T[0].item()*B0*1000
    
    #frequency extraction from the freq_init file
    with open(freq_path, "r") as f:
        freq_data = json.load(f)

    if "omega_poloidal_kHz" in freq_data:
        omega_pol = freq_data["omega_poloidal_kHz"]
    else:
        omega_pol = init_data

    if "omega_toroidal_kHz" in freq_data:
        omega_tor = freq_data["omega_toroidal_kHz"]
    else:
        omega_tor = init_data

    """plt.plot(omega_pol)
    plt.plot(omega_tor)"""
    vmin, vmax = np.min(omega_tor), np.max(omega_tor)

    if vmin < 0 < vmax:
        # Data crosses zero -> use TwoSlopeNorm
        norm = TwoSlopeNorm(vcenter=0, vmin=vmin, vmax=vmax)
    else:
        # Data is purely positive or purely negative -> use standard Normalize
        norm = Normalize(vmin=vmin, vmax=vmax)
    
    #norm_tor = TwoSlopeNorm(vcenter=0, vmin=min(omega_tor), vmax=max(omega_tor))
    #norm_pol = TwoSlopeNorm(vcenter=0, vmin=min(omega_pol), vmax=max(omega_pol))
    return {"P_phi": P_phi,
            "E_total_norm": E_total_norm,
            "omega_tor": omega_tor,
            "omega_pol": omega_pol,
            "MU_PARAM": MU_PARAM,
            "regime" : regime,
            "species": species,
            "npz_path": npz_path
            }

def plot_init_freq(data,omega_flag='pol', save_plot=False, P_phi_min=-1.5, P_phi_max=0.5):
    """Function to plot frequency in the CoM space with CoM boundaries extracted with the CoM_trajectories_universal
    
    Inputs:
    omega_flag: str
        'pol' or 'tor'

    """
    P_phi = data["P_phi"]
    E_total_norm = data["E_total_norm"]
    omega_tor = data["omega_tor"]
    omega_pol = data["omega_pol"]
    species = data.get("species", "custom")
    REGIME = data["regime"]
    MU_PARAM= data["MU_PARAM"]
    FILE_PATH= data["npz_path"]
    ENERGY_PARAM=0
    computed_data = calculate_magnetic_diagnostic(
            data_path=FILE_PATH,
            regime=REGIME, 
            muB0=MU_PARAM, 
            E0=ENERGY_PARAM, 
            species=species,
            P_phi_min=-1.5, 
            P_phi_max=0.5,
        )

    my_heatmap = {
            "x": P_phi,
            "y": E_total_norm,
            "z": omega_tor,
            "cmap": "seismic",
            "colorbar": True,
            "cbar_label": "omega_tor"
        }

    plot_magnetic_diagnostic(
            data=computed_data, 
            muB0=MU_PARAM, 
            E0=ENERGY_PARAM,
            heatmap_data=my_heatmap,
            save_plot=False
        )
    return

def plot_resonances(data, p_list, n_tor, omega_mode_kHz, save_plot=False, heatmap_data=None, P_phi_min=-1.5, P_phi_max=0.5):
    """Function to calculate resonance curves and pass them to plot_magnetic_diagnostic."""
    P_phi = data["P_phi"]
    E_total_norm = data["E_total_norm"]
    omega_tor = data["omega_tor"]
    omega_pol = data["omega_pol"]
    species = data.get("species", "custom")
    REGIME = data["regime"]
    MU_PARAM = data["MU_PARAM"]
    FILE_PATH = data["npz_path"]
    ENERGY_PARAM = 0

    computed_data = calculate_magnetic_diagnostic(
        data_path=FILE_PATH,
        regime=REGIME, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM, 
        species=species,
        P_phi_min=P_phi_min, 
        P_phi_max=P_phi_max,
    )
    E_ban_0 = computed_data["E_ban_0"]
    E_ban_pi = computed_data["E_ban_pi"]
    E_min, E_max = np.nanmin(E_total_norm), np.nanmax(E_total_norm)

    arr_tor = np.array(omega_tor)
    arr_pol = np.array(omega_pol)

    # 1. Build 2D grid and interpolate frequencies
    grid_p = np.linspace(P_phi_min, P_phi_max, 1000)
    grid_e = np.linspace(E_min, E_max, 1000)
    GP, GE = np.meshgrid(grid_p, grid_e)

    G_tor = griddata((P_phi, E_total_norm), arr_tor, (GP, GE), method='linear')
    G_pol = griddata((P_phi, E_total_norm), arr_pol, (GP, GE), method='linear')

    # 2. Prepare heatmap dictionary
    G_omega_particles = n_tor * arr_tor + p_list[0] * arr_pol - omega_mode_kHz
    if heatmap_data is None:
        my_heatmap = {
            "x": P_phi,
            "y": E_total_norm,
            "z": G_omega_particles,
            "cmap": "seismic",
            "colorbar": True,
            "cbar_label": r"$\Omega_{\text{res}}$"
        }
    else:
        my_heatmap = heatmap_data

    # 3. Compute 2D resonance surfaces and package into a list
    colors = plt.cm.plasma(np.linspace(0, 1, len(p_list)))
    contour_list = []

    for i, p_val in enumerate(p_list):
        G_omega_p = n_tor * G_tor + p_val * G_pol - omega_mode_kHz
        
        v_min, v_max = np.nanmin(G_omega_p), np.nanmax(G_omega_p)
        print(f"Resonance p={p_val} range on grid: [{v_min:.2f}, {v_max:.2f}]")

        contour_list.append({
            "X": GP,
            "Y": GE,
            "Z": G_omega_p,
            "color": colors[i],
            "label": f"$p={p_val}$"
        })

    # 4. Resolve save destination filename (.pdf)
    if save_plot is True:
        pdf_destination = "resonances_plot.pdf"
    elif isinstance(save_plot, str):
        pdf_destination = save_plot if save_plot.endswith('.pdf') else save_plot + '.pdf'
    else:
        pdf_destination = False

    # 5. Render directly via plot_magnetic_diagnostic
    plot_magnetic_diagnostic(
        data=computed_data, 
        muB0=MU_PARAM, 
        E0=ENERGY_PARAM,
        heatmap_data=my_heatmap,
        contour_data=contour_list,
        save_plot=pdf_destination
    )

if __name__ == "__main__":
    npz_path="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/magnetic_geometry_data.npz"
    #init_path="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/H_muB0_4817keV/init_points.json"
    #freq_path="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/H_muB0_4817keV/frequencies.json"
    init_path="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/init_points.json"
    freq_path="/media/test-Samsung-SSD/roma/Work/simulations/ITER/ITER_53299_4/CoM_data/alpha_muB0_126keV_pass/frequencies.json"
    
    computed_data=coordinate_convertion(
        init_path=init_path, 
        npz_path=npz_path,
        freq_path=freq_path, 
        regime='const_mu', 
        species="alpha"
        )

    P_phi=computed_data["P_phi"]
    E_total_norm=computed_data["E_total_norm"]
    omega_tor=computed_data["omega_tor"]

    my_heatmap = {
            "x": P_phi,
            "y": E_total_norm,
            "z": omega_tor,
            "cmap": "seismic",
            "colorbar": True,
            "cbar_label": "f3d",
        
        }
    
    #plot_init_freq(computed_data)
    plot_resonances(computed_data, p_list=[-25,-24,-23,-22,-21,-20],save_plot=False,heatmap_data=my_heatmap,n_tor=20, omega_mode_kHz=0.55*165.34993136)
    #-25,-24,-23,-22,-21,-20,