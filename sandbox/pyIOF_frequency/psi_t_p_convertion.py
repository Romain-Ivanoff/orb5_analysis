import numpy as np
from scipy.interpolate import interp1d
from pyiof.io import get_numerical_equilibrium_data_from_nc

# 1. Load your equilibrium dataset
dataset = get_numerical_equilibrium_data_from_nc("ITER.nc")

print(dataset.data_vars)
# 2. Extract flux arrays from the dataset
psi_toroidal_grid = dataset.psi.values      # Toroidal flux array
psi_poloidal_grid = dataset.psip.values     # Poloidal flux array

# 3. Create a 1D interpolation function: psi_toroidal -> psi_poloidal
get_psi_p = interp1d(
    psi_toroidal_grid, 
    psi_poloidal_grid, 
    kind='cubic', 
    fill_value='extrapolate'
)

# Example usage on your input points:
psi_t_array = np.array(init_points_dict["psi_Tesla_per_meters_sq"])
psi_p_array = get_psi_p(psi_t_array)