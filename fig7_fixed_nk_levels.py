import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from scipy.integrate import odeint
# Define parameters (from Table 1 in the study)
a_E = 0.0679  # Activation rate of Teff
d_E = 0.027   # Decay rate of Teff
a_R = 0.2355  # Activation rate of Treg
d_R = 0.0943  # Decay rate of Treg
k_REi = 15.2877  # Half-saturation constant representing Treg influence on Teff
k_EEi = 119.4473  # Half-saturation constant for Teff self-regulation
k_RRi = 5.2828  # Half-saturation constant for Treg self-regulation
k_ERa = 8.2760  # Half-saturation constant representing Teff influence on Treg

# NK cell parameters
NK_fixed = [0.1, 0.5, 1.0]  # Different fixed levels of NK cells to simulate
K_NK = 0.5  # Half-maximal activation for NK's influence
n_NK = 2    # Steepness of NK's saturation curve

# Define the initial conditions
initial_conditions = [8.16, 0.01]  # Initial Teff and Treg

# Define the differential equations
def immune_dynamics_with_NK(y, t, a_E, k_REi, k_EEi, d_E, a_R, k_ERa, k_RRi, d_R, N_k, K_NK, n_NK):
    T_eff, T_reg = y
    
    # Saturation function for NK
    f_NK = (N_k**n_NK) / (K_NK**n_NK + N_k**n_NK)
    
    # Modified ODEs with NK's influence
    dT_eff_dt = a_E * f_NK * (k_REi**2 / (k_REi**2 + T_reg**2)) * (k_EEi / (k_EEi + T_eff)) * T_eff - d_E * T_eff
    dT_reg_dt = a_R * f_NK * (T_eff**2 / (k_ERa**2 + T_eff**2)) * (k_RRi / (k_RRi + T_reg)) * T_reg - d_R * T_reg
    return [dT_eff_dt, dT_reg_dt]

# Define time array
time = np.linspace(0, 400, 500)

# Plot the results for different fixed NK levels
fig, axs = plt.subplots(2, len(NK_fixed), figsize=(15, 8))

for i, N_k in enumerate(NK_fixed):
    # Solve the ODEs for the current NK level
    sol = odeint(immune_dynamics_with_NK, initial_conditions, time, 
                 args=(a_E, k_REi, k_EEi, d_E, a_R, k_ERa, k_RRi, d_R, N_k, K_NK, n_NK))
    
    # Plot Teff dynamics
    axs[0, i].plot(time, sol[:, 0], label=f'Teff (NK = {N_k})', color='blue')
    axs[0, i].set_xlabel('Time (days)')
    axs[0, i].set_ylabel('Teff cells / µL')
    axs[0, i].set_title(f'Teff Dynamics (NK = {N_k})')
    axs[0, i].legend()
    
    # Plot Treg dynamics
    axs[1, i].plot(time, sol[:, 1], label=f'Treg (NK = {N_k})', color='green')
    axs[1, i].set_xlabel('Time (days)')
    axs[1, i].set_ylabel('Treg cells / µL')
    axs[1, i].set_title(f'Treg Dynamics (NK = {N_k})')
    axs[1, i].legend()

    


plt.tight_layout()
plt.savefig('figures/fig7_fixed_nk_levels.png', dpi=150, bbox_inches='tight')
plt.show()

