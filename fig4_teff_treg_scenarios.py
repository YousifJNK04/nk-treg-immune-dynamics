import numpy as np
from scipy.integrate import odeint
import matplotlib.pyplot as plt

# Parameters for Figure 4a (Scenario A)
params_a = {
    'a_E': 0.0679, 'd_E': 0.027, 'k_REi': 15.2877, 'k_EEi': 119.4473,
    'a_R': 0.2355, 'd_R': 0.0943, 'k_ERa': 3.4657, 'k_RRi': 5.2828
}

# Parameters for Figure 4b (Scenario B)
params_b = {
    'a_E': 0.2963, 'd_E': 0.0979, 'k_REi': 16.8515, 'k_EEi': 118.9507,
    'a_R': 0.2049, 'd_R': 0.0663, 'k_ERa': 8.2760, 'k_RRi': 9.6828
}

# Initial conditions for both scenarios
initial_conditions_a = [8.16, 0.01]  # Initial [Teff], [Treg] for Scenario A
initial_conditions_b = [12.90, 0.01]  # Initial [Teff], [Treg] for Scenario B

# Define the coupled differential equations
def immune_dynamics(y, t, params):
    T_eff, T_reg = y
    a_E, d_E, k_REi, k_EEi, a_R, d_R, k_ERa, k_RRi = (
        params['a_E'], params['d_E'], params['k_REi'], params['k_EEi'],
        params['a_R'], params['d_R'], params['k_ERa'], params['k_RRi']
    )
    dT_eff_dt = a_E * (k_REi**2 / (k_REi**2 + T_reg**2)) * (k_EEi / (k_EEi + T_eff)) * T_eff - d_E * T_eff
    dT_reg_dt = a_R * (T_eff**2 / (k_ERa**2 + T_eff**2)) * (k_RRi / (k_RRi + T_reg)) * T_reg - d_R * T_reg
    return [dT_eff_dt, dT_reg_dt]

# Define the time array
time = np.linspace(0, 400, 500)
time_points = [0, 30, 60, 90, 180, 270, 360]  # Experimental time points

# Solve the ODEs for both scenarios
sol_a = odeint(immune_dynamics, initial_conditions_a, time, args=(params_a,))
sol_b = odeint(immune_dynamics, initial_conditions_b, time, args=(params_b,))

# Sample simulation data at experimental time points
teff_data_a_sim = np.interp(time_points, time, sol_a[:, 0])
treg_data_a_sim = np.interp(time_points, time, sol_a[:, 1])
teff_data_b_sim = np.interp(time_points, time, sol_b[:, 0])
treg_data_b_sim = np.interp(time_points, time, sol_b[:, 1])

# Plot the results
fig, axs = plt.subplots(2, 2, figsize=(12, 10))

# Scenario A
axs[0, 0].plot(time, sol_a[:, 0], label='Teff (Simulation)', color='blue')
axs[0, 0].scatter(time_points, teff_data_a_sim, color='black', marker='o', label='Teff (Data)', zorder=5)
axs[0, 0].set_xlabel('Time (days)')
axs[0, 0].set_ylabel('Teff cells / µL')
axs[0, 0].set_title('Teff Population Dynamics (Scenario A)')
axs[0, 0].legend()

axs[1, 0].plot(time, sol_a[:, 1], label='Treg (Simulation)', color='blue')
axs[1, 0].scatter(time_points, treg_data_a_sim, color='black', marker='o', label='Treg (Data)', zorder=5)
axs[1, 0].set_xlabel('Time (days)')
axs[1, 0].set_ylabel('Treg cells / µL')
axs[1, 0].set_title('Treg Population Dynamics (Scenario A)')
axs[1, 0].legend()

# Scenario B
axs[0, 1].plot(time, sol_b[:, 0], label='Teff (Simulation)', color='green')
axs[0, 1].scatter(time_points, teff_data_b_sim, color='black', marker='o', label='Teff (Data)', zorder=5)
axs[0, 1].set_xlabel('Time (days)')
axs[0, 1].set_ylabel('Teff cells / µL')
axs[0, 1].set_title('Teff Population Dynamics (Scenario B)')
axs[0, 1].legend()

axs[1, 1].plot(time, sol_b[:, 1], label='Treg (Simulation)', color='green')
axs[1, 1].scatter(time_points, treg_data_b_sim, color='black', marker='o', label='Treg (Data)', zorder=5)
axs[1, 1].set_xlabel('Time (days)')
axs[1, 1].set_ylabel('Treg cells / µL')
axs[1, 1].set_title('Treg Population Dynamics (Scenario B)')
axs[1, 1].legend()

plt.tight_layout()
plt.savefig('figures/fig4_teff_treg_scenarios.png', dpi=150, bbox_inches='tight')
plt.show()