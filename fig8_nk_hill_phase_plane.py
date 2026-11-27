import numpy as np
import matplotlib.pyplot as plt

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
NK_levels = [0.1, 0.5, 1.0]  # Different fixed levels of NK cells to simulate
K_NK = 0.5  # Half-maximal activation for NK's influence
n_NK_values = [1, 2, 3]  # Different steepness values for the Hill function

# Saturation function for NK cell effects
def f_NK(NK, n_NK):
    return (NK**n_NK) / (K_NK**n_NK + NK**n_NK)

# Define the ODE system for the phase plane
def immune_system(state, NK, n_NK):
    Treg, Teff = state
    f_NK_val = f_NK(NK, n_NK)
    dTreg_dt = a_R * f_NK_val + (Teff**2 / (k_ERa**2 + Teff**2)) * (k_RRi / (k_RRi + Treg)) * Treg - d_R * Treg
    dTeff_dt = a_E * f_NK_val + (k_REi**2 / (k_REi**2 + Treg**2)) * (k_EEi / (k_EEi + Teff)) * Teff - d_E * Teff
    return [dTreg_dt, dTeff_dt]

# Create a combined plot
plt.figure(figsize=(12, 10))

# Generate phase portraits for different NK levels and different n_NK values
for n_NK in n_NK_values:
    for NK in NK_levels:
        Treg_vals = np.linspace(0, 5, 15)  # Reduced grid size for better visibility
        Teff_vals = np.linspace(0, 10, 15)
        Treg_mesh, Teff_mesh = np.meshgrid(Treg_vals, Teff_vals)

        dTreg_dt_vals = np.zeros_like(Treg_mesh)
        dTeff_dt_vals = np.zeros_like(Teff_mesh)

        for i in range(len(Treg_vals)):
            for j in range(len(Teff_vals)):
                state = [Treg_mesh[j, i], Teff_mesh[j, i]]
                dTreg_dt, dTeff_dt = immune_system(state, NK, n_NK)
                dTreg_dt_vals[j, i] = dTreg_dt
                dTeff_dt_vals[j, i] = dTeff_dt

        

        # Plot the nullclines
        for k_ERa_val in [8.276, 10, 50, 100, 200]:
            Teff_nullcline_values = np.array([
                a_E * f_NK(NK, n_NK) * (k_REi**2 / (k_REi**2 + Treg**2)) * (k_EEi / (k_EEi + Treg)) / d_E
                for Treg in Treg_vals
            ])
            plt.plot(Treg_vals, Teff_nullcline_values, 'r-', label=f'Teff nullcline ($k_{{ERa}}={k_ERa_val}$, NK={NK}, n_NK={n_NK})')

        for k_REi_val in [8.276, 16.8515, 50, 100, 200]:
            Treg_nullcline_values = np.array([
                a_R * f_NK(NK, n_NK) * (Teff**2 / (k_ERa**2 + Teff**2)) * (k_RRi / (k_RRi + Teff)) / d_R
                for Teff in Teff_vals
            ])
            plt.plot(Treg_nullcline_values, Teff_vals, 'b-', label=f'Treg nullcline ($k_{{REi}}={k_REi_val}$, NK={NK}, n_NK={n_NK})')

# Customize the plot
plt.title("Combined Phase Plane Analysis with Different NK and n_NK Values")
plt.xlabel("Treg cells/μL")
plt.ylabel("Teff cells/μL")
plt.ylim(0, 10)
plt.xlim(0, 0.5)
plt.legend(loc="upper right", fontsize=8)
plt.grid()
plt.tight_layout()
plt.savefig('figures/fig8_nk_hill_phase_plane.png', dpi=150, bbox_inches='tight')
plt.show()