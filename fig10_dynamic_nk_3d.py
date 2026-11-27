import numpy as np
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import Axes3D
from scipy.integrate import solve_ivp

# Define parameters
a_E = 0.0679
d_E = 0.027
a_R = 0.2355
d_R = 0.0943
k_EEi = 119.4473
k_RRi = 5.2828

# Parameters for NK dynamics
S_NT = 0.5  # Source/activation term for NK
k_NE = 0.1  # Decay constant for NK
K_NK = 0.5  # Half-maximal activation constant for NK's interaction
n_NK = 2  # Hill coefficient for NK's interaction

# Hill function for NK effects
def f_NK(NK, K, n):
    return (NK**n) / (K**n + NK**n)

# Define the ODE system for Treg, Teff, and NK
def immune_system(t, state, k_REi, k_ERa):
    Treg, Teff, NK = state
    dTreg_dt = (
        a_R * f_NK(NK, K_NK, n_NK)
        + (Teff**2 / (k_ERa**2 + Teff**2)) * (k_RRi / (k_RRi + Treg)) * Treg
        - d_R * Treg
    )
    dTeff_dt = (
        a_E * f_NK(NK, K_NK, n_NK)
        + (k_REi**2 / (k_REi**2 + Treg**2)) * (k_EEi / (k_EEi + Teff)) * Teff
        - d_E * Teff
    )
    dNK_dt = (
        S_NT
        - k_NE * NK
        + (Teff**2 / (K_NK**2 + Teff**2)) * (Treg**2 / (K_NK**2 + Treg**2))
    )
    return [dTreg_dt, dTeff_dt, dNK_dt]

# Initial conditions and time span
initial_conditions = [0.1, 0.1, 0.1]  # Initial values for Treg, Teff, NK
t_span = (0, 100)
t_eval = np.linspace(t_span[0], t_span[1], 1000)

# Parameter variations
parameter_sets = [
    {"k_REi": 15.2877, "k_ERa": 8.2760, "label": "k_REi=15.3, k_ERa=8.3"},
    {"k_REi": 20.0, "k_ERa": 10.0, "label": "k_REi=20.0, k_ERa=10.0"},
    {"k_REi": 25.0, "k_ERa": 12.0, "label": "k_REi=25.0, k_ERa=12.0"},
]

# Plot 3D phase plane
fig = plt.figure(figsize=(12, 8))
ax = fig.add_subplot(111, projection="3d")

# Solve and plot for each parameter set
for params in parameter_sets:
    solution = solve_ivp(
        immune_system,
        t_span,
        initial_conditions,
        t_eval=t_eval,
        args=(params["k_REi"], params["k_ERa"]),
        method="RK45",
    )
    Treg_vals, Teff_vals, NK_vals = solution.y
    ax.plot(Treg_vals, Teff_vals, NK_vals, lw=2, label=params["label"])

# Customize the plot
ax.set_title("3D Phase Plane: Treg, Teff, and NK Dynamics (Multiple Parameters)")
ax.set_xlabel("Treg cells/μL")
ax.set_ylabel("Teff cells/μL")
ax.set_zlabel("NK cells/μL")
ax.legend()
plt.savefig('figures/fig10_dynamic_nk_3d.png', dpi=150, bbox_inches='tight')
plt.show()
