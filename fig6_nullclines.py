import numpy as np
import matplotlib.pyplot as plt

# Define parameters and range of k values
k_values_ker_a = [8.276, 200, 346.8, 500]
k_values_kre_i = [16.8515]

# Define function to compute nullclines
def nullcline_teff(treg, kERa):
    return kERa * treg**2 / (10 + treg**2)

def nullcline_treg(teff, kREi):
    return kREi * teff / (15 + teff)

# Define Treg and Teff ranges
treg_range = np.linspace(0.1, 30, 500)
teff_range = np.linspace(0.1, 500, 500)

# Create figure and axis for the plot
plt.figure(figsize=(10, 6))

# Plotting nullclines for each kERa value (blue lines)
for kERa in k_values_ker_a:
    plt.plot(treg_range, nullcline_teff(treg_range, kERa), 'b-', label=f'$k_{{ERa}}$ = {kERa}')

# Plotting nullclines for kREi value (red line)
for kREi in k_values_kre_i:
    plt.plot(nullcline_treg(teff_range, kREi), teff_range, 'r-', label=f'$k_{{REi}}$ = {kREi}')

# Plotting steady-state points for visual representation
steady_states = [(20, 250), (0, 0), (20, 150)]
colors = ['blue', 'black', 'red']
for i, (treg, teff) in enumerate(steady_states):
    plt.plot(treg, teff, 'o', color=colors[i])

# Adding arrows to indicate phase trajectories
trajectory_points = [
    (0, 0), (5, 50), (10, 150), (15, 200), (20, 250), (15, 200), (10, 100), (5, 50), (0, 0)
]
trajectory_points = np.array(trajectory_points)
plt.plot(trajectory_points[:, 0], trajectory_points[:, 1], 'b--', linewidth=0.8)
for i in range(len(trajectory_points) - 1):
    plt.arrow(trajectory_points[i, 0], trajectory_points[i, 1],
              trajectory_points[i + 1, 0] - trajectory_points[i, 0],
              trajectory_points[i + 1, 1] - trajectory_points[i, 1],
              head_width=0.5, head_length=10, fc='k', ec='k')

# Set plot title and labels
plt.title('Phase Plane Trajectories with Nullclines for Teff and Treg populations')
plt.xlabel('Treg cells/μL')
plt.ylabel('Teff cells/μL')
plt.ylim(0, 500)
plt.xlim(0, 30)

# Add legend
plt.legend(loc='best', fontsize=8)

# Display the plot
plt.grid(True)
plt.savefig('figures/fig6_nullclines.png', dpi=150, bbox_inches='tight')
plt.show()