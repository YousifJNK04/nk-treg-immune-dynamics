# nk-treg-immune-dynamics

An ODE model of regulatory and effector T-cell dynamics after allogeneic stem-cell transplantation, extended to include natural killer (NK) cell regulation.

![python](https://img.shields.io/badge/python-3.9+-blue) ![scipy](https://img.shields.io/badge/SciPy-odeint%20%7C%20solve__ivp-8caae6)

After allogeneic haematopoietic stem-cell transplantation (allo-HSCT), the balance between effector T cells (Teff) and regulatory T cells (Treg) decides two outcomes. Too much effector activity causes graft-versus-host disease (GVHD), and too much suppression loses the graft-versus-leukaemia (GVL) effect. I took an existing two-population Treg and Teff model (Nishiyama et al., 2023) and added NK cells. The NK term enters through a Hill-type saturation function, so I could ask how NK abundance and response steepness shift that balance.

This was a course project for JCP410 at the University of Toronto. The report is titled "Extending Mathematical Models of Treg-Teff Dynamics to Include NK Cell-Mediated Immune Regulation in Allogeneic Hematopoietic Stem Cell Transplantation".

## Model

The base model of Nishiyama et al. is

$$\frac{dT_E}{dt} = a_E\,\frac{k_{REi}^2}{k_{REi}^2 + T_R^2}\,\frac{k_{EEi}}{k_{EEi} + T_E}\,T_E - d_E T_E$$

$$\frac{dT_R}{dt} = a_R\,\frac{T_E^2}{k_{ERa}^2 + T_E^2}\,\frac{k_{RRi}}{k_{RRi} + T_R}\,T_R - d_R T_R$$

In the NK extension, both activation terms are scaled by a Hill function of the NK level,

$$f(NK) = \frac{NK^{\,n}}{K_{NK}^{\,n} + NK^{\,n}},$$

with NK either held fixed at 0.1, 0.5 or 1.0 cells/µL, or given its own source and decay dynamics (Figure 10).

## Results

| Figure | Script | What it shows |
|---|---|---|
| 4 | `fig4_teff_treg_scenarios.py` | Base-model Teff and Treg time courses for the two published parameter sets |
| 6 | `fig6_nullclines.py` | Teff and Treg nullclines as the Teff-to-Treg activation constant varies |
| 7 | `fig7_fixed_nk_levels.py` | Dynamics at fixed NK = 0.1, 0.5 and 1.0 |
| 8 | `fig8_nk_hill_phase_plane.py` | Phase planes across NK levels and Hill coefficients n = 1, 2, 3 |
| 10 | `fig10_dynamic_nk_3d.py` | 3D trajectories with NK as a dynamic variable |

![fixed NK](figures/fig7_fixed_nk_levels.png)

At low NK (0.1), Teff and Treg both collapse. The system is over-suppressed, which lowers GVHD risk but also weakens tumour control.

At intermediate NK (0.5), the two populations co-exist slowly and stably. This balanced regime supports GVL while limiting GVHD.

At high NK (1.0), Teff expands to a high plateau and Treg stabilises. Tumour surveillance is strong, at a higher GVHD risk.

The steepness of the NK response also matters. A Hill coefficient above 1 makes the response switch-like, while n = 1 gives smoother and more stable dynamics.

![phase plane](figures/fig8_nk_hill_phase_plane.png)

## Run

```bash
pip install numpy scipy matplotlib
python fig7_fixed_nk_levels.py      # each script shows its figure and saves it to figures/
```
