# Elastic Driving Force for Abnormal Grain Growth

![model](https://img.shields.io/badge/model-exact%20Lamé%20solution-blue)
![validated](https://img.shields.io/badge/simulation%20vs%20theory-within%201%25-success)
![python](https://img.shields.io/badge/code-Python-orange)

When a polycrystal is strained, an elastically **soft** grain stores less energy than its
**stiffer** neighbours. If the soft grain grows, the stored elastic energy of the body falls,
and this energy release can overcome the cost of the extra grain-boundary area.
This repository gives an exact analytical criterion for when that happens, the
**critical strain** above which a soft grain grows abnormally, and compares it with
critical strains measured in simulations for 80 combinations of grain-boundary energy and
elastic mismatch: **they agree within 1 %**.

<p align="center"><img src="docs/figures/critical_strain_3d.gif" width="62%"></p>
<p align="center"><em>Critical strain for abnormal growth of the soft grain against grain-boundary energy γ and stiffness ratio: analytical surface, simulations as white dots.</em></p>

## Model

<p align="center"><img src="docs/figures/model.png" width="42%"></p>

A circular soft grain **β** (radius $R$, Young's modulus $E_β$) sits inside a stiffer grain
**α** (outer radius $R_α$, $E_α > E_β$). The outer boundary is given an equibiaxial strain $ε$;
both grains share the Poisson's ratio $ν$ and are in plane strain.

**Elasticity (Lamé solution).** The radial displacement is

```math
\Large u_β(r) = B\,r \quad (r < R), \qquad u_α(r) = C\,r + \frac{D}{r} \quad (R < r < R_α)
```

with $u$ and the radial stress continuous at $r = R$ and $u_α(R_α) = ε R_α$.
This gives a closed-form stored energy per unit length,

```math
\Large Q(R) = \frac{\pi R_α^2}{(1+ν)(1-2ν)} \Big[ Q_α + Q_β \Big]
```

```math
\Large Q_α = E_α a_α^2 \big(1 - x^2\big)\big(1 + (1-2ν)\zeta^2 x^2\big), \qquad Q_β = E_β a_β^2 x^2
```

```math
\Large x = \frac{R}{R_α}, \qquad \zeta = \frac{ΔE}{(1-2ν)E_α + E_β}
```

```math
\Large a_α = \frac{\big((1-2ν)E_α + E_β\big)\, ε}{(1-2ν)E_α + E_β + ΔE\, x^2}, \qquad
a_β = \frac{2(1-ν)E_α\, ε}{(1-2ν)E_α + E_β + ΔE\, x^2}
```

where $ΔE = E_α - E_β$.

**Growth criterion.** With grain-boundary energy $γ$, the total energy is
$E_{tot}(R) = Q(R) + 2\pi R γ$. The soft grain grows when growth lowers $E_{tot}$:

```math
\Large \frac{dQ}{dR} + 2\pi γ < 0
```

Since $Q \propto ε^2$, the threshold defines a **critical strain**

```math
\Large ε_c = \sqrt{\frac{2\pi γ}{\left| dQ/dR \right|_{ε = 1}}}
```

which has the closed form

```math
\Large ε_c = \Big((1-2ν)E_α + E_β + ΔE\,x^2\Big)
\sqrt{\frac{(1+ν)(1-2ν)\,γ}{2(1-ν)\,E_α\,ΔE\,\big((1-2ν)E_α + E_β\big)\,R}}
```

## Analytical solution

The complete derivation is in **[docs/analytical_solution.md](docs/analytical_solution.md)**.
It covers equilibrium, the boundary conditions, the Lamé constants, the stress fields, the
stored energy, the exact energy release rate $dQ/dR$, and the closed-form critical strain.

<p align="center"><img src="docs/figures/analytical_fields.png" width="90%"></p>
<p align="center"><em>Analytical displacement and stresses across the two grains (E<sub>α</sub>/E<sub>β</sub> = 1.7, ε = 0.3 %): the soft grain β strains more than a uniform field and carries a lower stress.</em></p>

## Validation

<p align="center"><img src="docs/figures/validation.png" width="62%"></p>

| check | result |
|---|---|
| closed form vs an independent numerical Lamé solve (3 stiffness ratios, 41 sizes) | agree to **6 × 10⁻¹⁶** |
| closed-form $ε_c$ vs $ε_c$ from the numerical derivative of $Q$ | agree to **2 × 10⁻⁹** |
| homogeneous limit $E_α = E_β$ | equals the uniform-strain energy $\pi R_α^2 E ε^2 / ((1+ν)(1-2ν))$ exactly |
| scaling $ε_c \propto \sqrt{γ}$ | $ε_c(4γ) / ε_c(γ) = 2.0000$ |

## Results

Parameters: aluminium-like soft grain, $E_β = 70.5$ GPa, $ν = 0.34$, matrix-grain radius
$R_α = 3.2$ µm, soft-grain size $R_0 = 400$ nm.

### Simulation vs analytical

<p align="center"><img src="docs/figures/simulation_vs_analytical.png" width="62%"></p>

<p align="center"><img src="docs/figures/parity.png" width="52%"></p>

| 80 simulated cases (γ = 0.075–4.45 J/m², $E_α/E_β$ = 1.1–2.0) | difference from theory |
|---|---|
| mean | −0.50 % |
| root mean square | 0.57 % |
| largest | 1.05 % |

- The simulations follow the analytical curves over the whole range: critical strains from
  0.08 % to 2.5 %, a factor of 30.
- A **larger elastic mismatch** lowers the critical strain sharply. Near $E_α ≈ E_β$ there is
  almost no driving force and $ε_c$ diverges.
- A **higher grain-boundary energy** raises it as $\sqrt{γ}$.
- For typical metals ($γ ≈ 0.25$–$0.5$ J/m², stiffness ratios 1.3–2) the critical strain is
  about **0.16–0.46 %**, within the elastic range, so elastic anisotropy alone can select
  grains for abnormal growth.

<p align="center"><img src="docs/figures/critical_strain_3d.png" width="62%"></p>

### Energy landscape

<p align="center"><img src="docs/figures/energy_vs_size.png" width="62%"></p>

Total energy change relative to the starting size $R_0$ ($E_α/E_β = 1.7$, $γ = 0.5$ J/m²,
$ε_c = 0.28$ %):

- **below** $ε_c$ the energy rises with $R$: the soft grain shrinks back;
- **at** $ε_c$ the energy is flat at $R_0$: the threshold;
- **above** $ε_c$ the energy falls steeply: the soft grain grows abnormally, and the drive
  becomes stronger as it grows.

## Run

```bash
pip install -r requirements.txt
python scripts/make_figures.py
```

This writes every figure to `docs/figures/` and the comparison table to `results/`, and
prints the validation numbers and the simulation-vs-theory statistics.

## Files

| path | contents |
|---|---|
| `src/grain_energy.py` | Lamé constants, stress fields, stored energy $Q(R)$, exact $dQ/dR$, closed-form critical strain, numerical Lamé check |
| `docs/analytical_solution.md` | full step-by-step derivation |
| `scripts/make_figures.py` | figures, validation and simulation comparison |
| `results/simulated_critical_strain.csv` | critical strains measured in the simulations |
| `results/simulation_vs_analytical.csv` | simulation, analytical and difference for all 80 cases |
| `results/validation.csv` | closed form vs numerical solution |

## Author

Tariq Ali, Computational Materials Science Lab, School of Materials Science and Engineering,
Kookmin University, Seoul.
