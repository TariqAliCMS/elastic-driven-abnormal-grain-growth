# Analytical Solution

Full derivation of the stored elastic energy of a soft grain inside a stiff grain, and of the
critical strain for its abnormal growth. Every result below is implemented in
[`src/grain_energy.py`](../src/grain_energy.py) and checked numerically in
[`scripts/make_figures.py`](../scripts/make_figures.py).

<p align="center"><img src="figures/model.png" width="42%"></p>

## 1. Problem

A circular grain **β** of radius $R$ and Young's modulus $E_β$ sits at the centre of a grain
**α** of outer radius $R_α$ and modulus $E_α > E_β$. Both have Poisson's ratio $ν$ and are in
plane strain. The outer boundary is displaced radially by an equibiaxial strain $ε$.

## 2. Equilibrium

The problem is axisymmetric, so the only displacement is radial, $u(r)$. The strains are

```math
\Large ε_{rr} = \frac{du}{dr}, \qquad ε_{θθ} = \frac{u}{r}
```

and the plane-strain stresses are

```math
\Large σ_{rr} = \frac{E}{(1+ν)(1-2ν)}\Big[(1-ν)ε_{rr} + ν ε_{θθ}\Big], \qquad
σ_{θθ} = \frac{E}{(1+ν)(1-2ν)}\Big[ν ε_{rr} + (1-ν) ε_{θθ}\Big]
```

Radial equilibrium, $dσ_{rr}/dr + (σ_{rr} - σ_{θθ})/r = 0$, reduces to

```math
\Large \frac{d}{dr}\left[\frac{1}{r}\frac{d(r u)}{dr}\right] = 0
\quad\Longrightarrow\quad u = C r + \frac{D}{r}
```

## 3. Displacement in each grain

The displacement must stay finite at $r = 0$, so the $1/r$ term vanishes in the inner grain:

```math
\Large u_β(r) = B\,r \quad (0 \le r < R), \qquad u_α(r) = C\,r + \frac{D}{r} \quad (R < r \le R_α)
```

The stresses are then

```math
\Large σ^β_{rr} = σ^β_{θθ} = \frac{E_β\,B}{(1+ν)(1-2ν)}
```

```math
\Large σ^α_{rr} = \frac{E_α\,C}{(1+ν)(1-2ν)} - \frac{E_α}{1+ν}\frac{D}{r^2}, \qquad
σ^α_{θθ} = \frac{E_α\,C}{(1+ν)(1-2ν)} + \frac{E_α}{1+ν}\frac{D}{r^2}
```

The inner grain is under uniform equibiaxial stress. In the outer grain, a $1/r^2$ term
adds to the radial stress and subtracts from the hoop stress.

## 4. Boundary conditions

Three conditions fix $B$, $C$ and $D$:

```math
\Large \text{continuous displacement at } r = R: \quad B R = C R + \frac{D}{R}
```

```math
\Large \text{continuous radial traction at } r = R: \quad σ^β_{rr}(R) = σ^α_{rr}(R)
```

```math
\Large \text{applied strain at } r = R_α: \quad C R_α + \frac{D}{R_α} = ε R_α
```

## 5. Constants

Define

```math
\Large ΔE = E_α - E_β, \qquad x = \frac{R}{R_α}, \qquad
\zeta = \frac{ΔE}{(1-2ν)E_α + E_β}
```

Solving the three linear equations gives

```math
\Large C = a_α = \frac{\big((1-2ν)E_α + E_β\big)\,ε}{(1-2ν)E_α + E_β + ΔE\,x^2}
```

```math
\Large B = a_β = \frac{2(1-ν)E_α\,ε}{(1-2ν)E_α + E_β + ΔE\,x^2}
```

```math
\Large D = \zeta\, a_α R^2
```

Since $E_β < E_α$, we have $a_β > ε$: the soft grain strains **more** than the applied
strain, and the stiff grain around it carries less.

<p align="center"><img src="figures/analytical_fields.png" width="90%"></p>
<p align="center"><em>Analytical displacement and stresses for E<sub>α</sub>/E<sub>β</sub> = 1.7, R = R<sub>α</sub>/8, ε = 0.3 %.
The soft grain β (shaded) deforms more than a uniform strain would give, and carries a lower, uniform stress. The hoop stress jumps at the interface, and both stresses relax to the far-field value.</em></p>

## 6. Stored elastic energy

The stored energy per unit length equals the work done by the boundary traction:

```math
\Large Q = \frac{1}{2}\oint σ_{rr}(R_α)\, u(R_α)\, ds = \pi R_α^2\, ε\, σ^α_{rr}(R_α)
```

Substituting the constants gives the closed form

```math
\Large Q(R) = \frac{\pi R_α^2}{(1+ν)(1-2ν)} \Big[ Q_α + Q_β \Big]
```

```math
\Large Q_α = E_α a_α^2 \big(1 - x^2\big)\big(1 + (1-2ν)\zeta^2 x^2\big), \qquad Q_β = E_β a_β^2 x^2
```

Check: for $E_α = E_β = E$, $\zeta = 0$ and $a_α = a_β = ε$, so
$Q = \pi R_α^2 E ε^2 / ((1+ν)(1-2ν))$, the energy of a uniformly strained disc.

## 7. Energy release on growth

Differentiating $Q$ with respect to the soft-grain radius gives the exact release rate

```math
\Large \frac{dQ}{dR} = -\,\frac{4\pi\,(1-ν)\,E_α\,ΔE\,\big((1-2ν)E_α + E_β\big)\,R\,ε^2}
{(1+ν)(1-2ν)\,\big((1-2ν)E_α + E_β + ΔE\,x^2\big)^2}
```

This is negative whenever $E_α > E_β$: growing the soft grain always lowers the stored energy.

## 8. Growth criterion

With grain-boundary energy $γ$ per unit area, the total energy is
$E_{tot} = Q(R) + 2\pi R γ$. The soft grain grows when

```math
\Large \frac{dE_{tot}}{dR} = \frac{dQ}{dR} + 2\pi γ < 0
```

## 9. Critical strain

Setting $dE_{tot}/dR = 0$ and solving for $ε$ gives the critical strain in closed form:

```math
\Large ε_c = \Big((1-2ν)E_α + E_β + ΔE\,x^2\Big)
\sqrt{\frac{(1+ν)(1-2ν)\,γ}{2(1-ν)\,E_α\,ΔE\,\big((1-2ν)E_α + E_β\big)\,R}}
```

Above $ε_c$ the soft grain grows abnormally; below it, the boundary energy wins and it shrinks.

The closed form shows the scalings directly:

- $ε_c \propto \sqrt{γ}$;
- $ε_c \propto 1/\sqrt{ΔE}$ for a small mismatch, so $ε_c \to \infty$ as $E_α \to E_β$;
- $ε_c \propto 1/\sqrt{R}$ for a small grain, so larger soft grains need less strain.

## 10. Numerical checks

| check | result |
|---|---|
| constants vs a direct numerical solve of the 3 × 3 boundary-condition system | agree to 6 × 10⁻¹⁶ |
| $Q = \pi R_α^2 ε σ_{rr}(R_α)$ vs the closed form $Q(R)$ | identical |
| closed-form $dQ/dR$ vs a finite difference of $Q(R)$ | agree to 4 × 10⁻⁹ |
| closed-form $ε_c$ vs $ε_c$ from the numerical derivative | agree to 2 × 10⁻⁹ |
| displacement continuity at $r = R$, and $u(R_α) = ε R_α$ | exact |
| closed-form $ε_c$ vs 80 simulations | mean −0.50 %, largest 1.05 % |

## Functions

| function in `src/grain_energy.py` | equation |
|---|---|
| `lame_constants` | B, C, D (section 5) |
| `fields` | u, σ_rr, σ_θθ (section 3) |
| `elastic_energy` | Q(R) (section 6) |
| `release_rate_exact` | dQ/dR (section 7) |
| `critical_strain_exact` | ε_c (section 9) |
