# Mathematical Modeling

**Universidad Nacional de Colombia · Faculty of Engineering · Bogotá · 2025-II**

How far does a pressure pulse move a diaphragm? Where does the solute go when three tanks recirculate their contents? How quickly can a hot boundary affect the center of a copper plate?

These questions come from two projects for the *Modelación Matemática* course. The first uses ordinary differential equations to track a few coupled state variables. The second uses partial differential equations to resolve transport in space and time. The models below connect each physical balance to its numerical implementation and give checks you can repeat.

| Microjet actuator | Viscous Burgers equation | Composite plate |
|:---:|:---:|:---:|
| ![Diaphragm displacement over time under the same pulse, with nonlinear stiffness and damping scaled by 0×, 1×, 10× and 100×](figures/ode/microjet/nonlinear-response.png) | ![Numerical velocity surface over position and time at viscosity 0.04](figures/pde/burgers/nu-0.04/numerical-3d.png) | ![Temperature field across a brass–copper plate after 1,000 seconds](figures/pde/heat-conduction/nonlinear/comparison/brass-copper-1000s-temperature.png) |
| [Mechanical response](#case-1-microjet-actuator) | [Advection and diffusion](#case-1-viscous-burgers-equation) | [Heat transfer across an interface](#23-composite-plate-with-convection-and-radiation) |

[Overview](#overview) · [ODEs](#ordinary-differential-equations) · [PDEs](#partial-differential-equations) · [Rust](#additional-examples) · [Run the models](#installation--usage) · [Legacy reports](#academic-reports-legacy) · [Authors](#authors--contributions)

## Overview

| Problem | Unknowns | Numerical method | Implementation |
|---|---|---|---|
| Microjet actuator | Displacement, velocity, pressure | Classical fourth-order Runge–Kutta (RK4) | [Notebook](ode/microjet_actuator.ipynb) |
| Three interconnected tanks | Dissolved concentrations and solid residues | Forward Euler and RK4 with a solubility constraint | [Python](ode/interconnected_tanks.py) |
| Viscous Burgers equation | Velocity $u(x,t)$ | Centered differences and semi-implicit Crank–Nicolson | [Notebook](Pde/burgers_equation.ipynb) |
| Steady conduction | Temperature $T(x,y)$ | Gauss–Seidel, direct linear solve and Fourier series | [Notebook, part 1](Pde/heat-conduction/steady_and_transient.ipynb) |
| Transient conduction | Temperature $T(x,y,t)$ | Crank–Nicolson with an oscillating source and mixed boundaries | [Notebook, part 2](Pde/heat-conduction/steady_and_transient.ipynb) |
| Composite plate | Temperature in two materials | Harmonic face conductivity and Crank–Nicolson with frozen radiation coefficient | [Python](Pde/heat-conduction/nonlinear_transient.py) |
| Free fall | Height and impact time | Quadratic trajectory and Aberth root finding | [Rust](rust/free-fall/src/main.rs) |

The [figure collection](figures/) includes simulation outputs, system diagrams and selected experiments from the original reports. In the Spanish plot labels, *tiempo* means time, *posición* means position and *error absoluto* means absolute error.

## Ordinary Differential Equations

### Case 1: Microjet actuator

A diaphragm compresses gas in a chamber of volume $V=A(H-y)$. Rising pressure opposes the diaphragm's motion and drives gas through the outlet slot.

<table>
  <tr>
    <td width="25%" align="center"><img src="figures/ode/microjet/schematic.png" alt="Chamber, outlet slot, diaphragm, spring and damper" width="155"></td>
    <td width="75%"><img src="figures/ode/microjet/pulse-3s.png" alt="Displacement, velocity and chamber pressure during the three-second pulse experiment"></td>
  </tr>
  <tr>
    <td align="center">Actuator geometry</td>
    <td align="center">Velocity and pressure peak before maximum displacement (red line).</td>
  </tr>
</table>

The [notebook](ode/microjet_actuator.ipynb) couples displacement $y$, velocity $v$ and absolute pressure $p$ through the diaphragm area $A=d_1^2$ and slot flow $Q$:

```math
\begin{aligned}
\dot y &= v,\\
m\dot v &= F(t)-A(p-p_{\mathrm{ext}})-mg
           -k_1y-k_2y|y|-c_1v-c_2v|v|,\\
\dot p &= \frac{pv}{H-y}-\frac{pQ}{V},\qquad
Q=\frac{wh^3}{12\mu L}(p-p_{\mathrm{ext}}).
\end{aligned}
```

At fixed pressure difference, doubling the slot gap $h$ increases flow eightfold. The [full phase portrait](figures/ode/microjet/phase-displacement-velocity.png) includes the diaphragm settling under gravity before the pulse begins at 1 s. RK4 with $\Delta t=10^{-5}$ s predicts a **peak displacement of 32.64 mm at 1.593 s**.

| Multiplier applied to $k_2$ and $c_2$ | 0 | 1 | 10 | 100 |
|---|---:|---:|---:|---:|
| Peak displacement (mm) | [49.70](figures/ode/microjet/nonlinear-x0.png) | [32.64](figures/ode/microjet/pulse-3s.png) | [18.59](figures/ode/microjet/nonlinear-x10.png) | [8.12](figures/ode/microjet/nonlinear-x100.png) |

### Case 2: Three interconnected tanks

The three perfectly mixed tanks hold constant volumes of 1.0, 1.2 and 1.5 m³. Each outlet carries its tank's concentration $c_i$, while external streams supply solute at rates $Q_js_j$. The [script](ode/interconnected_tanks.py) balances incoming and outgoing mass:

| Flow network | Forced response over 80 hours |
|:---:|:---:|
| ![Inlets, recirculation and outlet flow fractions](figures/ode/tanks/schematic.png) | ![RK4 concentration histories under periodic forcing](figures/ode/tanks/forced-rk4.png) |

```math
\begin{aligned}
V_1\dot c_1 &= Q_0s_0+Q_1s_1+\tfrac12 Q_Bc_2+\tfrac34 Q_Cc_3-Q_Ac_1,\\
V_2\dot c_2 &= Q_2s_2+\tfrac34 Q_Ac_1-Q_Bc_2,\\
V_3\dot c_3 &= \tfrac14 Q_Ac_1+\tfrac12 Q_Bc_2-(Q_3+Q_C)c_3.
\end{aligned}
```

[Forward Euler](figures/ode/tanks/forced-euler.png) and [RK4](figures/ode/tanks/forced-rk4.png) start at $(20,5,0)$ kg/m³ with one-second steps. Without incoming solute, [concentrations decay](figures/ode/tanks/homogeneous-rk4.png). With periodic forcing, recirculation smooths the 20- and 30-minute inlet oscillations.

**Mass check:** internal transfers cancel when the balances are summed. Precipitation and redissolution preserve $V_ic_i+R_i$, where $R_i$ is solid residue. At 25 °C, both runs stay below the fitted solubility limit of 2,010 kg/m³.

## Partial Differential Equations

### Case 1: Viscous Burgers equation

Nonlinear advection steepens the velocity profile while viscosity smooths it:

```math
u_t+u\,u_x=\nu u_{xx},\qquad 0\le x\le 1,\quad 0.1\le t\le 0.5.
```

The [notebook](Pde/burgers_equation.ipynb) uses `u_analitica` for the initial profile and both boundaries. Crank–Nicolson uses centered differences and freezes the advecting velocity at step $n$:

```math
\mathcal L_n=\nu D_{xx}-\mathrm{diag}(u^n)D_x,
\qquad
\left(I-\frac{\Delta t}{2}\mathcal L_n\right)u^{n+1}
=\left(I+\frac{\Delta t}{2}\mathcal L_n\right)u^n+b^n.
```

The vector $b^n$ collects boundary contributions at both time levels.

| Computed velocity, $\nu=0.04$ | Absolute difference from the reference |
|:---:|:---:|
| ![Velocity over position and time](figures/pde/burgers/nu-0.04/numerical.png) | ![Discrepancy moving into the domain](figures/pde/burgers/nu-0.04/absolute-error.png) |

The bright band follows the moving profile. The discrepancy vanishes at the prescribed endpoints.

| $\nu$ | $\Delta x$ | $\Delta t$ | Maximum absolute difference | Time profiles |
|---:|---:|---:|---:|---|
| 0.02 | 0.010 | 0.0010 | 0.05346 | [View profiles](figures/pde/burgers/nu-0.02/error-profiles.png) |
| 0.04 | 0.005 | 0.0005 | 0.07682 | [View profiles](figures/pde/burgers/nu-0.04/error-profiles.png) |
| 0.10 | 0.001 | 0.0010 | 0.11141 | [View profiles](figures/pde/burgers/nu-0.1/error-profiles.png) |

To isolate time resolution, compare [Δt = 0.1 s](figures/pde/burgers/nu-0.1/dt-0.1/absolute-error.png) and [Δt = 0.001 s](figures/pde/burgers/nu-0.1/absolute-error.png) at $\nu=0.1$, $\Delta x=0.001$.

<details>
<summary><strong>Why the discrepancy persists under refinement</strong></summary>

SciPy normalizes `erf` differently from the report. With $a=\sqrt{\pi}/2$, $z=x/\sqrt{4\nu t}$ and $M=1$, the notebook evaluates

```math
D=\frac{2}{e^{M/(2\nu)}-1}+a\left[1-a\mathrm{erf}(z)\right],
\qquad
u_{\mathrm{ref}}=\sqrt{\frac{4\nu}{\pi t}}\,\frac{e^{-z^2}}{D}.
```

The Cole–Hopf velocity is $-2\nu\,\partial_x\log D=a^2u_{\mathrm{ref}}$. The reference therefore has advection coefficient $\pi/4$, while the solver uses 1. The plotted difference includes this mismatch alongside discretization error.

</details>

### Case 2: Heat conduction

All three experiments use a 1 m × 1 m plate.

#### 2.1 Steady conduction in a square plate

The right edge is held at 450 K and the others at 300 K. On a square grid, $\nabla^2 T=0$ gives the five-point stencil

```math
T_{i,j}=\tfrac14\left(T_{i-1,j}+T_{i+1,j}+T_{i,j-1}+T_{i,j+1}\right).
```

Each interior temperature equals the average of its four neighbors. Gauss–Seidel uses updated values within each sweep. The [notebook](Pde/heat-conduction/steady_and_transient.ipynb) compares Gauss–Seidel and a direct solve against the Fourier series

```math
T(x,y)=300+150\sum_{n=1,3,5,\ldots}
\frac{4}{n\pi}\frac{\sinh(n\pi x)}{\sinh(n\pi)}\sin(n\pi y).
```

![Direct finite-difference solution, truncated Fourier series and mesh-dependent discrepancy](figures/pde/heat-conduction/steady/numerical-analytical-error.png)

**Center check:** symmetry predicts $(450+3\times300)/4=337.5$ K. [Gauss–Seidel](figures/pde/heat-conduction/steady/gauss-seidel.png) gives **337.499997 K** after 4,315 sweeps.

The plot uses $\sqrt{\sum e_{ij}^2}/N_{\mathrm{interior}}$, which differs from RMS error. The dashed $O(h^2)$ line shows a reference slope.

#### 2.2 Transient conduction with an oscillating source

The copper plate starts at 27 °C. The right edge follows $T(1,y,t)=130+50\sin(2\pi t)$ °C. The other edges are insulated.

```math
\frac{\partial T}{\partial t}=\kappa\nabla^2 T+\frac{G(x,y,t)}{\rho c_p},
\qquad \kappa=1.1\times10^{-4}\ \mathrm{m^2/s}.
```

The source alternates between heating and cooling around $(0.3,0.7)$ m, with $r^2=(x-0.3)^2+(y-0.7)^2$:

```math
G=G_0\,\frac{r^2+2\sigma}{2\pi\sigma^6}
   \exp\left(-\frac{r^2}{2\sigma^2}\right)\sin(2\pi t).
```

The [notebook](Pde/heat-conduction/steady_and_transient.ipynb) uses $\sigma=0.07$ and raises $G_0$ from 2.5 to 5000 for visibility. Crank–Nicolson evaluates $G/(\rho c_p)$ at midstep, with $\rho c_p=8960\times385$ J/(m³ K). Dividing by volumetric heat capacity converts the source from W/m³ to K/s.

| Temperature after two forcing periods | Sensors along the horizontal midline |
|:---:|:---:|
| ![Hot right edge and cool spot at the source](figures/pde/heat-conduction/transient/temperature.png) | ![Two sensors remain near ambient temperature](figures/pde/heat-conduction/transient/sensors.png) |

**Why do two traces overlap?** After 2 s, heat from the right edge has diffused roughly $\sqrt{\kappa t}=1.5$ cm, less than one grid interval. The center and left sensors remain near 27 °C.

To reproduce these plots, change `dt` from 0.1 to 0.05 s in the transient cell.

#### 2.3 Composite plate with convection and radiation

Two materials meet at $x=0.5$ m. Both faces of the 20 mm plate lose heat to air at 300 K:

```math
\rho c_p\delta\,T_t
=\nabla\cdot(k\delta\nabla T)
-2h_c(T-T_\infty)-2\varepsilon\sigma_{\mathrm{SB}}(T^4-T_\infty^4).
```

Heat enters from the right. The upper-left edge stays at 350 K. The left and lower-left edges exchange heat with air; the remaining edges are insulated.

The [solver](Pde/heat-conduction/nonlinear_transient.py) uses the harmonic mean $k_f=2k_Lk_R/(k_L+k_R)$ for a shared interface flux. Freezing the radiation coefficient, $(T^{n+1})^4\approx(T^n)^3T^{n+1}$, keeps each time step linear.

| Steel and aluminum | Brass and copper |
|:---:|:---:|
| ![Steel–aluminum plate at 1,000 s](figures/pde/heat-conduction/nonlinear/comparison/steel-aluminum-1000s-temperature.png) | ![Brass–copper plate at 1,000 s](figures/pde/heat-conduction/nonlinear/comparison/brass-copper-1000s-temperature.png) |
| [Sensor histories](figures/pde/heat-conduction/nonlinear/comparison/steel-aluminum-1000s-sensors.png) · peak **947 K** | [Sensor histories](figures/pde/heat-conduction/nonlinear/comparison/brass-copper-1000s-sensors.png) · peak **837 K** |

Copper spreads heat farther into the plate. The color scales differ. The aluminum peak exceeds its melting point (≈933 K), where the model's assumption of a solid plate breaks down.

**Run settings:** the [default](figures/pde/heat-conduction/nonlinear/steel-aluminum-1s-temperature.png) applies 20 MW/m² for 1 s. Both comparisons use `qdot = -2e6` W/m², `dt = 0.5` s and `t_final = 1000` s. For brass and copper, replace the default $(k,\rho,c_p)$ values in `main()` with $(85.1,8510,379)$ and $(398,8930,385)$ respectively, in SI units.

**Equilibrium check:** set `qdot = 0` and `T_top_left = T0 = Tinf = 300`. Every node should stay at 300 K. Cooling along an insulated edge would indicate artificial heat loss.

## Additional Examples

### Free fall in Rust

The [Rust example](rust/free-fall/src/main.rs) models vertical motion with constant signed acceleration $g$ and no drag. Ground impact occurs when

```math
z(t)=z_0+w_0t+\tfrac12gt^2=0.
```

The program passes the polynomial coefficients to `aberth`, selects the larger real root for these three cases, and samples the trajectory every 0.01 s with Plotters. The last plotted sample can precede the exact impact time.

| Trajectory | $z_0$ (m) | $w_0$ (m/s) | $g$ (m/s²) | Impact (s) |
|---|---:|---:|---:|---:|
| [E1](figures/free-fall/E1.png) | 0.4077 | −2.00 | −9.81 | 0.1492 |
| [E2](figures/free-fall/E2.png) | 1.6308 | −4.00 | −9.81 | 0.2985 |
| [E3](figures/free-fall/E3.png) | 2.0000 | −1.83 | −1.674 | 0.8001 |

E2 doubles the initial speed and quadruples the height of E1. Substituting $2t$ into the second trajectory gives $z_2(2t)=4z_1(t)$, so the impact time must double. This provides a direct check on the root finder.

## Installation & Usage

**Python** · From the repository root, create a virtual environment (tested with Python 3.13):

```bash
python -m venv .venv
```

Activate it with `source .venv/bin/activate` (macOS/Linux) or `.\.venv\Scripts\Activate.ps1` (PowerShell).

```bash
python -m pip install numpy scipy matplotlib jupyterlab
jupyter lab
```

Open the notebooks in JupyterLab or run either script from an activated terminal:

```bash
python ode/interconnected_tanks.py
python Pde/heat-conduction/nonlinear_transient.py
```

**Burgers notebook:** `graficatemp` expects three times. Replace the single-time calls in the `E1` and `E3` profile cells with the corresponding line:

```python
graficatemp(x1, t1, E1, 0.2, 0.3, 0.4)
graficatemp(x3, t3, E3, 0.2, 0.3, 0.4)
```

**Rust** · With Rust 1.85+ and Cargo, run:

```bash
cd rust/free-fall
cargo run --locked
```

Rust writes `E1.png`–`E3.png` locally. Python displays plots interactively. The `overleaf/` folders contain archived figures.

## Academic Reports (Legacy)

The two Spanish-language reports document the original submissions for the second semester of 2025 at Universidad Nacional de Colombia, Faculty of Engineering, Bogotá.

| Report | Submission | Topics |
|---|---|---|
| [Modelación Basada en EDO](Docs/ode-report.pdf) | September 29, 2025 | Microjet actuator and interconnected tanks |
| [Modelación con EDP](Docs/pde-report.pdf) | October 27, 2025 | Burgers equation and heat conduction |

> [!IMPORTANT]
> The PDFs preserve the academic work as submitted, with minor editorial and privacy edits. Subsequent changes to boundary conditions, source scaling and material parameters affect the results. Use the current source files and the run settings above when reproducing the figures. In particular, the original heat-transfer plots and conclusions may differ from the revised simulations.

## Authors & Contributions

The division of work below follows the contribution statements in both reports.

| Author | Ordinary differential equations | Partial differential equations |
|---|---|---|
| **Miguel Ángel Alvarado Senejoa** | Microjet actuator: analysis, implementation, report writing and post-processing. | Burgers equation: analysis, implementation, report writing and post-processing. Also contributed to post-processing for the composite plate (original report §2.3). |
| **David Esteban Pinzón Basto** | Interconnected tanks: analysis, implementation, report writing and post-processing. | Heat conduction: analysis, implementation, report writing and post-processing for the steady, transient and composite plate models. |

## Repository Revisions

The repository was reorganized in December 2026 to improve readability, documentation and reproducibility.

The main revisions include:

- Standardized file and directory naming.
- Organization of simulation results and figures by model and experiment.
- Revised boundary condition implementation for prescribed temperatures, insulated edges and imposed heat fluxes.
- Updated thermophysical parameters and volumetric heat-source scaling.
- Revised convection and radiation terms for the composite plate.
- Improved visualization of numerical results and comparisons between simulations.
