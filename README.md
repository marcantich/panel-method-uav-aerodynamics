<div align="center">

# From airfoil to aircraft: panel method, lifting line and UAV flight mechanics

**2D vortex panel method → Prandtl lifting line with horizontal tail → trim, propeller slipstream and static stability of a 120 kg twin-prop UAV**

Master's in Aeronautical Engineering (MUEA) · UPC – ESEIAAT · *Aerodynamics, Flight and Orbital Mechanics* (AMVO), assignment NA2

![MATLAB](https://img.shields.io/badge/MATLAB-R2025b-e16737)
![Verified](https://img.shields.io/badge/verified-exact%20cylinder%20%C2%B7%20two%20trim%20methods-success)

<img src="figures/SD7062_alpha_sweep.gif" width="860" alt="Pressure field and streamlines around the SD7062 for an angle-of-attack sweep">

*Pressure field and streamlines around the SD7062 rebuilt from the panel solution, α from −4° to 10°.*

</div>

---

## Bottom-up approach

```
 Part 1 ─ airfoil (2D)                         Part 2 ─ aircraft (3D)
 ┌───────────────────────────┐   a0, αL0,   ┌──────────────────────────────────────────┐
 │ constant-strength vortex  │   x_ac, Cm_ac│ lifting line: 256 horseshoes on the wing │
 │ panels + Kutta condition  │ ───────────► │ + 128 on the tail, mutual interference   │
 │ SD7062 (wing), NACA 0012  │              │ Task 1: wing twist for minimum drag      │
 │ (tail), Kármán–Tsien      │              │ Task 2: trim (α, i_h), static margin     │
 └───────────────────────────┘              │ Task 3: propeller slipstream (BEMT data) │
                                            └──────────────────────────────────────────┘
```

Every step is checked with an independent method: the exact circular cylinder, mesh-convergence studies, and two different trim algorithms.

## Part 1: airfoils with the vortex panel method

| | SD7062 (wing) | NACA 0012 (tail) |
|---|---:|---:|
| Lift slope a₀ [rad⁻¹] | 6.795 (8 % above 2π, thickness effect) | 6.753 |
| Zero-lift angle α<sub>L0</sub> | −4.135° | ≈ 0° |
| Aerodynamic centre x<sub>ac</sub>/c | 0.266 | 0.266 |
| C<sub>m,ac</sub> | −0.085 | ≈ 0 |
| Critical Mach at α = 0°, 4°, 8° | 0.597, 0.506, 0.419 | |

- **Verification:** the circular cylinder is reproduced with lift error < 0.6 % and spurious drag ~10⁻⁵; the error decays as 1/N, as expected for constant-strength panels. N = 256 is within 1 % of the finest mesh.
- **Compressibility:** at α = 4° the SD7062 lift grows 24 % from M = 0 to M<sub>cr</sub> with Kármán–Tsien (more than with Prandtl–Glauert). The UAV cruises at M ≈ 0.11, far below M<sub>cr</sub>.

<p align="center"><img src="figures/SD7062_flow_alpha4.png" width="860" alt="SD7062 at 4 degrees: pressure field, streamlines and surface pressure"></p>

> **New in this repo:** [flowFieldCSV.m](matlab/flowFieldCSV.m) evaluates the velocity induced by the solved vortex panels at any point of the plane, V = Q<sub>∞</sub> + Σ γ<sub>j</sub> v<sub>j</sub>(P), with the same panel-induction formulas as the influence matrix. It is checked against the surface C<sub>p</sub> of the solver: max |ΔC<sub>p</sub>| = 1.2·10⁻² between 2 % and 95 % of the chord, at 10⁻⁴ c from the wall.

## Part 2: the UAV

Wing b = 4.50 m, S = 2.25 m², AR = 9, taper 0.56 (SD7062) · horizontal tail S = 0.40 m² on booms (NACA 0012) · m = 120 kg · cruise V = 36 m/s · two propellers R = 0.40 m.

| Task | Result |
|---|---|
| **1. Wing twist** | Optimum for minimum total drag (induced + viscous) θ<sub>t</sub> = −1.54°, e = 0.990, 0.43 % less wing drag than untwisted. Max-Oswald criterion: −1.77°, practically the same performance: the optimum is flat |
| **2. Trim** | α = 3.57°, i<sub>h</sub> = 3.09°. The semi-analytical linear method and the iterative method agree to 10⁻⁵ deg. **Static margin 29.7 % MAC** |
| **3. Slipstream** | The wake raises the dynamic pressure on 40 % of the wing: α → 3.34°, i<sub>h</sub> → 3.25°. T = 33.1 N per propeller at 4473 rpm, **2.81 kW**, η<sub>p</sub> = 0.85. D = 66.2 N, **L/D = 17.8** |
| **Stability with slipstream** | Static margin 29.7 % → 27.9 %, neutral point 9 mm forward (higher wing lift slope and downwash gradient). Still clearly stable |

<p align="center">
<img src="figures/part2/Task3_spanwise_loading.png" width="47%" alt="Spanwise loading with and without slipstream">
<img src="figures/part2/Task1_drag_vs_twist.png" width="47%" alt="Drag vs twist">
</p>
<p align="center">
<img src="figures/part2/Task3_stability.png" width="47%" alt="Cm vs alpha with slipstream">
<img src="figures/part2/Task3_power_loop.png" width="47%" alt="Power loop">
</p>

**Model limits:** inviscid sections (no stall, no C<sub>l,max</sub>; valid for 0° ≤ α ≤ 8°); propeller normal force, tail immersion in the wakes and thrust/drag moments are not modelled. The propeller normal force, ahead of the CG, would reduce the margin further.

## Run it

```matlab
>> cd matlab
>> testCylinder      % verification against the exact cylinder
>> main              % Part 1: both airfoils, convergence, compressibility -> airfoilData.mat
>> main_Part2        % Part 2: twist, trim, slipstream, stability
>> cd ..; addpath tools; make_readme_figures    % every figure and the GIF of this README
```

```
matlab/              solver (≈ 50 functions, one per step) + airfoil node files
figures/part1, part2 figures of the report
tools/               README figure generation
```

## Authors

Team 13: **Marc Antich Climent**, Pablo Urioste Alarcón, Martí Esquerda Pujol, Iván Aguilar Vázquez — UPC-ESEIAAT, 2026.
