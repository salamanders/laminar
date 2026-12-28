# Internal flow simulation

[High-res flow map (PNG)](flow.png) · [Vector graphic (SVG)](flow.svg) · [9 solved cases](results.csv) · [Solver](flow.py) · [Fine turbulent field](fine.npz) · [Parabolic stress test](parab.npz) · [No-foam field](nofoam.npz)

![Steady axisymmetric CFD of the S-curve garden hose laminar jet at 6 L/min](flow.png)

## Key results (6 L/min, 8 mm outlet)

Solved on a 48,378-triangle body-fitted axisymmetric mesh matching the exact 36 mm C2 S-curve hull, rounded hub dome, rounded vane leading edges, flush 60 mm outer bore, 19 mm foam pad, 45 mm cocktail-straw pack, 12 mm settling length, and 62 mm quintic contraction in [../laminar.scad](../laminar.scad):

| Case | Inlet profile | Reverse flow (`u < −2 mm/s`) | Min `u` | Peak into foam | Foam-in CV (90%) | Straw-end CV (90%) | Static Δp | Flow split (P1/P2/P3) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `fine` (with foam) | Turbulent (`1/6`-power) | **0.21%** | −2.9 mm/s | 46.0 mm/s | 27.5% | **0.28%** | 2,393 Pa | 11.5 / 31.1 / 57.5% |
| `nofoam` (`K = ∞`) | Turbulent (`1/6`-power) | **0.21%** | −2.9 mm/s | 58.5 mm/s | 49.0% | **0.70%** | 2,377 Pa | 11.5 / 31.1 / 57.5% |
| `parab` (stress test) | Parabolic (`2×` center core) | 4.11% | −26.2 mm/s | 64.5 mm/s | 35.5% | **0.49%** | 2,354 Pa | 16.0 / 37.7 / 46.4% |
| `fine_spokes` | Turbulent + 4-spoke drag | **0.00%** | **0.0 mm/s** | 45.5 mm/s | 26.7% | **0.28%** | 2,397 Pa | 11.4 / 31.1 / 57.5% |

### Flow sweep (turbulent inlet, baseline mesh)

| Imposed discharge | Mean exit speed (8 mm) | Reverse flow | Static Δp | Ideal 45° range (`U²/g`) |
| ---: | ---: | ---: | ---: | ---: |
| 4 L/min | 1.33 m/s | 0.00% | 1.09 kPa | 18 cm |
| 6 L/min | 1.99 m/s | 0.14% | 2.39 kPa | 40 cm |
| 8 L/min | 2.65 m/s | 0.35% | 4.18 kPa | 72 cm |

Exit speed is set by continuity (`Q / area`), not an independent CFD prediction. Static Δp spans the 18 mm inlet plane (`x = −111.9 mm`) to the 8 mm exit (`x = +75.6 mm`) with hydrostatic head removed and excludes upstream hose/valve losses. The range `U²/g` assumes equal launch/landing height with no air drag or breakup. **No air–water free surface is simulated**, and these numbers are not pressure ratings.

## Model assumptions and numerical verification

- **Equations & discretization:** [flow.py](flow.py) solves steady, incompressible, axisymmetric Navier–Stokes in cylindrical coordinates (zero swirl) using P1–P1 triangular elements with SUPG/PSPG stabilization, grad-div penalty, viscosity continuation, and damped Newton iterations (`ρ = 998.2 kg/m³`, `ν = 1.004 × 10⁻⁶ m²/s`).
- **Inlet profiles & mixing:** Default inlet uses a `1/6`-power turbulent pipe profile `(1 − r/R)^(1/6)` (center `1.26×` mean, realistic for `Re ≈ 7,000–9,500`), bracketed by a parabolic `1 − (r/R)²` profile (`2×` center core) and a blunt `1 − (r/R)⁸` profile. An effective inlet mixing viscosity (`1.2 × 10⁻⁵ m²/s` at 6 L/min, tapering to zero in the porous foam) stabilizes the high-Re shear layers; this is a mixing approximation, not a turbulence transport model.
- **Porous zones:** Foam (`K = 10⁻⁷ m²`, `β = 0.12/√K`) and cocktail straws (`d = 3.36 mm`, `φ = 0.59`, Poiseuille axial drag, strong radial cross-flow resistance, retaining-grid loss coefficient `2`) are modeled via superficial-velocity Brinkman–Darcy–Forchheimer terms rather than resolved pores/tubes.
- **What isn't resolved:** The four discrete 3D radial spokes (approximated only in `fine_spokes` via distributed viscous drag), 3D turbulence intensity, print layer roughness, seam defects, and free-jet breakup in air. The inner-90% CV measures spatial mean-velocity uniformity, not turbulence.
- **Mesh & benchmark checks:** Medium (14,292 tris), baseline (24,658 tris), and fine (48,378 tris) meshes converged to Δp = 2,392 / 2,393 / 2,393 Pa, and max intermediate-station flux error dropped from `0.57%` to **`0.28%`** (inlet/outlet balance `< 10⁻¹⁴`). The straight-pipe benchmark (`--pipe --lpm 0.5`) matched analytical Hagen–Poiseuille pressure drop to `0.39%` and the parabolic profile to `0.07%`.

## Reproduce

Requires Python 3 with NumPy and SciPy (or the optional macOS Accelerate sparse LU library compiled from [sparse.cpp](sparse.cpp) via `FLOW_LIB`):

```sh
python3 flow.py pipe.npz --pipe --lpm 0.5 --h 0.35
python3 flow.py fine.npz --h 0.56
python3 flow.py parab.npz --h 0.56 --inlet-profile parab
python3 flow.py nofoam.npz --h 0.56 --foam 0
python3 measure.py fine.npz parab.npz nofoam.npz
python3 plot.py
```

[plot.py](plot.py) outputs [flow.svg](flow.svg) using only NumPy and the Python standard library; rasterize to PNG with `sips -s format png flow.svg --out flow.png` on macOS.
