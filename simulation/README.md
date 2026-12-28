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

## Evaluating NVIDIA PhysicsNeMo vs. other fluid dynamics tools

### What [NVIDIA PhysicsNeMo](https://github.com/NVIDIA/physicsnemo) is (and my take on it)

**PhysicsNeMo** (Apache 2.0, PyTorch-native; formerly NVIDIA Modulus) is **not a traditional CFD solver**—it is a production-oriented **Physics-ML / SciML framework** for building, training, and scaling neural surrogates, neural operators, and generative/inverse physics models.

Looking closely at the repository, it is one of the best-engineered SciML codebases available:

- **Strong modern architecture catalog:** Ships ordinary `torch.nn.Module` implementations spanning grids (`FNO`, `DPOT`), unstructured mesh graphs (`MeshGraphNet`, `VFGN`), and large 3D point clouds / arbitrary query meshes (`Transolver`, `GeoTransolver`, `FLARE`, `DoMINO`, `FIGConvNet`, `GLOBE`, experimental `AeroJEPA`), alongside diffusion and active-learning workflows.
- **Real scaling infrastructure:** Rather than stopping at research prototypes, it includes GPU-native mesh utilities (`physicsnemo.mesh` for topology, spatial queries, remeshing, and differentiable deformation), `ShardTensor` domain parallelism (splitting a single high-resolution sample across multiple GPUs alongside DDP/FSDP2), and companion packages ([`physicsnemo-cfd`](https://github.com/NVIDIA/physicsnemo-cfd) for inference/benchmarking/design workflows and [`physicsnemo-curator`](https://github.com/NVIDIA/physicsnemo-curator) for scientific ETL).
- **Clear sweet spot:** Repeated industrial design-space sweeps (external vehicle aerodynamics, turbomachinery like Rotor37, data-center airflow, transient underfill dispensing) or hybrid workflows that warm-start expensive solvers. Once trained, inference runs in milliseconds and supports fast sensitivity/shape exploration and active learning.

**The catch—especially for a project like this jet:**

- **Surrogate ≠ solver:** Data-driven operators (`DoMINO`, `GeoTransolver`, `MeshGraphNet`, `FNO`) still require hundreds to thousands of high-fidelity CFD simulations upfront as training data. For a one-off or small-batch geometry where you only evaluate a dozen variants, training a surrogate costs far more compute and engineering effort than just running a numerical solver directly.
- **PINNs still hit numerical walls:** PhysicsNeMo supports equation-driven physics-informed training via `nvidia-physicsnemo[sym]` (e.g., lid-driven cavity PINNs, Darcy PINO), which avoids training data. In practice, however, pure PINNs still struggle with sharp boundary layers, multi-passage shear layers, discontinuous porous-media transitions (foam/straw interfaces), and strict mass conservation compared to a stabilized finite-element or finite-volume discretization.
- **Heavy hardware/stack footprint:** Its core value proposition targets Linux + NVIDIA CUDA GPUs (`pip install "nvidia-physicsnemo[cu13]"` / `[cu12]`). By contrast, [flow.py](flow.py) solves our 48k-triangle body-fitted axisymmetric problem on a laptop CPU with `0.28%` intermediate flux error and `< 10⁻¹⁴` global mass balance.

In short: **PhysicsNeMo is an impressive force multiplier *on top of* CFD when amortizing massive 3D sweeps on NVIDIA GPUs, not a replacement for first-principles CFD solvers.**

### How it compares to other fluid dynamics tools

| Tool / Family | Paradigm | Training data? | Strengths in fluid dynamics | Trade-offs / Limits | Best fit |
| --- | --- | --- | --- | --- | --- |
| **NVIDIA PhysicsNeMo** | PyTorch Physics-ML (neural operators, GNNs, transformers, diffusion, optional PINNs) | High for operators; none for pure PINNs | Millisecond inference on complex 3D meshes/point clouds; `ShardTensor` multi-GPU scaling; active learning & hybrid CFD workflows | Needs large CFD training sets for high accuracy; CUDA-centric stack; no strict conservation guarantees out of the box | Industrial CAE surrogates, rapid 3D shape sweeps, digital twins, solver warm-starts |
| **OpenFOAM / SU2** | First-principles FVM CFD | None | Full 3D CAD, RANS/LES/DES turbulence, porous media, and multiphase VOF (needed to simulate actual air–water jet breakup); widely validated | Steep setup/meshing learning curve; minutes to days per 3D run | Ground-truth 3D CFD (including free-surface jet modeling) and generating training data for PhysicsNeMo |
| **FEniCSx / Firedrake** | Automated FEM PDE frameworks | None | Clean weak-form PDE expression, easy custom terms (Brinkman–Darcy–Forchheimer, FSI), built-in adjoints | Less turnkey than OpenFOAM for high-Re 3D industrial turbulence or VOF | Custom coupled physics, rigorous 2D/3D research FEM, adjoint shape optimization |
| **Ansys Fluent / STAR-CCM+ / COMSOL** | Commercial FVM/FEM CFD | None | Best-in-class meshing, turbulence/multiphase models, GUI polish, and validation support | High licensing cost; closed source | Production engineering sign-off and complex 3D multiphase industrial flows |
| **JAX-CFD / PhiFlow** | Differentiable numerical solvers | None (or hybrid) | Exact gradients through time steps on GPU/TPU for inverse design, control, and hybrid ML-physics | Mostly limited to structured/periodic grids; awkward for complex 3D CAD boundaries | Differentiable physics research, control, data assimilation, learned closures |
| **DeepXDE / NeuralOperator** | Lightweight SciML (PINNs, DeepONet, FNO) | None (PINNs) or moderate | Minimal boilerplate for academic PDE benchmarks, inverse parameter estimation, and operator research | Less scalable to million-node 3D industrial meshes than PhysicsNeMo; PINNs struggle at high Re | Academic SciML prototyping and small/moderate inverse PDE problems |
| **Custom script ([flow.py](flow.py))** | Hand-rolled axisymmetric P1–P1 FEM | None | Zero-bloat NumPy/SciPy, exact control over custom geometry and anisotropic porous models, fast CPU iteration | Axisymmetric steady-state only; no 3D turbulence, discrete spokes, or air–water free surface | Fast, transparent 2D/axisymmetric engineering sanity checks like this nozzle |

**Practical takeaway for this repository:** If we ever wanted to upgrade beyond [flow.py](flow.py) to capture 3D radial-spoke wakes, full turbulence intensity, or the air–water free surface exiting the 8 mm lip, **OpenFOAM** (using `interFoam` / `multiphaseInterFoam` or 3D RANS/LES with porous zones) is the logical next step. **PhysicsNeMo** would only make sense if we were running hundreds of parameterized 3D OpenFOAM nozzle designs and wanted an interactive surrogate on NVIDIA GPUs to search the geometry space.
