# Internal flow simulation

**Separate experiment:** [Unified 199: individual-channel straightening and full-bore blending](duct3d.md) · [flow comparison](jet_comparison.svg) · [candidate STL and cutaway](../experiments/unified-199/README.md). The 163-channel production file is unchanged.

**Current one-piece design:** [163-channel exit study](straw_study.md) · [Comparison graphic](straw_study.svg) · [Sliced-path checks](#one-piece-print-checks). Earlier studies below used simplified or superseded geometry.

[High-res flow map (PNG)](flow.png) · [Vector graphic (SVG)](flow.svg) · [9 solved cases](results.csv) · [Solver](flow.py) · [Fine turbulent field](fine.npz) · [Parabolic stress test](parab.npz) · [No-foam field](nofoam.npz)

[Extended 4-panel CFD campaign (PNG)](studies.png) · [Vector (SVG)](studies.svg) · [Before & after flow map (PNG)](improved_flow.png) · [SVG](improved_flow.svg) · [Size-reduction study (PNG)](compact_study.png) · [SVG](compact_study.svg) · [Print-in-place unified study (PNG)](unified_study.png) · [SVG](unified_study.svg) · [Swirl & BL FEM](swirl_head.py) ([CSV](swirl_bl_results.csv) · [Bucket curve](bucket_head_results.csv)) · [Straw & Grid DNS](of_grid_dns.py) ([CSV](grid_dns_results.csv)) · [3D Hose & Gyroid TPMS](of_hose3d.py) ([CSV](hose3d_results.csv)) · [Sharp-VOF Exit Lip](of_lip_vof.py) ([CSV](lip_vof_results.csv)) · [Compactness Study](compact_study.py) ([FEM CSV](compact_fem_results.csv) · [DNS CSV](compact_dns_results.csv) · [3D CSV](compact_hose3d_results.csv)) · [Unified Print-in-Place Study](unified_study.py) ([DNS CSV](unified_dns_results.csv) · [3D CSV](unified_hose3d_results.csv) · [Slicer CSV](unified_slicer_results.csv))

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

[plot.py](plot.py) outputs [flow.svg](flow.svg) using only NumPy and the Python standard library; rasterize to PNG with `sips -s format png flow.svg --out flow.png` on macOS (or `rsvg-convert` on Linux).

## Extended 3D, DNS & Sharp-VOF campaign

To test design questions that steady axisymmetric porous-media CFD cannot see—**bent garden-hose lopsidedness, 3D-printed Gyroid TPMS pre-mixers, water sneaking around the outer edge of the round straws, wakes behind the 3D-printed retaining grid, and water clinging to the flat plastic nozzle rim in air**—four additional physics solvers were added alongside [flow.py](flow.py):

![Extended 4-panel multi-fidelity CFD summary](studies.png)

### 1. Straw wall-gap & retaining-grid micro-wake DNS ([of_grid_dns.py](of_grid_dns.py) → [grid_dns_results.csv](grid_dns_results.csv))

Unsteady laminar direct numerical simulation (`OpenFOAM pimpleFoam`, Gmsh body-fitted wedges `G0–G3` through the full 56.25:1 contraction plus true 3D crossed-grid periodic patches `G0_3D`, `G2_3D`) resolving individual `3.36 mm` ID / `0.30 mm` wall straws and rectangular retaining-grid bars:

| Case | Geometry | Outer-edge bypass (`x = 4 mm`) | Settling-end CV (90%) | 8 mm Exit CV (90%) | 3D Crossed-grid unsteadiness `Tu` (`x = 18 mm`) | Post-grid Δp |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| `G0` (baseline) | `2.0 / 0.85 mm` grid (`49.2%` open) + `1.8 mm` outer straw gap | **`2.05×` mean** | 31.2% | 16.2% | 3.67% (`G0_3D`) | 2,236 Pa |
| `G1` (+ rim blocker) | `2.0 / 0.85 mm` grid + `1.8 mm` outer sleeve blocker lip | **0.64×** | 31.1% | 15.5% | — | 2,232 Pa |
| `G2` (`63%` grid + blocker) | **`2.3 / 0.60 mm` grid (`62.9%` open)** + outer blocker lip | **0.15×** | 28.7% | **9.6%** | **1.75%** (`G2_3D`, **−52%**) | **2,131 Pa** |
| `G3` (`20 mm` settle + blocker) | `2.0 / 0.85 mm` grid + blocker + **`settle_h = 20 mm`** (`+8 mm`) | 0.86× | **18.9%** | **4.8%** | — | 2,109 Pa |

- **Takeaway A (high value, zero size increase):** Round straws packed inside a round `60 mm` bore inevitably leave crescent gaps up to `~1.8 mm` along the outer sleeve wall, creating a **`2.05×` fast ring of water** sneaking around the straws (`G0`). Adding a `~1.7–1.8 mm` solid outer perimeter ring to the grid face of `sleeve.stl` (`G1`) completely blocks this shortcut with zero print overhangs.
- **Takeaway B (crossing the 57% open-area jet-coalescence threshold):** Opening `grid_open` from `2.0` to `2.3 mm` and slimming `grid_web` from `0.85` to `0.60 mm` raises 3D open area from `49.2%` to **`62.9%`** (still blocking `≥ 3.0 mm` OD straws), cutting 3D wake unsteadiness `Tu` more than in half (`3.67% → 1.75%`) and saving `~105 Pa`.

### 2. 3D curved garden hose & pore-resolved Gyroid TPMS ([of_hose3d.py](of_hose3d.py) → [hose3d_results.csv](hose3d_results.csv))

Full 3D `OpenFOAM simpleFoam` (`snappyHexMesh`, `144k–219k` cells, `kOmegaSST` + anisotropic `fvOptions` porous zones + watertight marching-cubes Sheet-Gyroid STL obstacles) fed by a non-planar twisted 90° curved garden hose at `6 L/min`:

| Case | 3D Configuration | Throat-to-lip Δp | Straw-inlet CV | 90°-hose quadrant skew | Sideways cross-flow | Stagnant bubble zone | Post-straw settling CV |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `H0` | Straight pipe + 4-spoke distributor + `19 mm` foam | 2,187 Pa | 5.6% | 5.8% | 5.3% | 0.85% | 4.8% |
| `H1` | **90° twisted hose + 4-spoke distributor + `19 mm` foam (baseline)** | **2,206 Pa** | **7.4%** | **14.3%** | **16.1%** | 3.07% | **7.7%** |
| `H2` | 90° twisted hose + 4-spoke distributor + **no foam** | 2,186 Pa | 67.9% | **78.5%** | **230.1%** | 2.11% | 18.2% |
| `H3` | 90° twisted hose + **Sheet-Gyroid inside 36 mm cone** + `9.5 mm` foam | **2,910 Pa (+705 Pa)** | 3.4% | 0.8% | 3.8% | 0.78% | 5.9% |
| `H4` | 90° twisted hose + 4-spoke + **`9.5 mm` post-distributor Gyroid disk + `9.5 mm` foam** | **2,212 Pa (+6 Pa)** | **5.5%** | **8.4% (−41%)** | **11.0%** | **1.97%** | **6.5%** |

- **Verdict on Gyroid inside the 36 mm widening cone (`H3` — skip):** While it scrambles hose bend skew effectively, placing dense gyroid walls in the fast throat costs **`+705 Pa` (`+32%` extra back-pressure**, ~7 cm higher bucket required) and creates an unserviceable debris trap ahead of the removable inserts.
- **Verdict on Gyroid right after the distributor (`H4` — genuinely works as an optional drop-in puck, though not mandatory):** Because water has already slowed down 11× across the `60 mm` chamber, a `9.5 mm` Sheet-Gyroid disk (`11 mm` unit cell, `0.95 mm` walls, ~74% porosity) paired with a `9.5 mm` sponge adds **virtually zero back-pressure (`+6 Pa`, `< 1 mm` water head)** while actively shuttling water sideways out of the overloaded hose-bend quadrant—cutting straw-inlet quadrant skew by **41% (`14.3% → 8.4%`)** and restoring straight-pipe uniformity (`5.5%` vs `5.6%`). Once the `45 mm` straws finish straightening the flow, `H1` and `H4` perform very similarly at the nozzle exit, making `H4` an easy drop-in accessory puck for stiff/kinked hoses or thin `10 mm` sponges rather than a required change.

### 3. Sharp-VOF exit lip wetting & free-jet relaxation ([of_lip_vof.py](of_lip_vof.py) → [lip_vof_results.csv](lip_vof_results.csv))

Axisymmetric 5° wedge geometric sharp-VOF (`OpenFOAM interIsoFoam`, `~28 µm` radial lip resolution, `< 0.3%` Young–Laplace capillary pressure error vs `σ / R_jet = 18.38 Pa`, `0.12–0.14%` liquid flux conservation at `6 L/min`) coupled to the `7.19 µm`-resolved exit boundary layers from [swirl_head.py](swirl_head.py):

| Case | Flow & PETG wetting state | `land_h` | Flat rim `lip` | Meniscus rim creep | 80% surface-speed recovery `L80` | Steady surface ripple RMS | Capillary Δp (analytic) |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `L0` (baseline) | `6 L/min`, clean PETG (`75°`) | `1.6 mm` | `0.65 mm` | 1.4 µm | 40.8 mm | 0.73 µm | 18.36 Pa (18.39) |
| `L0_wet` | `3 L/min`, scuffed/wet PETG (`35°`) | `1.6 mm` | `0.65 mm` | **472.0 µm** | 34.5 mm | 9.30 µm | 18.30 Pa (18.25) |
| `L1` (45° bevel) | `6 L/min`, clean PETG (`75°`) | **`0.4 mm`** | **`0.22 mm`** | **0.7 µm** | **35.2 mm (−14%)** | 0.77 µm | 18.35 Pa (18.38) |
| `L1_wet` | `3 L/min`, scuffed/wet PETG (`35°`) | **`0.4 mm`** | **`0.22 mm`** | **283.6 µm (−40%)** | 33.9 mm | 11.66 µm | 18.33 Pa (18.27) |
| `L2` (zero-land) | `6 L/min`, clean PETG (`75°`) | `0.0 mm` | `0.22 mm` | 0.7 µm | 33.1 mm (−19%) | 0.78 µm | 18.35 Pa (18.37) |

- **Takeaway:** Trimming the straight inner exit cylinder `land_h` from `1.6 mm` to **`0.4 mm`** thins the slow boundary-layer skin (`δ* = 104.5 → 97.5 µm`) so the free-jet surface accelerates to 80% of centerline speed **`5.6 mm` sooner in air**, while still leaving a `0.4 mm` land that can be wet-lapped without enlarging the `8 mm` bore. Pairing it with a crisp `45°` external bevel (`0.22–0.30 mm` flat rim instead of `0.65 mm`) physically caps sideways water clinging when the tip gets wet or scuffed at low flow (`472 µm → 284 µm`, **−40%**), reducing "teapot-effect" stream deflection.

### 4. Swirl attenuation, boundary-layer grading & gravity-bucket curve ([swirl_head.py](swirl_head.py) → [swirl_bl_results.csv](swirl_bl_results.csv), [bucket_head_results.csv](bucket_head_results.csv))

- **Swirl suppression:** Verified `99.84%` angular-momentum flux conservation across an inviscid 56.25:1 contraction (`7.5×` azimuthal spin-up). With the 4-spoke distributor, `19 mm` foam, and `45 mm` straws active, axisymmetric inlet swirl up to `S_in = 0.25` is attenuated to **`< 0.001%`** at the `8 mm` lip.
- **Gravity-bucket height & sponge insensitivity:** A **10× tighter sponge** (`K = 10⁻⁸` vs `10⁻⁷ m²`) shifts nozzle Δp at `6 L/min` by only `+81 Pa` and changes gravity-bucket flow at `0.40 m` head by **`< 1.5%`** (`6.90` vs `6.99 L/min` on a `1.5 m` `5/8″` hose; `6.0 L/min` occurs near `~0.31 m` head on a `1.5 m` hose or `~0.35 m` on a `3.0 m` hose). Hose length (`1.5 m` vs `3.0 m`) affects flow rate **6× more** than sponge density.

### 5. Length & width compactness study — 20%-narrower Mini-Jet ([compact_study.py](compact_study.py) → [compact_hose3d_results.csv](compact_hose3d_results.csv), [compact_dns_results.csv](compact_dns_results.csv), [compact_fem_results.csv](compact_fem_results.csv))

![Compactness and size-reduction CFD comparison](compact_study.png)

37 parameterized simulations across the axisymmetric `12 µm` wall-graded swirl FEM (`21` cases), transient discrete-straw/grid `pimpleFoam` DNS (`6` wedges), and full-3D `90°` twisted garden-hose + Sheet-Gyroid `simpleFoam` RANS (`10` cases, `140k–220k` cells) identified the current **`141.7 × 67.0 mm` (`flow_r = 24 mm`) Mini-Jet** sweet spot:

| 3D Case | `flow_r` | `expand_h` | `gyroid` + `foam` | `cut_len` | `settle_h` | `nozzle_h` | Assembled `L × OD` | Sliced Filament | Post-straw `CV` (90°-hose skew) | DNS Exit `Tu` | Exit `δ*` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `3D_B0` (full-size) | `30 mm` | `36 mm` | `9.5 + 9.5 mm` | `45 mm` | `12 mm` | `62 mm` | `198.9 × 87.6 mm` | `270.6 cm³` | `5.49%` (`8.45%`) | `0.279%` | `97.6 µm` |
| `3D_S2` (short straws) | `30 mm` | `36 mm` | `9.5 + 9.5 mm` | `22 mm` | `12 mm` | `62 mm` | `175.9 × 87.6 mm` | `~245 cm³` | `8.07%` (`11.51%`) | — | `97.6 µm` |
| `3D_S3` (`14 mm` cliff) | `30 mm` | `36 mm` | `9.5 + 9.5 mm` | `14 mm` | `12 mm` | `62 mm` | `167.9 × 87.6 mm` | `~235 cm³` | **`11.86%` (`16.81%`)** | — | `97.6 µm` |
| `3D_C1` (short `r=30`) | `30 mm` | `28 mm` | `7.5 + 7.5 mm` | `28 mm` | `8 mm` | `50 mm` | `153.4 × 82.0 mm` | `~161 cm³` | `8.54%` (`10.31%`) | `0.001%` | `89.7 µm` |
| **`3D_W2` (Mini-Jet)** | **`24 mm`** | **`24 mm`** | **`7.5 + 7.5 mm`** | **`28 mm`** | **`8 mm`** | **`42 mm`** | **`141.7 × 67.0 mm`** | **`103.1 cm³ (−62%)`** | **`2.84%` (`6.52%`)** | **`0.036%`** | **`87.5 µm`** |
| `3D_W3` (`-30%` limit) | `21 mm` | `19 mm` | `7.0 + 7.0 mm` | `20 mm` | `7 mm` | `36 mm` | `120.4 × 64.0 mm` | `~105 cm³` | `4.18%` (`3.78%`) | **`0.175% (5×)`** | `85.2 µm` |

- **Why `-20%` bore width (`flow_r = 24 mm`, `36:1` contraction) improves internal 3D uniformity:** Expanding the `18 mm` hose into a `48 mm` bore requires only a `7.1×` area expansion (vs `11.1×` at `60 mm`), and `1.56×` higher superficial speed through the `7.5 mm` Sheet-Gyroid, `7.5 mm` sponge, and `28 mm` straws provides the same self-leveling axial Δp as `44 mm` straws in the `60 mm` bore—cutting post-straw `CV` in half (`5.49% → 2.84%`) with `< 0.3 cm` difference in required gravity-bucket head (`~29.6–29.9 cm` at `6 L/min` on a `1.5 m` hose, even with `6×` denser `K = 1.5 × 10⁻⁸ m²` foam).
- **Physical floors discovered:** Cutting `3.36 mm` ID straws below `~20 mm` (`L_e ≈ 0.05 Re d ≈ 20 mm`) causes 90°-hose quadrant skew to double (`16.8%` at `14 mm`); shortening `settle_h` below `8 mm` (`5 mm` in `DNS_S5`) increases unmerged straw-jet `CV` entering the contraction by `50%` (`23.0% → 34.7%`); and narrowing to `-30%` (`flow_r = 21 mm`, `2.04×` internal speed) triggers `5×` higher unsteady grid-wake `Tu` (`0.036% → 0.175%`) and incipient contraction-shoulder wall separation (`τ_wall,min = −0.07` to `−0.11 Pa`).

### 6. 1-Piece Print-in-Place Unified FDM study ([unified_study.py](unified_study.py) → [unified_hose3d_results.csv](unified_hose3d_results.csv), [unified_dns_results.csv](unified_dns_results.csv), [unified_slicer_results.csv](unified_slicer_results.csv))

![1-piece print-in-place unified laminar jet CFD and PrusaSlicer comparison](unified_study.png)

This earlier comparison replaced the modular stack with a **proxy** monolithic print. `3D_U6_04noz_nostrainer` is the closest no-filter case, but its 9 mm settling gap, gyroid and inlet geometry do not match the current print. Its simulation did not include the new braces, sheet roots or honeycomb arches. The table pairs separate 3D hose and wedge wake runs, not one end-to-end computation.

| 3D Case (`6 L/min`, 90° twisted hose) | FDM Nozzle | `L × OD` (mm) | Strainer + Dist | Graded Sheet-Gyroid | Hex Tubes (`d_flat`, `L`, `φ`) | Throat-to-lip `Δp` | Gravity Bucket (`1.5 m` hose) | Settling `CV` (`90°`-hose skew) | DNS Pre-cone `CV` (Exit `Tu`) |
| --- | :---: | :---: | :---: | :---: | :---: | ---: | ---: | ---: | ---: |
| `3D_M0_modular_mini` (5-pc + sponge/straws) | `0.4 mm` | `141.7 × 67.0` | `0` + `1` | `7.5 mm` (`8.8 mm`) + `7.5 mm` foam | `3.36 mm`, `28 mm`, `59.0%` (+grid) | `2,144.9 Pa` | `28.0 cm` | `4.26%` (`6.51%`) | `35.28%` (`0.1645%`) |
| `3D_U1_all_gyroid_04noz` (no distributor) | `0.4 mm` | `138.8 × 53.6` | `1` + **`0`** | `16 mm` (`9.2 → 5.4 mm`) | `3.20 mm`, `28 mm`, `74.0%` | `2,519.6 Pa` | `31.8 cm` | **`6.09%`** (`1.18%`) | `25.05%` (`0.0017%`) |
| `3D_U2_dist_gyr_04noz_142` (short `0.4`) | `0.4 mm` | `138.8 × 53.6` | `1` + `1` | `16 mm` (`8.5 → 5.4 mm`) | `3.20 mm`, `28 mm`, `74.0%` | `2,336.5 Pa` | `29.9 cm` | `4.42%` (`4.98%`) | `25.05%` (`0.0017%`) |
| **`3D_U3_dist_gyr_04noz_154` (historical `0.4`)** | **`0.4 mm`** | **`150.8 × 53.6`** | **`1` + `1`** | **`20 mm` (`8.5 → 5.2 mm`)** | **`3.00 mm`, `35 mm`, `74.3%`** | **`2,356.3 Pa`** | **`30.1 cm`** | **`5.13%` (`1.88%`)** | **`19.45%` (`0.0011%`)** |
| `3D_U4_dist_gyr_03noz_146` (fine `0.3`) | `0.3 mm` | `142.8 × 53.6` | `1` + `1` | `17 mm` (`8.0 → 4.4 mm`) | `2.60 mm`, `31 mm`, `77.2%` | `2,507.4 Pa` | `31.7 cm` | `5.66%` (`3.43%`) | `20.35%` (`0.1112%`) |
| `3D_U5_dist_gyr_02noz_142` (ultra `0.2`) | `0.2 mm` | `138.8 × 53.6` | `1` + `1` | `16 mm` (`7.6 → 3.8 mm`) | `2.20 mm`, `28 mm`, `80.6%` | `2,402.1 Pa` | `30.6 cm` | **`4.11%` (`1.58%`)** | **`16.00%` (`0.0413%`)** |
| `3D_U6_04noz_nostrainer` (strainer check) | `0.4 mm` | `150.8 × 53.6` | **`0`** + `1` | `20 mm` (`8.5 → 5.2 mm`) | `3.00 mm`, `35 mm`, `74.3%` | `2,179.8 Pa` | `28.3 cm` | `5.11%` (`2.29%`) | `19.45%` (`0.0011%`) |

- **What the comparison can show:** the 3D U3/U6 pair suggested that removing the strainer saved about 1.8 cm of bucket height in that model. The 3D honeycomb was a porous resistance zone, not 163 resolved holes. Reported `CV90` and hose skew omit the outer 19% by area. The 2.29% figure compares quadrant averages; it does not measure spin or arc clarity.
- **What it cannot show:** the separate wake calculation used 20 mm of annular walls. Its opening percentages were idealized, and the 35.28 → 19.45 comparison changed the gap from 8 to 11 mm as well as the straw/grid geometry. This does not establish a 45% benefit from removing the grid. See the [new eight-layout study](straw_study.md) for current open area and full-bore estimates including the rim.
- **Timing:** the old benchmark sliced synthetic shells and scaled generic timings for a hypothetical faster machine. Use [current estimates](../README.md) or your own profile rather than the times in the legacy graphic. Use a fresh work directory for new solver cases: completed cases may be reused by tag.

## One-piece print checks

**Run this on your own slice before printing.** Use one upright jet, ordinary text G-code with linear extrusion moves, the slicer's `;Z:` and `;WIDTH:` comments and no generated supports. Run [check_print_paths.py](check_print_paths.py) with Python, Shapely 2 and NumPy:

```sh
python3 simulation/check_print_paths.py --whole --all my-jet.gcode
python3 simulation/test_print_paths.py
```

The [comparison](print_path_results.csv) uses PrusaSlicer 2.9.4 on `7d0a05d` and the revised [unified mesh](../prints/unified.stl). Both use a 0.4 mm nozzle, 5 perimeters, 25% gyroid infill and Arachne. The 0.16 mm slice uses CLI defaults with 0.20 first layer, 0.45 extrusion width, 6 solid layers each side, 1.75 filament and aligned seam. The 0.20 mm slice uses Original Prusa i3 MK3S & MK3S+, `0.20mm QUALITY @MK3`, Generic PETG with the same perimeter count and infill. The G-code is for analysis, not a universal printer file.

- Tracks connected groups of extrusions through successive layers. Beads are round-ended paths with half the commanded width as radius. A path with no contact below can touch a neighbor in the **same** layer. `new` counts groups still isolated when a layer finishes; `persistent` counts those isolated for two or more layers. `late` counts non-infill paths with neither a bead below nor any earlier neighbor on that layer. Even a connected path can sag or start in air and land later. The check cannot certify adhesion or sealing.
- `--whole` assumes only the first layer is attached. Default risk bands are for the standard 0.4 mm design, not arbitrary parameter changes or the test pieces. Heights are tops of print layers. The 17–32 mm inlet band includes the outer vane starts. The gyroid base is 44–50 mm; the rest of the core, posts and arches are 50–69 mm. The final rim is checked separately.
- The diagonal ribs now reach the outer vane before retreating, and the central hub starts after the spokes meet. The sheet mesh supplies low points for local roots. Extra landing coordinates are measured from default slices at thin ridges where the first printed material sits above a geometric low point. Retest after changing the sheet, nozzle or slicer; the 0.2/0.3 mm nozzle options have not been qualified. Enlarging the slicer's minimum feature or bead width removed useful small connections in draft tests.

| PrusaSlicer slice | New disconnected groups, before → after | Longest disconnected run | Paths with no prior contact, before → after |
|---|---:|---:|---:|
| 0.16 mm | 181 → 0 | 18 → 0 layers | 268 → 46 |
| 0.20 mm | 157 → 0 | 15 → 0 layers | 259 → 55 |

There is no remaining isolated group at the **end** of a layer in these two files. This is not the same as every extrusion starting on plastic. In the revised gyroid, paths missing earlier contact reach up to 1.10 and 1.26 mm long respectively. The greatest lateral gap to the preceding layer is 0.49 and 0.64 mm. PrusaSlicer still flags a collapsing overhang and thin fragile part on the full jet. The rim is one supported perimeter, about 0.38 mm line width at the last layer, not a guaranteed 0.25 mm printed flat. Check the actual seam. The inlet test showed no isolated groups or paths lacking prior contact in either slice.

**Trade-off:** the reinforcement increases filament from 101.9 to 104.7 cm³ (0.16 mm). Across horizontal cuts every 0.05 mm through the 20 mm core, minimum water area drops from roughly 1,144 to 1,024 mm². Tracking overlaps between open regions every 0.16 mm from just below the gyroid to 70.9 mm found a route through to all 163 holes in both the control and short-wide meshes. This does not test physical clogging. These values are cross-sections, not estimates of pressure loss. The extra bucket height needed by the reinforced core has not been measured or simulated. The exit study prescribes flows at the straws instead.

### Triangle screening

PrusaSlicer can report `manifold = yes` even when separate triangles intersect. [check_mesh.py](check_mesh.py) checks the as-exported STL coordinates at float32 precision, face area, oriented edge pairs and connected vertex fans. It confirms Blender’s non-neighbour candidates by testing exact separating axes on the encoded coordinates. It does not test overlaps inside a common vertex fan. As a negative control, the `7d0a05d` unified mesh has 67 such hits at the stepped entrance. Small changes in the opening at successive steps keep the wall cuts distinct. This is separate from the check for floating print paths.

```sh
blender -b --factory-startup --python-exit-code 1 -P simulation/check_mesh.py -- prints/*.stl
```

### Modular seating tolerance

The modular design and dimensions are unchanged. Re-exporting the annular insert as binary STL removed six triangle contacts in the old text mesh. A ten-pair solid intersection check on their exported triangles found zero overlap at first contact. At the ideal CAD pose (21.4 mm insertion) the ASCII round-off on the two matching stop cones produces a 0.00194 mm³ intersection. Integrating the projected seat facets measured a maximum axial penetration of 0.00006553 mm. At first contact rounded out to 0.000066 mm less insertion, all ten intersections were empty. There was no thread interference even at the ideal pose. These are geometric checks, not allowances for printer tolerances.

## Reproduce the older OpenFOAM studies

Requires Python 3 (`numpy`, `scipy`, `scikit-image`), OpenFOAM (`pimpleFoam`, `simpleFoam`, `interIsoFoam`), Gmsh, PrusaSlicer CLI, and `rsvg-convert`:

```sh
python3 swirl_head.py
python3 of_grid_dns.py --workers 4
python3 of_hose3d.py --workers 4
python3 of_lip_vof.py --workers 4
python3 plot_studies.py
python3 plot_improved.py
python3 compact_study.py
python3 plot_compact.py
python3 unified_study.py --workers 4
python3 plot_unified.py
```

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

**Practical takeaway for this repository:** Pairing fast 2D/axisymmetric FEM ([flow.py](flow.py), [swirl_head.py](swirl_head.py)) with targeted **OpenFOAM** studies ([of_grid_dns.py](of_grid_dns.py), [of_hose3d.py](of_hose3d.py), [of_lip_vof.py](of_lip_vof.py)) gives full 3D hose/gyroid physics, discrete straw/grid wakes, and air–water exit-lip wetting directly on CPU without training data. **PhysicsNeMo** would only make sense if we were running hundreds of parameterized 3D OpenFOAM nozzle designs and wanted an interactive surrogate on NVIDIA GPUs to search the geometry space.
