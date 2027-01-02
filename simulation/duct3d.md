# Unified 199: combining a straightening check with a full-bore mixing study

**Recommendation: [Unified 199, variant 199d](../experiments/unified-199/README.md) as the next physical prototype.** The previous short-wide 163-channel candidate gave the water more room to blend but damped incoming spin less effectively. More, smaller passages recover that straightening without making the jet longer. This is the best balance among tested, printable candidates, not a global optimum or a verified water result.

![Comparison at 6 L/min: control, previous short-wide and Unified 199](jet_comparison.svg)

At 6 L/min under even feed, the prediction is **38% less variation in forward speed** before the contraction (49.9% to 31.0%), and about **10% less residual spin** within a full duct (15.62% to 14.07% of a weak incoming disturbance). The outer 2 mm carries water at about 70% rather than 55% of average speed. The estimated extra head for the straight passages is below a tenth of a millimetre of water at that operating point, too small to rely on. None of those percentages predicts the length of a free jet.

## Why not just take the highest score?

- In the [72 matched blending cases per layout](jet_wakes.csv), 199d beat the control in whole-disk and rim evenness in every case. The full-disk improvement ranged from 6.1 to 19.3 percentage points. In [28 direct comparisons per layout](jet_ducts.csv), the remaining spin was lower in each case. At 4 L/min with even feed, spread dropped from 38.5% to 23.8%. [Thicker walls and viscosity changes](jet_print_sensitivity.csv) preserved the direction of the benefit. All of this is within the same model family, not independent laboratory trials.
- The 29 mm model with 2.68 mm openings (199a) blends slightly better, but its straightening advantage disappears in some cases. The 30 mm, 2.70 mm option (199b) is very close to 199d numerically. Its thicker-post export had an unsupported start persisting eight layers at 0.16 mm and wall-direction errors at 0.20 mm. The 2.66 mm trial (199c) had intersecting faces. No attempt was made to exhaustively retune every rejected candidate.
- In 199d the original post setting left a tiny sealed cavity, and a reduced post setting left floating sections in the slice. `u_post_r=0.48` gives actual 0.45 mm radius posts after the existing clearance. That change addresses printing; it is **not** simulated upstream of the ducts. The six finalists and the two main solvers are documented below.

### Checks on the delivered model

- OpenSCAD 2025.02.26, BOSL2, CGAL binary export with hard warnings. 380,018 triangles, one connected closed part, no repairs, zero collapsed faces or non-neighbour hits in the [mesh screen](check_mesh.py). The inlet and rim cross sections match the production control. The [sample](../experiments/unified-199/sample.stl) comes from this exact STL and was checked separately.
- 187 full openings plus 12 clipped at the edge. At z=74.053 mm the symmetric difference between the reconstructed openings and mesh section was below 0.001 mm². Minimum hole area 5.38 mm². Open area is 67.85% of the nominal bore and 56.98% of the outer 2 mm. Overlapping wet cross-sections every 0.16 mm through the gyroid to z=70.9 reached all 199 holes; this cannot detect every thin obstruction. Both slices still had 199 openings at z≈82. Approximating plastic by the slicer's commanded round-ended lines gave about 64.5% open there, not a physical measurement.
- [PrusaSlicer profiles and definitions](README.md#one-piece-print-checks). At 0.16 and 0.20 mm, respectively, there were zero disconnected groups on **completed** layers, but 47 and 56 wall paths had no earlier contact at deposition time. These were at most 1.10 and 1.26 mm long. The 8 mm lip finishes in one supported loop. Thin-part and overhang warnings remain. The small test also had zero isolated groups, but can trigger loose-extrusion warnings. Inspect a real print before using the long model.

## How the shortlist was made

All candidates keep the 152.4 × 53.6 mm envelope, 48 mm bore, threaded inlet, vane and gyroid design, 0.4 mm print nozzle, 0.52 mm web, flat ends and 8 mm exit. Moving the channel centres changes which support posts grow from the gyroid. The comparison holds the start of the honeycomb at z=65 mm and the start of the contraction at z=110 mm. A 30 mm honeycomb includes 3 mm of entrance arches, so **27 mm** is guaranteed to have full walls.

[Search data](jet_search.csv): 40 widths (2.42–3.20 mm across flats, by 0.02 mm) × seven nominal lengths (29–35 mm) plus the production and short-wide controls. That is **282 evaluations, 281 distinct layouts**: the 3.08 × 33 mm row reproduces the short-wide control. Increase the aperture trim radius to 23.96 mm, then choose the outermost complete ring of centres leaving at least 5 mm² per hole. This aperture floor is close to the control's smallest hole. It is not a clogging test. Limiting nominal length to 29–35 mm leaves 10–16 mm free, and does not imply an optimum outside that window.

The screen kept 60 rows. At 4 and 6 L/min, it rejected any increase over the control in the following metrics on an even feed **or** their worst value across four hypothetical feed patterns: residual tilt (larger of two directions), residual spin, axial nonuniformity induced by tilt, residual axial skew and outer-band speed spread. Then it minimized the **worst** full-bore speed spread at 6 L/min. There are no fitted weights. `199a` wins this nominal screen, but its straightening margin is small. Requiring a 5% relative margin on each gate instead leaves 29 rows, led by `199b`. These are preference checks, not statistical confidence intervals.

| Case | Openings | Across flats | Nominal length / free space | Speed spread | Wall band speed | Sideways motion left | Spin left |
|---|---:|---:|---:|---:|---:|---:|---:|
| Current | 163 | 3.00 | 35 / 10 | 49.9% | 55.3% | 2.97% | 15.62% |
| Short + wide | 163 | 3.08 | 33 / 12 | 41.8% | 73.3% | 3.43% | 17.48% |
| 199a | 199 | 2.68 | 29 / 16 | 29.5% | 69.3% | 2.86% | 15.06% |
| 199b | 199 | 2.70 | 30 / 15 | 30.6% | 71.6% | 2.67% | 14.23% |
| 199c | 199 | 2.66 | 29 / 16 | 30.0% | 67.0% | 2.83% | 14.92% |
| 199d | 199 | 2.68 | 30 / 15 | 31.0% | 70.0% | 2.64% | 14.07% |

Dimensions in mm. Even supply at 6 L/min. The first two percentages use the cross-section average speed just before contraction as their reference. Spread is the RMS departure from that average; the wall band is the outer 2 mm. The last two columns are fractions of an imposed **small disturbance** remaining inside one representative full channel, not percentages of total jet speed. There is no measured input swirl here. Small differences between nearby designs should not be treated as decisive.

## Two separate local models

1. **All openings, blending.** The [existing opening and wake model](straw_study.md) divides the flow using each full or clipped polygon, then diffuses axial speed across the actual 48 mm bore downstream of the walls. This uses the whole disk, including the outside band. It imposes even, centre-high, rim-high and one-sided inlet driving pressures, not measured bent-hose velocities. The search uses 288 samples across the bore. The [432 finalist runs](jet_wakes.csv) use 480 as the reference, check 288 and 720, vary spreading rate, entrance losses, profile shape and step size. There are 72 matched comparisons per layout.
2. **One channel, straightening.** [duct3d.py](duct3d.py) solves a steady **three-dimensional linearized incompressible** problem in a straight, unclipped hexagonal channel. Scale coordinates by flat width, velocity by the channel mean, and pressure by density times squared mean speed. For the base axial speed `U(x,y)` and perturbation `v=(u,v,w)`, the equations are `U ∂z v + (u ∂x U + v ∂y U) e_z = −∇p + Δv/Re`, `∇·v = 0`. For each feed, use the speed of the fastest **full** cell from the bundle split. This is a stress case, not an average over all cells. The inputs are two transverse tilts, rotation about the channel axis, planar strain, and an axial speed bias. Each pattern is multiplied by the developed profile, normalized to unit RMS, and solved independently. The answers are linear gains, not predictions for a 100% input disturbance.

The two models share geometry and flow split but **are not a coupled solution**. They do not simulate the entire hose, entry arches, gyroid, free surface or nozzle and cannot establish how much corkscrew spin enters a duct, how much reaches the lip, the total bucket height, or the length of a clear arc. Smaller openings may be more sensitive to strands, seams and debris. A real print can differ from both models.

### Discretization and checks

The straight-duct solver uses a staggered Cartesian grid, with normal velocity zero on solid faces, odd reflection for tangential no-slip, first-order upstream axial advection, centred diffusion, and paired pressure-gradient/divergence operators. The cross-section is a stepped approximation. The base flow comes from a two-dimensional Poisson solve. Impose normal perturbation at the inlet face; impose transverse inlet values by linear ghost extension. Continue outlet velocities with zero axial derivative, with pressure zero at the next ghost centre. Eliminate alternate planes recursively, recover all planes, and measure the original system residual and cross-section flux balance. Sample at the end of the straight run **inside a longer numerical duct**, not at a simulated open end. The extra length keeps the closing boundary away from the measurement.

- [jet_search.py](jet_search.py) interpolates from 28 Reynolds numbers, 110–380 by 10, with 20 points across the flats and 513 axial planes over 20 widths. The [168 direct runs](jet_ducts.csv) use actual speeds, with all five inputs per solve. `*_trans_pct` and `*_axial_pct` report both responses to each input. [Axial profiles](jet_profiles.csv) show how the transverse tilts and spin decay. The direct main runs cover every feed; the other grid and profile checks repeat the even and centre-high feeds at both rates.
- [Six tests](test_duct3d.py) check against a small direct solve, known developed-flow resistance in three shapes, rotational decay in a circular duct, symmetry/flux, pressure and shear coupling, and outlet/grid sensitivity. For circular uniform convection at Re 245 the decay per diameter from 4 to 10 diameters was 0.248 versus 0.239 from the first azimuthal Bessel mode. The change in spin left at the sampling station was below 0.27 percentage points when varying transverse resolution from 16 to 26 samples, and below 0.05 points on separately doubling axial resolution or extending the domain to 40 widths. Even-feed interpolation differed from direct spin/tilt results by less than 0.007 points. The maximum absolute dimensionless equation residual was below 5×10⁻¹² and mean axial perturbation below 10⁻¹².
- Numerical accuracy is not physical certainty. A real flow may still be developing over the available length. Replacing the developed base by uniform convection with zero lift is a sensitivity test only, not another no-slip base solution. It shifts absolute spin substantially. The [216 print and water sensitivity cases](jet_print_sensitivity.csv) use web widths 0.52, 0.60 and 0.64 mm at fixed pitch and kinematic viscosities 0.85, 1.0 and 1.2 mm²/s, at both flows under even and centre-high feeds. Equivalent flow scaling preserves Reynolds number and diffusion time. The footprint of a commanded bead is not a measurement of extruded plastic.

### Reproduce on a laptop

From the repository root, Python 3 with NumPy and Shapely 2; no OpenFOAM, native compilation or cloud compute required. The CSV generators accept `--output EXISTING_DIRECTORY`.

```sh
python3 -B simulation/test_duct3d.py
python3 -B simulation/jet_search.py
python3 -B simulation/jet_finalists.py ducts
python3 -B simulation/jet_finalists.py wakes
python3 -B simulation/jet_print_sensitivity.py
python3 -B simulation/jet_plot.py 199d
```
