# What happens between the 163 straw ends and the nozzle?

**Test the shorter, wider flat layout against the current jet.** The extra 2 mm of blending room helps smooth the individual streams; redistributing the openings gets water closer to the shell. The combination beats the current layout on whole-bore evenness in every matched case. A shallow dome or bowl gives no reliable advantage. This is a prediction **just before the nozzle narrows**, not measured arc length. The production part keeps its 35 mm flat cut.

![Predicted speed maps over the full bore and comparison of eight straw layouts at 6 L/min](straw_study.svg)

## What changed

All cases keep the same 48 mm bore, 163 straight channels, start at 65 mm up and contraction at 110 mm. The first 3 mm are entrance arches, not full ducts. Cells are staggered by half a pitch on alternate rows. The starting lattice follows the [actual wall rule](../laminar.scad#L518-L534), with 0.52 mm between adjacent full openings and a 128-sided circular trim. All dimensions below are mm. Each row starts from **current**, not the row above it.

| CSV design | Change | Open at exit: whole / outer 2 mm |
|---|---|---:|
| `current` | 35 long, 10 free. Opening 3.00 across flats, pitch 3.52, centre cutoff 23.10, trim radius 23.48 | 68.4% / 45.5% |
| `short` | 33 long, 12 free | same |
| `dome` | Centre to rim: 37 → 33 long, 8 → 12 free | same |
| `bowl` | Centre to rim: 33 → 37 long, 12 → 8 free | same |
| `trim` | Only increase trim radius to 23.96 | 69.3% / 51.5% |
| `wide` | 3.08 across flats, pitch 3.60, cutoff 23.62, trim radius 23.96 | 71.9% / 66.5% |
| `combined` | Both `short` and `wide`: 33 long, 12 free, 3.08 across flats | 71.9% / 66.5% |
| `taper` | Last 2 mm widen linearly to 3.20 across flats, leaving 0.32 wall tips; trim stays 23.48 | 77.7% / 51.1% |

For the curves, one shared wall cut is at `z = 100 ± 2(1 − 2(r/24)²)`; plus is the dome. The opening percentages are projected areas divided by the nominal circular disk or annulus, not flow fractions. The wide design changes several linked dimensions; compare with `trim` to separate the benefit of clipping less plastic from the combined change in size and spacing. The taper's large **end** area is not its area up the tube.

## Results before the contraction

Even feed. Each pair is **4 / 6 L/min**. Spread is the root mean square difference from the whole-bore average speed, as a percentage of that average. Smaller means more even. The rim is everything from 22 mm radius to the shell, about 16% of the area. Its mean speed and its spread answer different questions: a band can carry more water yet still have fast and slow patches.

| Design | Whole spread (%) | Rim speed (% of average) | Rim spread (%) | Estimated straw loss (mm of water) |
|---|---:|---:|---:|---:|
| Current | 38.5 / 49.9 | 54 / 55 | 61 / 65 | 0.75 / 1.24 |
| Short | 33.9 / 44.5 | 54 / 55 | 59 / 63 | 0.71 / 1.18 |
| Dome | 38.9 / 50.4 | 56 / 57 | 59 / 63 | 0.75 / 1.24 |
| Bowl | 38.6 / 49.8 | 53 / 54 | 63 / 67 | 0.75 / 1.24 |
| Trim | 36.7 / 48.4 | 61 / 64 | 57 / 63 | 0.73 / 1.21 |
| Wide | 35.8 / 47.1 | **70 / 75** | 53 / 58 | 0.68 / 1.12 |
| **Combined** | **31.2 / 41.8** | 68 / 73 | **51 / 55** | 0.65 / 1.07 |
| Taper | 37.3 / 48.3 | 54 / 55 | 61 / 64 | 0.75 / 1.23 |

- Across both flows and all four main feeds, the short flat cut reduces whole-bore spread by **4.2–5.4 percentage points**. The wider layout raises average rim speed by **13–23 points** but that alone does not give the smallest rim spread. It does not eliminate the slow layer against the shell. With an even feed at 6 L/min, short reduces spread inside 22 mm from 46% to 40%, whereas wide gets it to 45%.
- A longer centre slows the middle slightly, but also gives it less room to blend. The opposite cut trades in the other direction. Neither fixes a one-sided feed: at 6 L/min the right half still carries about 55% of the water in **all eight** side-fed cases.
- Estimated straw losses are all around a millimetre of bucket height. The last digits show paired model differences, **not** reliable predictions to hundredths of a millimetre. Uncertain losses entering and leaving the straws matter more than the spread between designs. This is not the head needed to run the whole jet.

### Is it the curve or the gap?

With even feed at 6 L/min, `combined` cuts whole-bore spread from 49.9% to 41.8% (about **16% less variation**, not a 16% longer arc). In all eight main flow/feed combinations it gives the lowest spread both across the disk and at the rim. In 34 matched scenarios including numerical and model sensitivity tests it beats `current` by 5.3–8.1 percentage points. This is a comparison within one model, not 34 independent measurements.

A [follow-up sweep](straw_combinations.csv) fixes the mean gap at 12 mm. Both spacings were tested at five reliefs (−2, −1, 0, 1, 2 mm using the same formula at z=98), three spreading rates, two flows and four feeds: 240 rows, **including repeated controls**. At 6 L/min and even feed, the wider layout's full spread is 41.81, 41.80, 41.85, 41.97 and 42.17%, respectively. A 1 mm bowl technically wins there by 0.05 points over flat, comparable to changing numerical resolution. Across matched wider cases the curve changes the result by −0.65 to +1.08 points. It does not justify a more complicated end face. Changing length also changes the distance available to straighten sideways motion, which this model does not solve.

### How much to trust the ordering

- Changing the assumed spreading rate to 0.7× or 1.5× moves current whole-bore spread at 6 L/min from 50% to roughly 60% or 38%. **The two single-change cases `short` and `wide` can trade places** at 4 L/min: with stronger spreading, or flatter speeds across each hole at release, wide narrowly wins. Do not expect the exact percentages to transfer to a print.
- The taper gains only about 1–2 points in the main model. If the water keeps its incoming profile through the last 2 mm, that gain disappears. A 0.32 mm wall may not print as drawn with a 0.4 mm nozzle. Check actual paths and deposited width, shell bonding and support-post locations before printing any alternative.
- The straight passages can also suppress sideways motion. Shorter or wider cells might let more of it through; this model **cannot** measure that cost. Use the current geometry as the physical control. Compare the combination and then its two individual changes with the same open gravity feed and aim. Purge bubbles, test both straight and bent hoses at 4 and 6 L/min, repeat each run, and record bucket height and the distance to the first persistent ripple or breakup. Reject a gain in this score if the actual stream gets worse.

## What about cocktail straws?

The [round-straw reference](straw_round.csv) uses the 109 centres in `example_straws()` (4 mm pitch, 3.96 mm OD, 3.36 mm ID). A circle has a known parabolic exit profile. Give each straw equal flow, then vary the fraction of the total flowing **between** them. For this sensitivity check spread that fraction uniformly over the gaps, including the outside edge. The same mixing model follows both kinds of opening. Keep 10 or 12 mm free after the ends; use both flow rates and 480 and 720 points across. This is **not** the assembled modular jet: no retaining grid, no measured gap-flow split, no sideways motion or pressure model for the gaps. The real gaps are unlikely to have uniform speeds.

| 6 L/min, even feed, 12 mm to blend | Speed spread before nozzle | Average speed at rim relative to whole bore |
|---|---:|---:|
| Short + wide printed honeycomb | 41.8% | 73% |
| Round straws, all flow inside | 69.9% | 18% |
| Round straws, 10% between | 56.9% | 39% |
| Round straws, 20% between | 45.0% | 59% |
| Round straws, 30% between | 35.4% | 79% |

With 20% between the straws, the printed candidate has the more even speed distribution. At 30%, the ranking reverses. The advantage of printed cells is a controlled flow path right out to the edge. The model cannot establish that they beat every hand-packed bundle.

## Check printability separately

[Experimental end samples](straw_exits.scad) reproduce the top of the straight passages, not the whole jet. Their 11 mm sleeve starts at the equivalent of z=93 mm. They are **not** inserts for the production print and cannot test the vane/gyroid start or the water arc. Choose `current`, `short`, `dome`, `bowl`, `trim`, `wide`, `taper` or `combined` in OpenSCAD. For example, with an existing scratch directory `$OUT`:

```sh
openscad --backend=Manifold --hardwarnings --export-format binstl \
  -D 'design="combined"' -o "$OUT/combined.stl" simulation/straw_exits.scad
prusa-slicer --info "$OUT/combined.stl"
```

All eight test meshes were single, closed, repair-free solids. PrusaSlicer 2.9.4 kept all 163 passages below the cut on 0.16 and 0.20 mm slices. At the tapered top it kept the web but drew a line about 0.37–0.38 mm wide (length-weighted mean within 20 mm of the axis), not 0.32 mm. These are commanded widths, not measured plastic. The fluid comparison uses CAD shapes, so treat small taper effects with particular caution.

### Separate full-length A/B candidate

The default CAD and shipped STL are the control. To build the experimental `combined` jet **outside** `prints/`, from the repository root with a separate existing output directory:

```sh
openscad --backend=CGAL --hardwarnings --export-format binstl \
  -D 'PART="unified"' -D 'u_hex_d=3.08' -D 'u_hex_h=33' -D 'u_settle_h=12' \
  -D 'u_hex_trim_r=23.96' -D 'u_hex_limit_r=23.62' \
  -o "$OUT/short-wide.stl" laminar.scad
prusa-slicer --info "$OUT/short-wide.stl"
```

Both height and settling distance must change to keep the same length. Both clipping controls matter: simply increasing diameter to 3.01 with the default cutoff drops 12 openings. The experimental full mesh measured 71.9% open across 163 holes, was manifold with no repairs and had no isolated groups on completed layers at 0.16 and 0.20 mm. It still had 46 and 55 paths without prior contact respectively and the same overhang/fragility warnings as the control. Estimated 101.2 cm³ at 0.16 mm and 18 h 46 min on the MK3S+ 0.20 mm profile. This is **not** a tested replacement. See [scope of path checks](README.md#one-piece-print-checks).

## Reproduce

From the repository root, using Python 3 with NumPy and Shapely 2 (run here with Python 3.9.6, NumPy 2.0.2, Shapely 2.0.7):

```sh
python3 -B simulation/straw_study.py --check-only  # read-only quick verification
python3 -B simulation/straw_study.py               # checks + full sweep + graphic
python3 -B simulation/straw_combinations.py        # paired relief sweep and round reference
```

The first script accepts `--output EXISTING_DIRECTORY` for a separate run. The [follow-up script](straw_combinations.py) writes the 240 relief comparisons and 32 round reference runs next to its source. The [solver](straw_study.py) reads the binary [unified mesh](../prints/unified.stl) only to verify geometry. It writes [271 cases](straw_study.csv), [18 numerical checks](straw_study_checks.csv) and the [figure](straw_study.svg) via a [small standalone renderer](straw_study_plot.py). The three plotted maps are the computed fields, on one speed scale, not drawings of the holes.

## Method and limits

1. **Solve the openings, not rings.** For each distinct clipped polygon solve `−∇²φ = 1` with zero speed on every side. A quadratic particular solution plus exterior logarithmic sources satisfies the equation inside. Fit boundary values by least squares with extra sources near corners. Integrate over triangle fans with 10×10 Gauss points per triangle. With area `A` and mean `k = ⟨φ⟩`, fully developed flow under specific pressure gradient `s` has mean speed `v = s k / ν`. Use `ν = 1 mm²/s`, `g = 9810 mm/s²`. Peak duct Reynolds number in the main runs is about 307, based on `4A/perimeter`. Laminar does not imply fully developed: the entrance length can be comparable to the passage length.
2. **Split a prescribed flow.** In each channel solve `P bᵢ = ν vᵢ ∫ Aᵢ/[A(z) k(z)] dz + K vᵢ²/2`, where `P` is a common pressure scale divided by density, `Aᵢ` and `vᵢ` refer to the straight portion. Bisect `P` until `Σ Aᵢ vᵢ = Q`. Integrate from the end of the arches at 68 mm to the area-mean cut height per hole; for the taper use Simpson's rule in the final 2 mm. `K = 1` is an assumed lumped entrance/development/exit allowance, not fitted data. Report flow-weighted `P bᵢ/g` for this bundle only; no separate loss estimate for the settling space, upstream gyroid, hose or contraction. The four hypothetical driving-pressure multipliers are `1` (even), `1 ± 0.30(1 − 2r²/24²)` (centre or rim high) and `1 + 0.30x/24` (right high), averaged over each opening. They are stress tests, not a solved inlet.
3. **Resolve the tip.** Place each developed profile on a Cartesian grid, zero on plastic, normalized to its individual flow. For the taper, march the final 2 mm through continuously expanding hexagons with fixed outer trim. Use axial speed diffusion in each cross-section, with local mean convection speed from the flow and linearly interpolated end areas. Use distances to the moving walls in the three-point differences, treating excess diagonal stiffness implicitly. A uniform driving term in each hole preserves its flow. This models limited viscous adjustment, not transverse expansion velocities or separation. Its resistance estimate still assumes locally developed sections.
4. **Let adjacent wakes meet.** Advance axial speed `u` by `∂u/∂z = (mν/U) ∇²xy u + c(z)` in the free space, with bulk bore speed `U = Q/A_bore` and `m = 1`. Hold each pixel at its launch value until the **local** cut, including zeros left by the walls. Each neighbour link exchanges speed only after both ends are released. This approximates a curved face without assigning two heights to one wall. It neglects interaction with still-confined neighbours. The explicit five-point update uses halfway no-slip links at the shell, with `c` uniform over released pixels to replace exactly the speed sum lost there. Use step factor `mν Δz/(U h²) ≤ 0.15`; march to 110 mm. Pitch, trimmed corners and wall thickness enter through actual physical distances on the grid. No adjustable blur by design, no periodic boundary and no discarded outer band.
5. **Score the full wetted disk.** The grid follows the 128-sided bore; all speeds are divided by the mean over its included pixels. `full`, `inner` (radius below 22 mm) and `outer` RMS all use that **same** mean. `centre_speed_pct` averages the inner 8 mm radius; `right_flow_pct` is the flow share at positive x. The solver is a steady scalar transport approximation, not a 3D momentum or free-surface solution. It does not predict sideways currents, unsteadiness, roughness, trapped bubbles, the nozzle's feedback on the straws or the exiting arc.

## Checks and sensitivity cases

- Two independent cuts at 70.1 and 99.1 mm each find 163 water polygons. Their total symmetric difference from the reconstructed layout is less than **0.001 mm²** per plane. The alternatives are calculated layouts, not measurements of printed parts.
- The Darcy friction factor times Reynolds number, `2 D_h²/k`, gives 56.91 for a square and 60.22 for a regular hexagon (standard developed-duct values; see Shah & London, *Laminar Flow Forced Convection in Ducts*, 1978). Maximum sampled wall residual is below 0.25% of mean profile; increasing integration order to 16 changes mean conductance by less than 0.0001%.
- A two-dimensional sine mode with known decay on a square, without pressure replacement, gives maximum errors 0.000419, 0.000105 and 0.0000263 at 24, 48 and 96 points across. Marching a straight wall instead of a flare changes the developed field by less than 0.02% in integrated absolute speed. Checks also cover taper extent, per-hole flow and curved symmetry. Every run checks total flow before normalizing.
- `main` uses 480 points across (0.10 mm). `coarse` and `fine` repeat both even flows and the one-sided 6 L/min case with 288 and 720 points. Relative to main, full spread changes by <0.07 points, mean rim speed by <0.10 and rim spread by <0.17. `half_step` halves the step limit for both even flows; full spread changes by <0.06 points. These checks measure numerical sensitivity, not physical uncertainty.
- `no_minor` and `more_minor` set `K` to 0 and 2 (current at 6 L/min even: about 0.9–1.6 mm of water). `less_spread` and `more_spread` set `m` to 0.7 and 1.5. `flatter` mixes equal parts of a uniform and a developed profile **2 mm upstream**, then marches that last segment in all eight cases. `flat_exit` imposes that mix directly at release for the seven untapered designs. These cases use both even flows and the centre-high 6 L/min feed. `frozen_tip` retains the pre-taper speed field despite the wider mouth, keeping the same resistance calculation, for both even flows.
