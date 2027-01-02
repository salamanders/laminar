# Unified 199 · experimental one-piece jet

[Full print](unified-199.stl) · [Small sample](sample.stl) · [Rotatable cutaway for Mac Quick Look](cutaway.usdz) · [Model comparison](../../simulation/duct3d.md)

![Unified 199 cutaway, inlet, channel ends and rim](unified-199.png)

**What changed:** 199 parallel channels, 2.68 mm across each full opening, 0.52 mm webs, 30 mm long including entrance arches. The flat ends leave 15 mm for the streams to blend. The housing stays 53.6 × 152.4 mm. The revised spacing needs slightly larger entrance posts. This is a separate candidate, not a change to the [163-channel production jet](../../prints/unified.stl).

**Why this one:** of the combinations tested, this one balanced even flow, damping of weak sideways motion and printability. At 6 L/min with an even feed, speed variation before the nozzle fell from about 50% to 31% in the model. That is **not** a prediction of how far the jet stays clear. Smaller holes can catch strings and debris.

## Before committing to a long print

1. For an untested hose, print the [full-width inlet sample](../../prints/inlet_test.stl) first. Check it by hand with a flat garden-hose washer. The thread and seat are unchanged.
2. Print [sample.stl](sample.stl) upright as supplied, flat bottom down. It cuts the actual candidate from 43.2 to 70.2 mm up, including the gyroid, new posts and first hex walls. It has a thin sleeve; it does not test every channel. Check for open holes and loose or sagging strands. If it fails, do not proceed.
3. Print [unified-199.stl](unified-199.stl) upright, wide hose foot on the bed and 8 mm outlet up. **Do not print the cutaway or add inaccessible internal supports.** Start with dry PETG, a 0.4 mm nozzle, Arachne, 5 perimeters and 25% gyroid infill. Inspect the last outlet loop and seam. PrusaSlicer 2.9.4 still flags thin walls and overhangs on the jet and loose extrusions on the sample. The path checks cannot prove that the plastic sticks.

| MK3S+ 0.20 mm Quality, Generic PETG | Filament | Estimated time |
|---|---:|---:|
| Small sample | 4.76 cm³ | 1 h 26 min |
| Whole jet | 100.92 cm³ | 19 h 33 min |

Use clean water from an **open gravity bucket**, never tap pressure or compressed air. Purge bubbles and support the body independently. Compare with the production jet at the same angle and measured flow (one litre in 15 or 10 seconds). Repeat straight and bent hose runs. Compare the first persistent ripple against a ruler, spray and required bucket height. Stop on leakage, bulging or blockage. Do not cap the outlet.

## Rebuild without replacing production files

From the repository root, with BOSL2 installed and `$OUT` set to a separate existing directory:

```sh
openscad --backend=CGAL --hardwarnings --export-format binstl \
  -D 'PART="unified"' -D 'u_hex_d=2.68' -D 'u_hex_h=30' -D 'u_settle_h=15' \
  -D 'u_hex_trim_r=23.96' -D 'u_hex_limit_r=23.081' -D 'u_post_r=0.48' \
  -o "$OUT/unified-199.stl" laminar.scad
openscad --backend=Manifold --hardwarnings --export-format binstl \
  -D "mesh=\"$OUT/unified-199.stl\"" -o "$OUT/sample.stl" experiments/unified-199/sample.scad
prusa-slicer --info "$OUT/unified-199.stl" "$OUT/sample.stl"
blender -b --factory-startup --python-exit-code 1 -P simulation/check_mesh.py -- "$OUT/unified-199.stl" "$OUT/sample.stl"
```

Use an absolute path for `$OUT`. Check both export logs for warnings or errors. The verification [instructions](../../simulation/README.md#one-piece-print-checks) include a G-code check; run it on your own profile. The [sample cutter](sample.scad) is specific to this variant. Do not use the 163-channel sample to judge these arches.
