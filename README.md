# Garden hose laminar jet

A serviceable, 3D-printable fountain jet for a **male US ¾″ garden hose end** (11½ TPI, not pipe thread or BSP). The compact, boltless two-piece screw-together housing is **142 mm long** with a **67.0 mm fluted screw ring** over a **57.2 mm jar body** and an **8 mm exit** (`29%` shorter, `24%` narrower, and `62%` less filament than the original `199 × 88 mm` body), using matched smooth S-curves at both ends to expand, condition, and re-accelerate the flow into a clear, steady arc.

![Cutaway from female hose socket at left through the orange annular distributor, green optional gyroid puck, aquarium foam, cocktail straws, and 45-degree beveled 8 mm outlet at right](cutaway.png)

**Water moves left to right.** The 18 mm inlet expands smoothly along a compact 24 mm C2 S-curve hull into a 51.6 mm chamber (48 mm water bore). The orange curved annular distributor splits and guides the flow across the full cross-section, the optional green 7.5 mm gyroid puck shuttles flow sideways to calm bent-hose surges, the speckled teal aquarium foam (~8 mm, or 15 mm without the puck) evens out remaining wakes, and the packed 28 mm cocktail straws suppress sideways motion. Like a baby-bottle cap and nipple, [nozzle.stl](prints/nozzle.stl)'s fluted screw ring threads backward onto male threads right around the straight straw jar ([base.stl](prints/base.stl)), so the entire 42 mm quintic S-curve contraction (36:1 area squeeze) sits cleanly in front at a uniform 2.8 mm wall thickness all the way to the 45°-beveled 8 mm lip. Two black seals—a hose washer and a radial piston O-ring on the jar neck—handle all sealing with zero metal fasteners.

> **Use a low-head water source, not a pressurized tap.** The printed thread is a mechanical interface, not a pressure rating. Start with an open bucket feeding a short garden hose by gravity. A partly closed faucet limits flow but does **not** limit static pressure if the foam or outlet blocks. Never cap the outlet, test with compressed air, or leave it unattended. Drain before opening. Not for drinking water.

[See the full flow simulations](simulation/README.md) ([1-piece print-in-place study](simulation/unified_study.png) · [compactness study](simulation/compact_study.png) · [upgrade flow snapshots](simulation/improved_flow.png) · [4-panel campaign](simulation/studies.png)) for the 3D bent-hose, printed hex-honeycomb & graded-gyroid, discrete straw-grid wake, exit-lip wetting, and size-reduction results.

## New: 1-piece print-in-place option (`prints/unified.stl`)

Want to skip cutting straws, buying aquarium foam, and sourcing a `56 × 3 mm` O-ring? **[unified.stl](prints/unified.stl)** prints **upright in one single piece** on any standard **`0.4 mm` nozzle** (`152.4 × 53.6 mm`, `~101.9 cm³` filament, zero supports, zero assembly—just drop in an optional garden-hose washer and thread onto the hose):

![1-piece print-in-place internal cutaway showing the 47 mm bed-anchor foot with female US 3/4-11.5 NH hose threads, 45-degree hose cone seat, open 18 mm inlet, fused 3-passage S-curve distributor, 20 mm graded Sheet-Gyroid, 35 mm shared-wall hex honeycomb tubes, and 42 mm quintic 36:1 nozzle](unified.png)

- **How it replaces the sponge and straws:** Water enters through an open `18 mm` throat (no built-in filter, so use clean water). The fused 3-passage curved distributor feeds a **`20 mm` coarse-to-dense graded Sheet-Gyroid (`8.5 → 4.8 mm`)** that scrambles `90°` bent-hose tilt down to `2.3%`, followed by **`35 mm` of shared-wall `3.0 mm` hexagonal tubes** (`74%` open area vs. `59%` for round straws). Because the hex walls fuse directly into the `53.6 mm` outer barrel, **no downstream retaining grid is needed**—cutting pre-nozzle wake ripple by `45%` (`35.3% → 19.5%`) even on a stock `0.4 mm` nozzle.
- **Prints without supports:** nearly every honeycomb wall junction stands on a slim post rising from the gyroid below, and the walls arch between posts at `45°`. The first few millimetres of the gyroid still have some tiny overhangs that PrusaSlicer flags, so print **[overhang_test.stl](prints/overhang_test.stl)** first: a small plug with the same vane tips, gyroid, and honeycomb start (about `1.5 h` on a Prusa MK3S+). Look through it; you should see clear honeycomb holes and no loose strands.
- **When to pick Modular vs. Unified:** Print **[unified.stl](prints/unified.stl)** for the simplest zero-hardware build (about `19.5 h` at `0.20 mm` layers on a Prusa MK3S+, per PrusaSlicer's own printer profile; faster printers take less). Pick the **5-part Modular Mini-Jet** below if you run dirty pond/well water and want to unscrew the housing in 3 seconds to rinse a real aquarium sponge.

*The study image below was made before the inlet strainer was removed. Its no-strainer run needed about `1.8 cm` less bucket height, with nearly the same flow evenness.*

![1-piece print-in-place fluid simulation and PrusaSlicer benchmark study across 0.4 mm, 0.3 mm, and 0.2 mm printer nozzles](simulation/unified_study.png)

![Size-reduction fluid simulation study comparing the 141 x 70 mm 20%-narrower Mini-Jet against larger builds](simulation/compact_study.png)

![Before and after fluid simulation showing the gyroid puck, upgraded sleeve grid with outer blocker ring, and 45-degree beveled nozzle tip](simulation/improved_flow.png)

## Print the fit test first

Print [fit_test.stl](prints/fit_test.stl) and push in a flat rubber garden-hose washer (about 25 mm OD × 16 mm ID × 3 mm thick). With the water off, thread it onto your hose by hand. It should turn several times and compress the washer before the hose shoulder hits the plastic. Check for a contact mark on the washer. Don't wrench it on or rely on tape to seal parallel threads.

If it binds, first confirm the thread standard and remove stray filament. Then increase `hose_clearance` in [laminar.scad](laminar.scad) by 0.1 mm at a time (or decrease if loose)—that's a **diametral** allowance. If the hose bottoms before reaching the washer, reduce `seat_depth` to match the measured reach and retest. Regenerate `fit_test.stl` and `base.stl` (or `unified.stl`) with the final values; never scale the STLs.

## Parts for one jet

![Exploded assembly of the five printed parts (one optional gyroid puck) and four store-bought items in assembly order](exploded.png)

| Print | Bed orientation (as supplied) | Size / Filament* | Function |
| --- | --- | --- | --- |
| [fit_test.stl](prints/fit_test.stl) | Base down, threads up | 38 × 15.6 mm / 8.9 cm³ | Print first to dial in hose thread fit |
| [overhang_test.stl](prints/overhang_test.stl) | Flat face down | 22.8 × 27.0 mm / 4.9 cm³ | Print before `unified.stl` to check its no-support gyroid and honeycomb |
| **[unified.stl](prints/unified.stl)** *(1-piece alternative)* | **Hose foot down (`z = 0`), 8 mm tip up** | **53.6 × 152.4 mm / 101.9 cm³** | **Complete 1-piece print-in-place jet (replaces all 5 parts below + sponge, straws & O-ring)** |
| [base.stl](prints/base.stl) | Jar mouth down, socket up | 64.0 × 86.8 mm / 52.9 cm³ | Hose inlet, 24 mm S-curve hull, straw jar with male threads & O-ring groove |
| [annular.stl](prints/annular.stl) | Wide ribbed face down, noses up | 51.0 × 30.8 mm / 6.1 cm³ | Matched 24 mm S-curve annular flow distributor |
| [gyroid.stl](prints/gyroid.stl) | Flat face down *(optional)* | 51.0 × 7.5 mm / 5.0 cm³ | Optional 7.5 mm Sheet-Gyroid pre-mixer puck (pairs with ~8 mm foam in same base) |
| [sleeve.stl](prints/sleeve.stl) | Grid down | 51.0 × 29.2 mm / 7.6 cm³ | 48 mm cartridge for **28 mm** straws (2.3 mm / 62.9%-open grid + 45° outer bevel) |
| [nozzle.stl](prints/nozzle.stl) | Screw ring down, tip up | 67.0 × 76.3 mm / 31.5 cm³ | Fluted female screw cap, O-ring seal bore, uniform 2.8 mm-wall quintic nozzle to 8 mm lip |

*\*PrusaSlicer estimates at 0.4 mm nozzle, 0.16 mm layers, 5 perimeters, 25% infill, zero supports (`101.9 cm³` for 1-piece `unified.stl`, or `103.1 cm³` total for the five modular jet parts / `98.1 cm³` without the optional gyroid puck).*

For the **5-part modular build** (not needed for [unified.stl](prints/unified.stl), which uses only an optional garden-hose washer against its `45°` cone seat), also gather:

- One standard flat rubber garden-hose washer (~25 mm OD × 16 mm ID × 3 mm thick) and one soft **56 mm ID × 3 mm cross-section** metric O-ring (62 mm OD; sits in the 56.8 mm jar-neck groove inside the 61.6 mm smooth female cap bore for 20% nominal radial squeeze).
- Either one **52 mm diameter × 16 mm** disk of clean, freely draining open-cell aquarium filter foam (~20–30 PPI, compresses to 15 mm), **or** one **52 mm × 8–9 mm** foam disk paired with [gyroid.stl](prints/gyroid.stl) right after the distributor (pre-mixes bent-hose surges sideways with zero extra bucket height). No soap, abrasive pads, or loose fibres.
- Straight, single-bore plastic cocktail straws, preferably **3–4 mm OD**—roughly 105–115 cut 28 mm pieces at 4 mm OD, or 185–200 pieces at 3 mm OD, plus spares. Avoid paper, solid stirrers, and corrugated bends. Confirm no straw end slips through the printed 2.3 mm grid.

## Curved annular distributor

![Annular insert standalone on the left and seated inside the S-curve hull on the right](annular.png)

The outer hull ([base.stl](prints/base.stl)), central dome, and two curved vanes all share the same **24 mm C2 cubic-ramped S-curve** (zero slope and curvature at both ends, maximum 38.0° print overhang). Because the 18 mm garden hose only has to expand `7.1×` in area into the 48 mm bore (instead of `11.1×` into a 60 mm bore) and pushes water `1.56×` more briskly through the gyroid, sponge, and 28 mm straws, 3D bent-hose flow unevenness entering the nozzle cone actually drops in half (`5.5% → 2.8%`). Every upstream edge is rounded—a 2:1 elliptical nosecone on the hub, 2.2:1 elliptical leading edges on both vanes, and elliptical tops on all four 3/4-height radial spokes (22.3 mm tall, 1.0 mm thick, hugging the S-curve hull with 0.22 mm radial clearance). The outer seating ring tucks completely behind the 48 mm bore on a 1.8 mm 45° bevel, leaving a flush outer water wall with zero inward step.

Because turbulent garden-hose flow moves faster near the pipe center, the inlet vanes sit slightly inward (`3.15` and `6.10 mm`, giving 1.88 / 2.00 / 2.43 mm radial gaps) so the fast core distributes cleanly without stalling Passage 1:

| Passage | Inlet radii (mm) | Foam-side radii (mm) | Exit area share → CFD flow split (6 L/min) |
| --- | ---: | ---: | ---: |
| Inner | 0.80–2.68 | 2.90–8.00 | 10.8% → 11.5% |
| Middle | 3.63–5.63 | 9.10–15.25 | 29.2% → 31.4% |
| Outer | 6.58–9.00 | 16.35–24.00 | 60.0% → 57.1% |

## Printing and assembly

### FDM starting point

| PrusaSlicer setting | Recommended starting value |
| --- | --- |
| Material | Dry PETG |
| Nozzle diameter | 0.4 mm |
| Layer height | 0.16 mm (0.20 mm first layer; optional 0.10–0.12 mm on final 12 mm of nozzle tip) |
| Extrusion width | 0.45 mm nominal, Arachne variable widths |
| Perimeters | 5 |
| Solid layers | 6 top, 6 bottom |
| Infill | 25% gyroid |
| Supports | **None** |
| Seam position | Aligned (or Scarf joint seam), never Random |
| Elephant's foot compensation | 0.15–0.20 mm if calibrated for your printer |

Prioritize consistent, watertight extrusion over speed. Print both housing halves joint-down as supplied. The coarse threads (4 mm pitch) and flared O-ring groove use 45° slopes so the joint prints without supports. Allow enough cooling time for the small final layers of the nozzle tip and hub dome.

Trim any elephant's foot from the inserts and clear stray strings from the housing threads and smooth seal bore. Test-thread `nozzle.stl` onto `base.stl` dry before inserting the O-ring. If the threads bind, increase `shell_clearance` in [laminar.scad](laminar.scad) by 0.1 mm and reprint `nozzle.stl`. Handle `annular.stl` by its outer rim or ribs, not the thin inlet noses.

For the jet itself, normal horizontal `0.16 mm` layer rings sit inside the slow wall boundary layer and don't need full-cone sanding—only **the last ~10 mm of the vertical Z-seam** and **the sharp 8 mm exit edge** matter. Knock down any inner Z-seam ridge near the throat with rolled 600-grit wet/dry paper, and lightly wet-lap the **flat end face** on fine paper over glass—keeping the inner 8 mm edge square and burr-free without rounding or countersinking the bore—then rinse thoroughly.

### Pack and assemble

1. Set [sleeve.stl](prints/sleeve.stl) **grid down** on a flat table and fill it with square-cut 28 mm cocktail straws (~105–115 at 4 mm OD). Check both ends are open, tap the bundle level, and fill large edge gaps without crushing the straws (no glue). Straws should sit flush with the open rim.
2. Place the rinsed 16 mm foam disk (or ~8 mm foam disk topped with [gyroid.stl](prints/gyroid.stl)) on the open end of the straws, then place [annular.stl](prints/annular.stl) **wide ribbed face down against the gyroid/foam, narrow rounded noses pointing up**.
3. Slide the inverted [base.stl](prints/base.stl) jar down over the stack, hold the retaining grid in place, and flip the assembly upright. The annular ring seats on the 45° bevel and the **45°-beveled retaining grid peeks ~4.5 mm above the jar rim** like a baby-bottle nipple insert, ready to mate flush with the nozzle cap's 45° ceiling.
4. Roll the **56 × 3 mm O-ring** into the neck groove behind the male threads on [base.stl](prints/base.stl), wet it with clean water (or a dab of food-grade silicone grease), and wipe the smooth female seal bore inside [nozzle.stl](prints/nozzle.stl) clean.
5. Thread [nozzle.stl](prints/nozzle.stl) smoothly down onto [base.stl](prints/base.stl) by hand using the fluted screw ring until the 45° stop cone seats firmly (compressing the foam by ~1 mm without crushing the straws). Never force cross-threaded plastic. Seat the hose washer, thread onto the hose by hand, and support the housing independently of the hose.

## First water test

- Outdoors, start with an open reservoir whose water surface sits ~0.5 m above the nozzle. Point the tip straight up to purge trapped air; tilt and gently tap the housing until bubbles stop, then lower into an arc. Stop immediately if you see leaking, bulging, cracking, or falling flow.
- Measure flow by timing 1 litre into a jug (**15 s = 4 L/min; 10 s = 6 L/min**). At 6 L/min, mean speed at the 8 mm lip is **1.99 m/s** (`Re ≈ 15,850`, ideal equal-height 45° range ~40 cm).
- Photograph against a dark background alongside a ruler while holding angle and measured flow constant. A one-sided spray points to an exit-lip nick or seam blob; intermittent white streaks point to trapped air.
- Rinse and dry the foam and straw bundle after use.

## Editing and verification

Open [laminar.scad](laminar.scad) with BOSL2 installed. `PART="section"`, `"assembly"`, `"exploded"`, and `"unified_section"` are inspection views; choose any of `fit_test`, `overhang_test`, `unified`, `base`, `annular`, `gyroid`, `sleeve`, or `nozzle`, render (F6), and export STL. `unified_fdm_nozzle` (`0.4` default, tunable to `0.3` or `0.2`) scales the internal graded Sheet-Gyroid and hex-tube wall width on `unified.stl`; `shell_clearance` adjusts the female cap threads on `nozzle.stl`; `expand_h` adjusts the S-curve expansion length; `use_gyroid` toggles the 7.5 mm gyroid puck + 7.5 mm foam split in the modular assembly views; `cut_len` adjusts the modular base and sleeve; `foam_thick` adjusts the modular base; `grid_open` changes the sleeve; `exit_id` and `lip` change the nozzle tip.

### Mesh check after any CAD edit

After re-exporting STLs, always verify **zero mesh errors** so slicers don't show auto-repair warnings (watch especially for coincident cylindrical or planar surfaces in `union()` calls, which create zero-area degenerate facets):

```sh
for f in prints/*.stl; do prusa-slicer --info "$f"; done
```

Every part must report `manifold = yes`, `number_of_parts = 1`, and **no** repair fields (`degenerate_facets`, `facets_removed`, `edges_fixed`, `facets_reversed`, `backwards_edges`), plus zero open/non-manifold edges or vertices, zero zero-area triangles, and zero self-intersections.

Export `unified.stl` and `overhang_test.stl` as **binary** STLs, because text STL rounding collapses some of their smallest triangles. Also read the OpenSCAD log: `The given mesh is not closed!` means the gyroid was silently left out, even though OpenSCAD still exits successfully.

```sh
openscad --backend=CGAL --hardwarnings --export-format binstl -D 'PART="unified"' -o prints/unified.stl laminar.scad
```

All eight supplied STLs rendered in OpenSCAD with BOSL2 (`--hardwarnings`, zero warnings), passed PrusaSlicer `--info` with `manifold = yes`, `number_of_parts = 1`, zero repairs, and zero supports, passed watertight/winding/Manifold3D topological checks with zero zero-area triangles, and passed 3D boolean zero-interference CAD fit checks across `base.stl`, `nozzle.stl`, `sleeve.stl`, `gyroid.stl`, and `annular.stl`. These are digital geometry checks, not physical fit, pressure, or jet-coherence tests.
