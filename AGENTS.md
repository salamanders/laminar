# Repository Guidelines

## Keep Homepage Visuals in Sync with CAD & STL Changes
- Whenever [laminar.scad](laminar.scad) or any file in `prints/*.stl` is updated, regenerate the affected preview renders ([cutaway.png](cutaway.png), [exploded.png](exploded.png), [annular.png](annular.png)) from the actual updated STLs and update [README.md](README.md) (descriptions, part counts, dimensions, filament estimates, and links) in the **same commit** before pushing.
- Never push geometry changes that leave the GitHub homepage README showing outdated parts or an older assembly layout.
- If a simulation produces a before/after flow image (e.g. [simulation/improved_flow.png](simulation/improved_flow.png)), embed or link it prominently from [README.md](README.md) when it illustrates the current design.

## Plain-English Communication
- In chat and user-facing image labels, explain fluid-dynamics results in everyday physical terms (e.g. extra bucket height instead of `Pa` head loss, corkscrew spin instead of swirl ratio, water sneaking around straw edges instead of wall bypass ratio, sideways clinging on the rim instead of wetting creep). Keep detailed technical metrics and solver parameters in [simulation/README.md](simulation/README.md) and CSV files.

## Geometry & Mesh Safety Checks
- After exporting any STL from [laminar.scad](laminar.scad) (with BOSL2, `--hardwarnings`, zero warnings), run `prusa-slicer --info prints/*.stl` and confirm `manifold = yes`, `number_of_parts = 1`, zero repair fields, and zero supports, plus zero boolean interference across assembled part pairs.
- Do not modify [laminar.scad](laminar.scad) or overwrite `prints/*.stl` during exploratory simulations until the user picks which changes to apply.
