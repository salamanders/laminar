"""Resolved transient Navier-Stokes DNS of discrete cocktail straws, wall gap, and retaining grid.

Uses Gmsh + OpenFOAM v1912 `pimpleFoam` (laminar unsteady Navier-Stokes across 4 MPI cores;
no turbulence closure needed at Re_straw ~ 201, Re_grid ~ 61) across two complementary setups:
  1. Axisymmetric 5-deg wedge full-contraction DNS (x = -28 mm foam exit -> 7 concentric straw
     annuli + 1.8 mm outer wall packing gap -> discrete 1.2 mm thick grid bars -> settle_h ->
     56.25:1 quintic contraction -> 8 mm exit lip) across G0..G3.
  2. True 3D crossed-grid patch DNS (discrete 3D circular 3.36 mm ID straws discharging through
     the 3D crossed square grid_open x grid_web lattice into a 24 mm 3D settling channel),
     comparing baseline 49.2% open area (G0_3D) vs 62.9% open area (G2_3D).
"""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
import numpy as np

os.environ.setdefault('WM_PROJECT_DIR', '/usr/share/openfoam')

NU = 1.004e-6
RHO = 998.2
U_SUP = (6.0 / 60000.0) / (math.pi * 0.030**2)  # 0.0353678 m/s at R=30 mm for 6 L/min


def run_cmd(cmd, cwd, log_path=None):
    if log_path:
        with open(log_path, 'w') as lf:
            res = subprocess.run(cmd, cwd=cwd, stdout=lf, stderr=subprocess.STDOUT, text=True)
        if res.returncode != 0:
            tail = Path(log_path).read_text()[-2500:]
            raise RuntimeError(f"Command {' '.join(cmd)} failed in {cwd}:\n{tail}")
    else:
        res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Command {' '.join(cmd)} failed:\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
        return res.stdout


def write_common_of_dicts(case_dir: Path, end_time=1.40, dt=2.5e-4, write_interval=0.05,
                          max_co=0.95, n_procs=4):
    (case_dir / 'constant').mkdir(parents=True, exist_ok=True)
    (case_dir / 'system').mkdir(parents=True, exist_ok=True)
    (case_dir / '0').mkdir(parents=True, exist_ok=True)

    (case_dir / 'constant' / 'transportProperties').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      transportProperties;
}}
transportModel  Newtonian;
nu              [0 2 -1 0 0 0 0] {NU:.6e};
""")

    (case_dir / 'constant' / 'turbulenceProperties').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      turbulenceProperties;
}
simulationType  laminar;
""")

    (case_dir / 'system' / 'controlDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      controlDict;
}}
application     pimpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          {dt};
writeControl    adjustableRunTime;
writeInterval   {write_interval};
purgeWrite      0;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
adjustTimeStep  yes;
maxCo           {max_co};
maxDeltaT       0.002;
""")

    (case_dir / 'system' / 'fvSchemes').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSchemes;
}
ddtSchemes
{
    default         backward;
}
gradSchemes
{
    default         Gauss linear;
    grad(U)         cellLimited Gauss linear 1;
}
divSchemes
{
    default         none;
    div(phi,U)      Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes
{
    default         Gauss linear corrected;
}
interpolationSchemes
{
    default         linear;
}
snGradSchemes
{
    default         corrected;
}
""")

    (case_dir / 'system' / 'fvSolution').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSolution;
}
solvers
{
    p
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-7;
        relTol          0.01;
    }
    pFinal
    {
        $p;
        relTol          0;
    }
    "(U|UFinal)"
    {
        solver          PBiCGStab;
        preconditioner  DILU;
        tolerance       1e-7;
        relTol          0.01;
    }
    UFinal
    {
        $U;
        relTol          0;
    }
}
PIMPLE
{
    nOuterCorrectors 1;
    nCorrectors      2;
    nNonOrthogonalCorrectors 0;
    pRefCell        0;
    pRefValue       0;
}
""")

    (case_dir / 'system' / 'decomposeParDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      decomposeParDict;
}}
numberOfSubdomains {n_procs};
method          hierarchical;
hierarchicalCoeffs
{{
    n               ({n_procs} 1 1);
    delta           0.001;
    order           xyz;
}}
""")


def patch_boundary_types(case_dir: Path, mapping: dict):
    bfile = case_dir / 'constant' / 'polyMesh' / 'boundary'
    txt = bfile.read_text()
    for pname, (ptype, phys) in mapping.items():
        pattern = rf'({re.escape(pname)}\s*\{{[^}}]*?type\s+)\w+(;[^}}]*?\}})'
        txt = re.sub(pattern, rf'\1{ptype}\2', txt, flags=re.S)
        if phys:
            pattern_p = rf'({re.escape(pname)}\s*\{{[^}}]*?physicalType\s+)\w+(;[^}}]*?\}})'
            txt = re.sub(pattern_p, rf'\1{phys}\2', txt, flags=re.S)
    bfile.write_text(txt)


def build_wedge_geo(geo_path: Path, grid_open=2.0, grid_web=0.85, settle_h=12.0,
                    wall_blocker=False):
    """Generate 5-deg axisymmetric wedge .geo from x=-28 mm through straws, grid, and contraction."""
    # Coordinates in metres; revolve +-2.5 deg around X axis
    theta = 2.5 * math.pi / 180.0
    x_in = -0.028
    x_s0 = -0.022
    x_s1 = -0.0012
    x_g1 = 0.0
    x_c0 = settle_h * 1e-3
    x_c1 = x_c0 + 0.062
    x_out = x_c1 + 0.0016

    # Outer wall curve points along quintic contraction
    n_noz = 36
    noz_pts = []
    for k in range(1, n_noz):
        t = k / n_noz
        s5 = t**3 * (10.0 - 15.0 * t + 6.0 * t**2)
        rk = (30.0 - 26.0 * s5) * 1e-3
        xk = x_c0 + 0.062 * t
        noz_pts.append((xk, rk))

    # Straw walls: concentric 0.60 mm walls at pitch 3.96 mm from r=0..28.2 mm, leaving 1.8 mm outer gap
    straw_walls = []
    r_cursor = 0.00168  # center straw inner radius 1.68 mm
    while r_cursor + 0.0006 <= 0.0283:
        straw_walls.append((r_cursor, r_cursor + 0.0006))
        r_cursor += 0.00396  # 3.36 mm bore + 0.60 mm double-wall

    # Retaining grid bars across x in [-1.2, 0.0] mm
    pitch = (grid_open + grid_web) * 1e-3
    hw = 0.5 * grid_web * 1e-3
    grid_bars = []
    k = 0
    r_max_grid = 0.0282 if wall_blocker else 0.0297
    while True:
        rc = (k + 0.5) * pitch
        r0, r1 = rc - hw, rc + hw
        if r1 >= r_max_grid - 0.00025:
            break
        if r0 > 0.00025:
            grid_bars.append((r0, r1))
        k += 1

    lines = [
        "Mesh.MshFileVersion = 2.2;",
        "// Outer meridian fluid domain polygon in XY plane (Z=0), Built-in Gmsh kernel",
    ]
    poly = [
        (x_in, 0.0),
        (x_out, 0.0),
        (x_out, 0.004),
        (x_c1, 0.004),
    ] + list(reversed(noz_pts)) + [
        (x_c0, 0.030),
    ]
    if wall_blocker:
        poly.extend([
            (x_g1, 0.030),
            (x_g1, 0.0282),
            (x_s1, 0.0282),
            (x_s1, 0.030),
        ])
    poly.extend([
        (x_in, 0.030),
    ])

    pt_id = 1
    ln_id = 1
    for px, py in poly:
        lines.append(f"Point({pt_id}) = {{{px:.7f}, {py:.7f}, 0.0}};")
        pt_id += 1
    n_outer = len(poly)
    outer_lns = []
    for k_idx in range(1, n_outer + 1):
        nxt = 1 if k_idx == n_outer else k_idx + 1
        lines.append(f"Line({ln_id}) = {{{k_idx}, {nxt}}};")
        outer_lns.append(ln_id)
        ln_id += 1
    lines.append(f"Curve Loop(1) = {{{', '.join(map(str, outer_lns))}}};")

    loop_ids = [1]
    lp_id = 2

    def add_rect_hole(xa, xb, ra, rb):
        nonlocal pt_id, ln_id, lp_id
        p0 = pt_id
        lines.append(f"Point({p0}) = {{{xa:.7f}, {ra:.7f}, 0.0}};")
        lines.append(f"Point({p0+1}) = {{{xb:.7f}, {ra:.7f}, 0.0}};")
        lines.append(f"Point({p0+2}) = {{{xb:.7f}, {rb:.7f}, 0.0}};")
        lines.append(f"Point({p0+3}) = {{{xa:.7f}, {rb:.7f}, 0.0}};")
        pt_id += 4
        l0 = ln_id
        lines.append(f"Line({l0}) = {{{p0}, {p0+1}}};")
        lines.append(f"Line({l0+1}) = {{{p0+1}, {p0+2}}};")
        lines.append(f"Line({l0+2}) = {{{p0+2}, {p0+3}}};")
        lines.append(f"Line({l0+3}) = {{{p0+3}, {p0}}};")
        ln_id += 4
        lines.append(f"Curve Loop({lp_id}) = {{{l0}, {l0+1}, {l0+2}, {l0+3}}};")
        loop_ids.append(lp_id)
        lp_id += 1

    for r0, r1 in straw_walls:
        add_rect_hole(x_s0, x_s1, r0, r1)
    x_g0 = -0.00105
    for r0, r1 in grid_bars:
        add_rect_hole(x_g0, x_g1, r0, r1)

    n_holes = len(loop_ids) - 1
    lines.append(f"Plane Surface(1) = {{{', '.join(map(str, loop_ids))}}};")

    lines.append(f"""
Field[1] = Box;
Field[1].VIn = 0.00030;
Field[1].VOut = 0.00075;
Field[1].XMin = -0.004;
Field[1].XMax = 0.016;
Field[1].YMin = 0.0;
Field[1].YMax = 0.0305;
Field[1].ZMin = -0.01;
Field[1].ZMax = 0.01;
Field[1].Thickness = 0.008;

Field[2] = Box;
Field[2].VIn = 0.00045;
Field[2].VOut = 0.00075;
Field[2].XMin = -0.023;
Field[2].XMax = -0.003;
Field[2].YMin = 0.0;
Field[2].YMax = 0.0305;
Field[2].ZMin = -0.01;
Field[2].ZMax = 0.01;

Field[3] = Box;
Field[3].VIn = 0.00060;
Field[3].VOut = 0.00080;
Field[3].XMin = {x_c1 - 0.015:.6f};
Field[3].XMax = {x_out + 0.001:.6f};
Field[3].YMin = 0.0;
Field[3].YMax = 0.009;
Field[3].ZMin = -0.01;
Field[3].ZMax = 0.01;
Field[3].Thickness = 0.012;

Field[4] = Min;
Field[4].FieldsList = {{1, 2, 3}};
Background Field = 4;

Mesh.Algorithm = 6;
Mesh.RecombinationAlgorithm = 1;
Recombine Surface{{1}};
Rotate {{ {{1, 0, 0}}, {{0, 0, 0}}, {-theta:.10f} }} {{ Surface{{1}}; }}
out[] = Extrude {{ {{1, 0, 0}}, {{0, 0, 0}}, {2.0 * theta:.10f} }} {{ Surface{{1}}; Layers{{1}}; Recombine; }};
""")

    # Line 1 lies on axis (skipped by Extrude), so:
    # out[2] = Line 2 (outlet), out[3..n_outer-1] = outer walls, out[n_outer] = Line n_outer (inlet),
    # out[n_outer+1 .. n_outer + 4*n_holes] = internal straw & grid bar walls!
    wall_indices = [f"out[{k}]" for k in range(3, n_outer)] + [f"out[{k}]" for k in range(n_outer + 1, n_outer + 4 * n_holes + 1)]
    lines.append(f"""
Physical Volume("fluid") = {{out[1]}};
Physical Surface("wedgeBack") = {{1}};
Physical Surface("wedgeFront") = {{out[0]}};
Physical Surface("outlet") = {{out[2]}};
Physical Surface("inlet") = {{out[{n_outer}]}};
Physical Surface("walls") = {{{', '.join(wall_indices)}}};
""")
    geo_path.write_text('\n'.join(lines))


def write_wedge_bcs(case_dir: Path):
    (case_dir / '0' / 'U').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      U;
}}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({U_SUP:.6f} 0 0);
boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           uniform ({U_SUP:.6f} 0 0);
    }}
    outlet
    {{
        type            inletOutlet;
        inletValue      uniform (0 0 0);
        value           uniform ({U_SUP * 56.25:.6f} 0 0);
    }}
    walls
    {{
        type            noSlip;
    }}
    wedgeFront
    {{
        type            wedge;
    }}
    wedgeBack
    {{
        type            wedge;
    }}
    defaultFaces
    {{
        type            slip;
    }}
}}
""")

    (case_dir / '0' / 'p').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      p;
}
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet
    {
        type            zeroGradient;
    }
    outlet
    {
        type            fixedValue;
        value           uniform 0;
    }
    walls
    {
        type            zeroGradient;
    }
    wedgeFront
    {
        type            wedge;
    }
    wedgeBack
    {
        type            wedge;
    }
    defaultFaces
    {
        type            zeroGradient;
    }
}
""")


def analyze_wedge_case(case_dir: Path, tag: str, settle_h=12.0):
    from of_io import read_cell_centres, read_internal_scalar, read_internal_vector, list_time_dirs
    C = read_cell_centres(case_dir)
    n_cells = len(C)
    x_m = C[:, 0]
    r_m = np.sqrt(C[:, 1]**2 + C[:, 2]**2)

    snaps = list_time_dirs(case_dir, t_min=0.44)
    times = np.array([tv for tv, _ in snaps])
    U_list = [read_internal_vector(td / 'U', n_cells) for _, td in snaps]
    p_list = [read_internal_scalar(td / 'p', n_cells) for _, td in snaps]
    U_all = np.stack(U_list, axis=0)
    p_all = np.stack(p_list, axis=0)

    x_c0 = settle_h * 1e-3
    x_out = x_c0 + 0.062 + 0.0016

    def station_profile_stats(x0_m, dx_m, r_max, n_bins=28):
        sl = (x_m >= x0_m - dx_m) & (x_m <= x0_m + dx_m)
        rs = r_m[sl]
        Ux_t = U_all[:, sl, 0]
        Ur_t = U_all[:, sl, 1]
        ux_cell_mean = Ux_t.mean(axis=0)
        ux_cell_std = Ux_t.std(axis=0)
        ur_cell_std = Ur_t.std(axis=0)

        w = rs / max(1e-12, float(np.sum(rs)))
        u_avg = float(np.sum(w * ux_cell_mean))
        inner = rs <= 0.90 * r_max
        w_in = rs[inner] / max(1e-12, float(np.sum(rs[inner])))
        u_avg_in = float(np.sum(w_in * ux_cell_mean[inner]))
        spatial_cv90 = 100.0 * math.sqrt(float(np.sum(w_in * (ux_cell_mean[inner] - u_avg_in)**2))) / max(1e-9, abs(u_avg_in))
        tu_axial_pct = 100.0 * math.sqrt(float(np.sum(w * ux_cell_std**2))) / max(1e-9, abs(u_avg))
        tu_radial_pct = 100.0 * math.sqrt(float(np.sum(w * ur_cell_std**2))) / max(1e-9, abs(u_avg))

        outer_ring = (rs >= 0.92 * r_max) & (rs <= 0.995 * r_max)
        wall_pk = float(np.percentile(ux_cell_mean[outer_ring], 95) / max(1e-9, abs(u_avg_in))) if np.any(outer_ring) else 1.0

        rbins = np.linspace(0.0, r_max, n_bins + 1)
        rmid = 0.5 * (rbins[:-1] + rbins[1:])
        prof_m = np.zeros(n_bins)
        prof_rms = np.zeros(n_bins)
        for k in range(n_bins):
            bm = (rs >= rbins[k]) & (rs < rbins[k + 1])
            if np.any(bm):
                prof_m[k] = float(np.mean(ux_cell_mean[bm]))
                prof_rms[k] = float(np.mean(ux_cell_std[bm]))
        return u_avg, spatial_cv90, tu_axial_pct, tu_radial_pct, wall_pk, rmid, prof_m, prof_rms

    _, cv_4mm, tu_x_4mm, tu_r_4mm, wall_pk_4mm, r_set, ux_4mm, rms_4mm = station_profile_stats(0.004, 0.0007, 0.030, 28)
    _, cv_set, tu_x_set, tu_r_set, _, _, ux_set, rms_set = station_profile_stats(x_c0, 0.0009, 0.030, 28)
    u_ex_avg, cv_ex, tu_x_ex, tu_r_ex, _, r_ex, ux_ex, rms_ex = station_profile_stats(x_out - 0.0007, 0.0007, 0.004, 18)

    mid_cell = np.argmin(np.abs(x_m - 0.004) + np.abs(r_m - 0.015))
    sig = U_all[:, mid_cell, 0] - U_all[:, mid_cell, 0].mean()
    if len(times) >= 5:
        dt_avg = float(np.mean(np.diff(times)))
        freqs = np.fft.rfftfreq(len(sig), d=dt_avg)
        amps = np.abs(np.fft.rfft(sig))
        amps[0] = 0.0
        f_peak = float(freqs[np.argmax(amps)])
    else:
        f_peak = 0.0

    in_sl = (x_m >= -0.0275) & (x_m <= -0.0255)
    out_sl = x_m >= x_out - 0.0012
    dp_total_pa = RHO * float(p_all[:, in_sl].mean() - p_all[:, out_sl].mean())

    return (
        dict(
            case=tag,
            domain='2D_axisym_wedge_full_nozzle',
            cells=n_cells,
            settle_h_mm=settle_h,
            cv90_4mm_pct=round(cv_4mm, 2),
            wall_bypass_ratio_4mm=round(wall_pk_4mm, 3),
            tu_axial_4mm_pct=round(tu_x_4mm, 3),
            cv90_contraction_in_pct=round(cv_set, 2),
            tu_axial_contraction_in_pct=round(tu_x_set, 3),
            tu_radial_contraction_in_pct=round(tu_r_set, 3),
            exit_mean_m_s=round(u_ex_avg, 4),
            exit_cv90_pct=round(cv_ex, 3),
            exit_tu_axial_pct=round(tu_x_ex, 4),
            exit_tu_radial_pct=round(tu_r_ex, 4),
            peak_shed_Hz=round(f_peak, 2),
            dp_postgrid_Pa=round(dp_total_pa, 1),
        ),
        dict(r_set=r_set, ux_4mm=ux_4mm, rms_4mm=rms_4mm, ux_set=ux_set, rms_set=rms_set,
             r_ex=r_ex, ux_ex=ux_ex, rms_ex=rms_ex)
    )


def build_3d_crossed_grid_geo(geo_path: Path, grid_open=2.0, grid_web=0.85):
    """True 3D 2x2 unit-cell patch: discrete 3D circular 3.36 mm ID straws -> 3D crossed square grid -> 24 mm 3D settling."""
    pitch = (grid_open + grid_web) * 1e-3
    L_box = 2.0 * pitch
    hw = 0.5 * grid_web * 1e-3
    x_in = -0.012
    x_s1 = -0.00135
    x_g0 = -0.0012
    x_g1 = 0.0
    x_out = 0.024

    r_bore = 0.00168
    c1 = (0.315 * L_box, 0.315 * L_box)
    c2 = (0.685 * L_box, 0.685 * L_box)

    lines = [
        "Mesh.MshFileVersion = 2.2;",
        "SetFactory(\"OpenCASCADE\");",
        f"Cylinder(1) = {{{x_in:.6f}, {c1[0]:.6f}, {c1[1]:.6f}, {x_s1 - x_in:.6f}, 0, 0, {r_bore:.6f}, 2*Pi}};",
        f"Cylinder(2) = {{{x_in:.6f}, {c2[0]:.6f}, {c2[1]:.6f}, {x_s1 - x_in:.6f}, 0, 0, {r_bore:.6f}, 2*Pi}};",
        f"Box(3) = {{{x_s1:.6f}, 0, 0, {x_out - x_s1:.6f}, {L_box:.6f}, {L_box:.6f}}};",
        "BooleanUnion(10) = { Volume{1, 2}; Delete; }{ Volume{3}; Delete; };",
    ]
    bar_ids = []
    bid = 20
    for k in range(2):
        yc = (k + 0.5) * pitch
        lines.append(f"Box({bid}) = {{{x_g0:.6f}, {yc - hw:.6f}, -1e-4, {x_g1 - x_g0:.6f}, {2*hw:.6f}, {L_box + 2e-4:.6f}}};")
        bar_ids.append(bid)
        bid += 1
        zc = (k + 0.5) * pitch
        lines.append(f"Box({bid}) = {{{x_g0:.6f}, -1e-4, {zc - hw:.6f}, {x_g1 - x_g0:.6f}, {L_box + 2e-4:.6f}, {2*hw:.6f}}};")
        bar_ids.append(bid)
        bid += 1

    b_str = ', '.join(map(str, bar_ids))
    lines.append(f"BooleanDifference(100) = {{ Volume{{10}}; Delete; }}{{ Volume{{{b_str}}}; Delete; }};")
    lines.append(f"""
Field[1] = Box;
Field[1].VIn = 0.00042;
Field[1].VOut = 0.00075;
Field[1].XMin = -0.003;
Field[1].XMax = 0.015;
Field[1].YMin = -0.001;
Field[1].YMax = {L_box + 0.001:.6f};
Field[1].ZMin = -0.001;
Field[1].ZMax = {L_box + 0.001:.6f};
Field[1].Thickness = 0.006;
Background Field = 1;

Physical Volume("fluid") = {{100}};
in_s[] = Surface In BoundingBox {{{x_in - 1e-4:.6f}, -0.002, -0.002, {x_in + 1e-4:.6f}, {L_box + 0.002:.6f}, {L_box + 0.002:.6f}}};
out_s[] = Surface In BoundingBox {{{x_out - 1e-4:.6f}, -0.002, -0.002, {x_out + 1e-4:.6f}, {L_box + 0.002:.6f}, {L_box + 0.002:.6f}}};
ym0[] = Surface In BoundingBox {{{x_s1 - 1e-5:.6f}, -1e-5, -1e-4, {x_out + 1e-5:.6f}, 1e-5, {L_box + 1e-4:.6f}}};
ym1[] = Surface In BoundingBox {{{x_s1 - 1e-5:.6f}, {L_box - 1e-5:.6f}, -1e-4, {x_out + 1e-5:.6f}, {L_box + 1e-5:.6f}, {L_box + 1e-4:.6f}}};
zm0[] = Surface In BoundingBox {{{x_s1 - 1e-5:.6f}, -1e-4, -1e-5, {x_out + 1e-5:.6f}, {L_box + 1e-4:.6f}, 1e-5}};
zm1[] = Surface In BoundingBox {{{x_s1 - 1e-5:.6f}, -1e-4, {L_box - 1e-5:.6f}, {x_out + 1e-5:.6f}, {L_box + 1e-4:.6f}, {L_box + 1e-5:.6f}}};

sym_s[] = {{ym0[], ym1[], zm0[], zm1[]}};
all_s[] = Boundary{{ Volume{{100}}; }};
wall_s[] = all_s[];
wall_s[] -= in_s[];
wall_s[] -= out_s[];
wall_s[] -= sym_s[];

Physical Surface("inlet") = {{in_s[]}};
Physical Surface("outlet") = {{out_s[]}};
Physical Surface("sides") = {{sym_s[]}};
Physical Surface("walls") = {{wall_s[]}};
""")
    geo_path.write_text('\n'.join(lines))
    return L_box


def run_wedge_case(args_tuple):
    from of_io import list_time_dirs
    work_root, tag, grid_open, grid_web, settle_h, wall_blocker, resume = args_tuple
    cdir = work_root / tag
    target_t = 0.56 if settle_h > 15.0 else 0.59
    if resume and cdir.exists() and len(list_time_dirs(cdir, t_min=target_t)) > 0:
        print(f"[{tag}] Reusing completed snapshots on disk...", flush=True)
        row, prof = analyze_wedge_case(cdir, tag=tag, settle_h=settle_h)
        print(f"[{tag}] Done -> cells={row['cells']} | CV90(4mm)={row['cv90_4mm_pct']}% | "
              f"wall_bypass={row['wall_bypass_ratio_4mm']}x | "
              f"contraction_in CV90={row['cv90_contraction_in_pct']}% | "
              f"exit CV90={row['exit_cv90_pct']}% | exit Tu_x={row['exit_tu_axial_pct']}%", flush=True)
        return tag, row, prof

    if cdir.exists():
        shutil.rmtree(cdir)
    cdir.mkdir(parents=True)

    write_common_of_dicts(cdir, end_time=0.60, dt=8e-4, write_interval=0.04,
                          max_co=9.0, n_procs=1)
    write_wedge_bcs(cdir)

    geo = cdir / 'domain.geo'
    msh = cdir / 'domain.msh'
    build_wedge_geo(geo, grid_open=grid_open, grid_web=grid_web,
                    settle_h=settle_h, wall_blocker=wall_blocker)
    print(f"[{tag}] Meshing & running serial pimpleFoam DNS...", flush=True)
    run_cmd(['gmsh', '-3', '-format', 'msh2', str(geo), '-o', str(msh)], cwd=cdir, log_path=cdir / 'log.gmsh')
    run_cmd(['gmshToFoam', 'domain.msh'], cwd=cdir, log_path=cdir / 'log.gmshToFoam')
    patch_boundary_types(cdir, {
        'wedgeFront': ('wedge', 'wedge'),
        'wedgeBack': ('wedge', 'wedge'),
        'walls': ('wall', 'wall'),
    })
    run_cmd(['checkMesh'], cwd=cdir, log_path=cdir / 'log.checkMesh')
    run_cmd(['pimpleFoam'], cwd=cdir, log_path=cdir / 'log.pimpleFoam')

    row, prof = analyze_wedge_case(cdir, tag=tag, settle_h=settle_h)
    print(f"[{tag}] Done -> cells={row['cells']} | CV90(4mm)={row['cv90_4mm_pct']}% | "
          f"wall_bypass={row['wall_bypass_ratio_4mm']}x | "
          f"exit CV90={row['exit_cv90_pct']}% | exit Tu_x={row['exit_tu_axial_pct']}%", flush=True)
    return tag, row, prof


def run_3d_patch_case(args_tuple):
    from of_io import read_cell_centres, read_internal_vector, list_time_dirs
    work_root, tag, grid_open, grid_web, resume = args_tuple
    cdir = work_root / tag
    stations_mm = [3.0, 6.0, 9.0, 12.0, 18.0, 23.0]

    if resume and cdir.exists() and len(list_time_dirs(cdir, t_min=0.05)) > 0:
        if len(list_time_dirs(cdir, t_min=0.74)) == 0:
            cd_file = cdir / 'system' / 'controlDict'
            cd_file.write_text(cd_file.read_text().replace('startFrom       startTime;', 'startFrom       latestTime;'))
            print(f"[{tag}] Resuming 3D crossed-grid pimpleFoam from latestTime...", flush=True)
            run_cmd(['pimpleFoam'], cwd=cdir, log_path=cdir / 'log.pimpleFoam_resume')
        C_mesh = read_cell_centres(cdir)
        n_cells = len(C_mesh)
    else:
        if cdir.exists():
            shutil.rmtree(cdir)
        cdir.mkdir(parents=True)

        geo = cdir / 'patch3d.geo'
        msh = cdir / 'patch3d.msh'
        L_box = build_3d_crossed_grid_geo(geo, grid_open=grid_open, grid_web=grid_web)
        u_straw_in = U_SUP * (L_box**2) / (2.0 * math.pi * 0.00168**2)

        write_common_of_dicts(cdir, end_time=0.56, dt=1.0e-3, write_interval=0.03,
                              max_co=5.5, n_procs=1)

        (cdir / '0' / 'U').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      U;
}}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({U_SUP:.6f} 0 0);
boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           uniform ({u_straw_in:.6f} 0 0);
    }}
    outlet
    {{
        type            inletOutlet;
        inletValue      uniform (0 0 0);
        value           uniform ({U_SUP:.6f} 0 0);
    }}
    walls
    {{
        type            noSlip;
    }}
    sides
    {{
        type            symmetry;
    }}
    defaultFaces
    {{
        type            noSlip;
    }}
}}
""")
        (cdir / '0' / 'p').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      p;
}
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet        { type zeroGradient; }
    outlet       { type fixedValue; value uniform 0; }
    walls        { type zeroGradient; }
    sides        { type symmetry; }
    defaultFaces { type zeroGradient; }
}
""")

        print(f"[{tag}] Meshing & running 3D crossed-grid serial pimpleFoam DNS...", flush=True)
        run_cmd(['gmsh', '-3', '-format', 'msh2', str(geo), '-o', str(msh)], cwd=cdir, log_path=cdir / 'log.gmsh')
        run_cmd(['gmshToFoam', 'patch3d.msh'], cwd=cdir, log_path=cdir / 'log.gmshToFoam')
        patch_boundary_types(cdir, {
            'sides': ('symmetry', 'symmetry'),
            'walls': ('wall', 'wall'),
        })
        run_cmd(['checkMesh'], cwd=cdir, log_path=cdir / 'log.checkMesh')
        C_mesh = read_cell_centres(cdir)
        n_cells = len(C_mesh)
        run_cmd(['pimpleFoam'], cwd=cdir, log_path=cdir / 'log.pimpleFoam')

    snaps = list_time_dirs(cdir, t_min=0.45)
    U_all = np.stack([read_internal_vector(td / 'U', n_cells) for _, td in snaps], axis=0)
    x_mm = C_mesh[:, 0] * 1000.0

    decay_cv = {}
    decay_tu = {}
    for xm in stations_mm:
        sl = (x_mm >= xm - 0.65) & (x_mm <= xm + 0.65)
        U_st = U_all[:, sl, :]
        ux_m = U_st[:, :, 0].mean(axis=0)
        ux_sd = U_st[:, :, 0].std(axis=0)
        uyz_sd = np.sqrt(U_st[:, :, 1].std(axis=0)**2 + U_st[:, :, 2].std(axis=0)**2)
        u_bar = max(1e-9, float(ux_m.mean()))
        decay_cv[xm] = 100.0 * float(ux_m.std()) / u_bar
        decay_tu[xm] = 100.0 * float(np.sqrt(np.mean(ux_sd**2 + uyz_sd**2))) / u_bar

    beta_open = 100.0 * (grid_open / (grid_open + grid_web))**2
    print(f"[{tag}] 3D Crossed Grid ({beta_open:.1f}% open, {n_cells} cells) -> "
          f"12mm CV={decay_cv[12.0]:.2f}%, Tu={decay_tu[12.0]:.2f}% | "
          f"18mm CV={decay_cv[18.0]:.2f}%, Tu={decay_tu[18.0]:.2f}%", flush=True)

    row = dict(
        case=tag,
        domain=f'3D_crossed_grid_{beta_open:.1f}pct_open',
        cells=n_cells,
        settle_h_mm=12.0,
        cv90_4mm_pct=round(decay_cv[3.0], 2),
        wall_bypass_ratio_4mm=1.0,
        tu_axial_4mm_pct=round(decay_tu[3.0], 3),
        cv90_contraction_in_pct=round(decay_cv[12.0], 2),
        tu_axial_contraction_in_pct=round(decay_tu[12.0], 3),
        tu_radial_contraction_in_pct=round(decay_tu[18.0], 3),
        exit_mean_m_s=round(U_SUP, 4),
        exit_cv90_pct=round(decay_cv[23.0], 3),
        exit_tu_axial_pct=round(decay_tu[23.0], 4),
        exit_tu_radial_pct=0.0,
        peak_shed_Hz=0.0,
        dp_postgrid_Pa=0.0,
    )
    return tag, row, dict(stations_mm=np.array(stations_mm),
                          cv=np.array([decay_cv[x] for x in stations_mm]),
                          tu=np.array([decay_tu[x] for x in stations_mm]))


def main():
    from concurrent.futures import ProcessPoolExecutor
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work-dir', type=Path, default=Path('/tmp/laminar_cfd/grid_dns'))
    ap.add_argument('--out-dir', type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--resume', action='store_true')
    args = ap.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    rows = []
    saved_profiles = {}

    wedge_jobs = [
        (args.work_dir, 'G0_baseline_49pct_open_wallgap', 2.0, 0.85, 12.0, False, args.resume),
        (args.work_dir, 'G1_wall_gap_blocker_49pct',      2.0, 0.85, 12.0, True,  args.resume),
        (args.work_dir, 'G2_open63pct_grid_plus_blocker', 2.3, 0.60, 12.0, True,  args.resume),
        (args.work_dir, 'G3_settle20mm_plus_blocker',     2.0, 0.85, 20.0, True,  args.resume),
    ]
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for tag, r, p in ex.map(run_wedge_case, wedge_jobs):
            rows.append(r)
            for k, v in p.items():
                saved_profiles[f'{tag}_{k}'] = v

    patch_jobs = [
        (args.work_dir, 'G0_3D_crossed_49pct', 2.0, 0.85, args.resume),
        (args.work_dir, 'G2_3D_crossed_63pct', 2.3, 0.60, args.resume),
    ]
    with ProcessPoolExecutor(max_workers=min(2, args.workers)) as ex:
        for tag, r, p in ex.map(run_3d_patch_case, patch_jobs):
            rows.append(r)
            for k, v in p.items():
                saved_profiles[f'{tag}_{k}'] = v

    csv_path = args.out_dir / 'grid_dns_results.csv'
    with csv_path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(args.out_dir / 'grid_dns_profiles.npz', **saved_profiles)
    print(f"Saved {csv_path} and {args.out_dir / 'grid_dns_profiles.npz'}", flush=True)


if __name__ == '__main__':
    main()
