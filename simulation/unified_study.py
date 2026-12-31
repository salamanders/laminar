"""Multi-fidelity CFD & PrusaSlicer feasibility study for a 1-piece Print-in-Place Unified Laminar Jet.

Evaluates replacing ALL store-bought internal media (aquarium sponge, cocktail straws,
retaining grid, O-ring, and housing screw threads) with a single monolithic support-free
FDM print (hose-down with 45-deg cone seat + built-in inlet strainer, 8 mm tip-up):

  Part 1 — Unsteady Discrete Hex-Wall Wake DNS (Gmsh + OpenFOAM pimpleFoam, 6 wedges):
    Compares discrete straw + retaining-grid wakes (Modular Mini-Jet) against gridless
    monolithic hex-honeycomb walls printed with 0.4 mm (0.52 mm walls, blunt vs Arachne-
    tapered crests, 8 vs 11 mm settling), 0.3 mm (0.36 mm walls), and 0.2 mm (0.25 mm walls)
    FDM extruder nozzles through the full 36:1 quintic contraction.

  Part 2 — Full-3D Twisted 90-deg Garden Hose + Inlet Strainer + Pore-Resolved Graded
    Sheet-Gyroid + Hex Honeycomb (OpenFOAM simpleFoam, snappyHexMesh, 7 full-3D cases):
    Directly pits Modular Mini-Jet (gyroid + real 25 PPI sponge + round straws + grid)
    against:
      - Pure graded coarse-to-fine Sheet-Gyroid (NO annular distributor) + hex honeycomb
      - Fused 3-passage annular distributor + 2-stage graded Sheet-Gyroid + hex honeycomb
        across 0.4 mm (142 mm vs 153 mm length, with & without inlet strainer), 0.3 mm,
        and 0.2 mm FDM nozzle resolutions (zero unmodeled sponge!).

  Part 3 — PrusaSlicer G-Code Print-Time, Filament & Retraction Benchmark:
    Slices full-height unified test geometries at 0.4 mm / 0.16 mm, 0.3 mm / 0.12 mm,
    and 0.2 mm / 0.10 mm profiles to quantify real print hours, cm^3, and retractions/layer.
"""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from skimage.measure import marching_cubes

from flow import RHO, NU, guide_f, guide_df
from swirl_head import hose_dp_pa
from of_hose3d import write_ascii_stl, write_binary_stl
from of_grid_dns import write_common_of_dicts, patch_boundary_types
from of_io import read_cell_centres, read_internal_scalar, read_internal_vector, list_time_dirs

os.environ.setdefault('WM_PROJECT_DIR', '/usr/share/openfoam')
Q_M3S = 6.0 / 60000.0  # 6 L/min


def run_cmd(cmd, cwd: Path, log_path=None):
    env = os.environ.copy()
    env['PWD'] = str(cwd.resolve())
    if log_path:
        with open(log_path, 'w') as lf:
            res = subprocess.run(cmd, cwd=cwd, env=env, stdout=lf, stderr=subprocess.STDOUT, text=True)
        if res.returncode != 0:
            tail = Path(log_path).read_text()[-3000:]
            raise RuntimeError(f"Command {' '.join(cmd)} failed in {cwd}:\n{tail}")
    else:
        res = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"Command {' '.join(cmd)} failed:\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
        return res.stdout


# ===========================================================================
# PART 1: Unsteady Discrete Hex-Wall Wake DNS (Gmsh + OpenFOAM pimpleFoam)
# ===========================================================================
def build_unified_wedge_geo(geo_path: Path, flow_r=24.0, settle_h=8.0, nozzle_h=42.0,
                            mode='hex', d_cell=3.20, w_wall=0.52, taper_crest=False):
    """Build 5-deg axisymmetric wedge through final 25 mm of tubes + settling + 36:1 nozzle.

    mode == 'modular': 3.36 mm ID / 0.60 mm paired round-straw walls + 1.8 mm rim gap blocked
                       by 1.2 mm thick 2.3/0.60 mm retaining grid (exact Modular Mini-Jet).
    mode == 'hex':     Gridless monolithic hex honeycomb (inner width d_cell, shared wall w_wall),
                       with partial outer cells < 1.1 mm filled solid at r = flow_r (zero grid!).
    """
    theta = 2.5 * math.pi / 180.0
    r_ch = flow_r * 1e-3
    r_exit = 0.0040
    x_in = -0.0250
    x_c0 = settle_h * 1e-3
    x_c1 = x_c0 + nozzle_h * 1e-3
    x_out = x_c1 + 0.0004  # 0.4 mm land

    tube_walls = []
    grid_bars = []

    if mode == 'modular':
        x_s0, x_s1 = -0.0200, -0.00135
        pitch_s = 0.00396
        r_cursor = 0.00168
        while r_cursor + 0.00060 <= r_ch - 0.0018:
            tube_walls.append((r_cursor, r_cursor + 0.00060, False))
            r_cursor += pitch_s
        # Retaining grid + 1.8 mm outer wall-gap blocker
        pitch_g = 0.00290
        k = 0
        while True:
            rc = (k + 0.5) * pitch_g
            ra, rb = rc - 0.00030, rc + 0.00030
            if ra >= r_ch - 0.0018:
                break
            grid_bars.append((max(0.0002, ra), min(r_ch - 0.00185, rb)))
            k += 1
        grid_bars.append((r_ch - 0.0018, r_ch - 0.00012))
    else:
        # Gridless monolithic hex honeycomb ending right at x = 0.0!
        x_s0, x_s1 = -0.0200, 0.0000
        d_m = d_cell * 1e-3
        w_m = w_wall * 1e-3
        pitch = d_m + w_m
        r_cursor = 0.5 * d_m
        while r_cursor + w_m <= r_ch - 0.0011:
            tube_walls.append((r_cursor, r_cursor + w_m, taper_crest))
            r_cursor += pitch
        # If outer gap between last wall and r_ch is small (< 1.3 mm), fuse outer collar lip smoothly
        last_r1 = tube_walls[-1][1] if tube_walls else 0.0
        rem = r_ch - last_r1
        if 0.00025 < rem < 0.00135:
            # Fused solid outer hex-margin fillet (no narrow sliver cell at outer wall)
            tube_walls[-1] = (tube_walls[-1][0], r_ch - 0.00012, False)

    n_nozzle = 60
    noz_pts = []
    for i in range(1, n_nozzle):
        t = i / n_nozzle
        s = t * t * t * (10.0 + t * (-15.0 + 6.0 * t))
        noz_pts.append((x_c0 + (x_c1 - x_c0) * t, r_ch - (r_ch - r_exit) * s))

    outer_pts = [
        (x_in, 0.0), (x_out, 0.0), (x_out, r_exit), (x_c1, r_exit),
        *reversed(noz_pts),
        (x_c0, r_ch), (x_in, r_ch),
    ]

    lines = ["// Auto-generated Gmsh wedge for Unified vs Modular wake DNS"]
    pt_id = 1
    for x, r in outer_pts:
        lines.append(f"Point({pt_id}) = {{{x:.7f}, {r:.7f}, 0.0}};")
        pt_id += 1
    n_outer = len(outer_pts)

    ln_id = 1
    outer_lns = []
    for i in range(1, n_outer + 1):
        j = 1 if i == n_outer else i + 1
        lines.append(f"Line({ln_id}) = {{{i}, {j}}};")
        outer_lns.append(ln_id)
        ln_id += 1
    lines.append(f"Curve Loop(1) = {{{', '.join(map(str, outer_lns))}}};")

    loop_ids = [1]
    lp_id = 2
    hole_edge_counts = []

    def add_poly_hole(pts):
        nonlocal pt_id, ln_id, lp_id
        p_start = pt_id
        for px, pr in pts:
            lines.append(f"Point({pt_id}) = {{{px:.7f}, {pr:.7f}, 0.0}};")
            pt_id += 1
        m = len(pts)
        l_ids = []
        for k in range(m):
            pa = p_start + k
            pb = p_start + ((k + 1) % m)
            lines.append(f"Line({ln_id}) = {{{pa}, {pb}}};")
            l_ids.append(ln_id)
            ln_id += 1
        lines.append(f"Curve Loop({lp_id}) = {{{', '.join(map(str, l_ids))}}};")
        loop_ids.append(lp_id)
        lp_id += 1
        hole_edge_counts.append(m)

    for r0, r1, tap in tube_walls:
        if tap and (r1 - r0) > 0.00034:
            # Top 1.6 mm Arachne-tapered crest from w_wall down to 0.26 mm
            rm = 0.5 * (r0 + r1)
            ht = 0.00013
            xb_tap = x_s1 - 0.0016
            add_poly_hole([
                (x_s0, r0), (xb_tap, r0), (x_s1, rm - ht),
                (x_s1, rm + ht), (xb_tap, r1), (x_s0, r1)
            ])
        else:
            add_poly_hole([(x_s0, r0), (x_s1, r0), (x_s1, r1), (x_s0, r1)])

    for r0, r1 in grid_bars:
        add_poly_hole([(-0.00120, r0), (0.0, r0), (0.0, r1), (-0.00120, r1)])

    vin_wake = min(0.00026, max(0.00016, 0.55 * w_wall * 1e-3))
    lines.append(f"Plane Surface(1) = {{{', '.join(map(str, loop_ids))}}};")
    lines.append(f"""
Field[1] = Box;
Field[1].VIn = {vin_wake:.6f};
Field[1].VOut = 0.00072;
Field[1].XMin = -0.0035;
Field[1].XMax = {max(0.012, x_c0 + 0.004):.6f};
Field[1].YMin = 0.0;
Field[1].YMax = {r_ch + 0.0005:.6f};
Field[1].ZMin = -0.01;
Field[1].ZMax = 0.01;
Field[1].Thickness = 0.007;

Field[2] = Box;
Field[2].VIn = 0.00040;
Field[2].VOut = 0.00072;
Field[2].XMin = -0.021;
Field[2].XMax = -0.003;
Field[2].YMin = 0.0;
Field[2].YMax = {r_ch + 0.0005:.6f};
Field[2].ZMin = -0.01;
Field[2].ZMax = 0.01;

Field[3] = Box;
Field[3].VIn = 0.00050;
Field[3].VOut = 0.00075;
Field[3].XMin = {x_c1 - 0.014:.6f};
Field[3].XMax = {x_out + 0.001:.6f};
Field[3].YMin = 0.0;
Field[3].YMax = 0.009;
Field[3].ZMin = -0.01;
Field[3].ZMax = 0.01;
Field[3].Thickness = 0.010;

Field[4] = Min;
Field[4].FieldsList = {{1, 2, 3}};
Background Field = 4;

Mesh.Algorithm = 6;
Mesh.RecombinationAlgorithm = 1;
Recombine Surface{{1}};
Rotate {{ {{1, 0, 0}}, {{0, 0, 0}}, {-theta:.10f} }} {{ Surface{{1}}; }}
out[] = Extrude {{ {{1, 0, 0}}, {{0, 0, 0}}, {2.0 * theta:.10f} }} {{ Surface{{1}}; Layers{{1}}; Recombine; }};
""")
    total_hole_edges = sum(hole_edge_counts)
    wall_indices = ([f"out[{k}]" for k in range(3, n_outer)]
                    + [f"out[{k}]" for k in range(n_outer + 1, n_outer + total_hole_edges + 1)])
    lines.append(f"""
Physical Volume("fluid") = {{out[1]}};
Physical Surface("wedgeBack") = {{1}};
Physical Surface("wedgeFront") = {{out[0]}};
Physical Surface("outlet") = {{out[2]}};
Physical Surface("inlet") = {{out[{n_outer}]}};
Physical Surface("walls") = {{{', '.join(wall_indices)}}};
""")
    geo_path.write_text('\n'.join(lines))


def run_unified_dns_worker(job):
    work_root, tag, cfg, resume = job
    cdir = work_root / tag
    flow_r = cfg.get('flow_r', 24.0)
    settle_h = cfg['settle_h']
    nozzle_h = cfg.get('nozzle_h', 42.0)
    u_sup = Q_M3S / (math.pi * (flow_r * 1e-3)**2)
    cr = (flow_r / 4.0)**2

    done = False
    if resume and (cdir / 'constant' / 'polyMesh' / 'owner').exists():
        if list_time_dirs(cdir, t_min=0.56):
            done = True

    if not done:
        if cdir.exists():
            shutil.rmtree(cdir)
        write_common_of_dicts(cdir, end_time=0.60, dt=8.0e-4, write_interval=0.04, max_co=9.0, n_procs=1)
        build_unified_wedge_geo(
            cdir / 'domain.geo', flow_r=flow_r, settle_h=settle_h, nozzle_h=nozzle_h,
            mode=cfg['mode'], d_cell=cfg['d_cell'], w_wall=cfg['w_wall'],
            taper_crest=cfg.get('taper_crest', False))
        run_cmd(['gmsh', '-3', '-format', 'msh2', 'domain.geo', '-o', 'domain.msh'], cdir, cdir / 'log.gmsh')
        run_cmd(['gmshToFoam', 'domain.msh'], cdir, cdir / 'log.gmshToFoam')
        patch_boundary_types(cdir, {
            'wedgeFront': ('wedge', 'wedge'),
            'wedgeBack': ('wedge', 'wedge'),
            'walls': ('wall', 'wall'),
            'inlet': ('patch', 'patch'),
            'outlet': ('patch', 'patch'),
        })
        (cdir / '0' / 'U').write_text(f"""FoamFile
{{
    version     2.0; format ascii; class volVectorField; object U;
}}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({u_sup:.6f} 0 0);
boundaryField
{{
    inlet        {{ type fixedValue; value uniform ({u_sup:.6f} 0 0); }}
    outlet       {{ type inletOutlet; inletValue uniform (0 0 0); value uniform ({u_sup * cr:.6f} 0 0); }}
    walls        {{ type noSlip; }}
    wedgeFront   {{ type wedge; }}
    wedgeBack    {{ type wedge; }}
    defaultFaces {{ type slip; }}
}}
""")
        (cdir / '0' / 'p').write_text("""FoamFile
{
    version     2.0; format ascii; class volScalarField; object p;
}
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet        { type zeroGradient; }
    outlet       { type fixedValue; value uniform 0; }
    walls        { type zeroGradient; }
    wedgeFront   { type wedge; }
    wedgeBack    { type wedge; }
    defaultFaces { type zeroGradient; }
}
""")
        run_cmd(['checkMesh'], cdir, cdir / 'log.checkMesh')
        run_cmd(['pimpleFoam'], cdir, cdir / 'log.pimpleFoam')

    C = read_cell_centres(cdir)
    n_cells = len(C)
    x_m = C[:, 0]
    r_m = np.sqrt(C[:, 1]**2 + C[:, 2]**2)
    snaps = list_time_dirs(cdir, t_min=0.28)
    U_all = np.stack([read_internal_vector(td / 'U', n_cells) for _, td in snaps], axis=0)
    p_all = np.stack([read_internal_scalar(td / 'p', n_cells) for _, td in snaps], axis=0)

    x_c0 = settle_h * 1e-3
    x_out = x_c0 + nozzle_h * 1e-3 + 0.0004
    r_ch = flow_r * 1e-3

    def station_stats(x0_m, dx_m, r_max):
        sl = (x_m >= x0_m - dx_m) & (x_m <= x0_m + dx_m)
        rs = r_m[sl]
        Ux_t = U_all[:, sl, 0]
        Ur_t = U_all[:, sl, 1]
        ux_m = Ux_t.mean(axis=0)
        ux_s = Ux_t.std(axis=0)
        ur_s = Ur_t.std(axis=0)
        w = rs / max(1e-12, float(np.sum(rs)))
        u_avg = float(np.sum(w * ux_m))
        inner = rs <= 0.90 * r_max
        w_in = rs[inner] / max(1e-12, float(np.sum(rs[inner])))
        u_in = float(np.sum(w_in * ux_m[inner]))
        cv90 = 100.0 * math.sqrt(float(np.sum(w_in * (ux_m[inner] - u_in)**2))) / max(1e-9, abs(u_in))
        tu_x = 100.0 * math.sqrt(float(np.sum(w * ux_s**2))) / max(1e-9, abs(u_avg))
        tu_r = 100.0 * math.sqrt(float(np.sum(w * ur_s**2))) / max(1e-9, abs(u_avg))
        return u_avg, cv90, tu_x, tu_r

    _, cv_mid, tux_mid, _ = station_stats(0.0040, 0.0006, r_ch)
    _, cv_set, tux_set, _ = station_stats(x_c0, 0.0007, r_ch)
    _, cv_ex, tux_ex, tur_ex = station_stats(x_out - 0.0003, 0.0003, 0.004)
    in_sl = (x_m >= -0.0245) & (x_m <= -0.0225)
    out_sl = x_m >= x_out - 0.0006
    dp_pa = RHO * float(p_all[:, in_sl].mean() - p_all[:, out_sl].mean())

    open_pct = 59.0 if cfg['mode'] == 'modular' else round(100.0 * (cfg['d_cell'] / (cfg['d_cell'] + cfg['w_wall']))**2, 1)
    return dict(
        case=tag,
        nozzle_fdm_mm=cfg['fdm_noz'],
        mode=cfg['mode'],
        d_cell_mm=cfg['d_cell'],
        w_wall_mm=cfg['w_wall'],
        open_area_pct=open_pct,
        settle_h_mm=settle_h,
        cells=n_cells,
        wake_4mm_cv90_pct=round(cv_mid, 2),
        wake_4mm_tu_pct=round(tux_mid, 3),
        contraction_in_cv90_pct=round(cv_set, 2),
        contraction_in_tu_pct=round(tux_set, 3),
        exit_cv90_pct=round(cv_ex, 3),
        exit_tu_axial_pct=round(tux_ex, 4),
        exit_tu_radial_pct=round(tur_ex, 4),
        dp_posttube_Pa=round(dp_pa, 1),
    )


# ===========================================================================
# PART 2: Full-3D Twisted 90-deg Hose + Strainer + Graded Gyroid + Hex Tubes
# ===========================================================================
def bore_radius_unified_mm(x_mm: np.ndarray, flow_r=24.0, expand_h=24.0,
                           x_exp_end=-44.0, settle_h=8.0, nozzle_h=42.0) -> np.ndarray:
    x_neck = x_exp_end - expand_h
    t_exp = np.clip((x_mm - x_neck) / expand_h, 0.0, 1.0)
    f = guide_f(t_exp)
    r_out = np.where(x_mm < x_neck, 9.0,
                     np.where(x_mm < x_exp_end, 9.0 + (flow_r - 9.0) * f, flow_r))
    t_noz = np.clip((x_mm - settle_h) / nozzle_h, 0.0, 1.0)
    s5 = t_noz**3 * (10.0 - 15.0 * t_noz + 6.0 * t_noz**2)
    r_out = np.where(x_mm > settle_h, flow_r - (flow_r - 4.0) * s5, r_out)
    return r_out


def build_unified_duct_stls(tri_dir: Path, flow_r=24.0, expand_h=24.0,
                            x_exp_end=-44.0, settle_h=8.0, nozzle_h=42.0):
    x_neck = x_exp_end - expand_h
    x_throat = x_neck - 6.0
    x_bend_end = x_throat - 4.0
    x_exit = settle_h + nozzle_h + 0.4

    R_b1 = 58.0
    phis = np.linspace(0.5 * math.pi, math.pi, 36)
    arc1 = np.column_stack([x_bend_end + R_b1 * np.cos(phis), -R_b1 + R_b1 * np.sin(phis), np.zeros_like(phis)])
    R_b2 = 46.0
    psis = np.linspace(0.0, 35.0 * math.pi / 180.0, 18)[1:]
    arc2 = np.column_stack([
        np.full_like(psis, x_bend_end - R_b1),
        -R_b1 - R_b2 * np.sin(psis),
        R_b2 * (1.0 - np.cos(psis)),
    ])
    ang = 35.0 * math.pi / 180.0
    u_dir = np.array([0.0, -math.cos(ang), math.sin(ang)])
    p_end2 = arc2[-1]
    leg = np.array([p_end2 + s * u_dir for s in np.linspace(2.0, 24.0, 12)])
    upstream = np.vstack([leg[::-1], arc2[::-1], arc1[::-1]])

    x_body = np.linspace(x_bend_end + 1.4, x_exit, 180)
    C = np.vstack([upstream, np.column_stack([x_body, np.zeros_like(x_body), np.zeros_like(x_body)])]) * 1e-3
    R = np.concatenate([
        np.full(len(upstream), 9.0),
        bore_radius_unified_mm(x_body, flow_r=flow_r, expand_h=expand_h,
                               x_exp_end=x_exp_end, settle_h=settle_h, nozzle_h=nozzle_h),
    ]) * 1e-3

    tangents = np.zeros_like(C)
    tangents[1:-1] = C[2:] - C[:-2]
    tangents[0] = C[1] - C[0]
    tangents[-1] = C[-1] - C[-2]
    tangents /= np.linalg.norm(tangents, axis=1, keepdims=True)

    n1 = np.zeros_like(C)
    n2 = np.zeros_like(C)
    ref = np.array([0.0, 0.0, 1.0]) if abs(tangents[0, 2]) < 0.9 else np.array([0.0, 1.0, 0.0])
    v0 = np.cross(tangents[0], ref)
    n1[0] = v0 / np.linalg.norm(v0)
    n2[0] = np.cross(tangents[0], n1[0])
    for i in range(1, len(C)):
        v = n1[i - 1] - np.dot(n1[i - 1], tangents[i]) * tangents[i]
        n1[i] = v / np.linalg.norm(v)
        n2[i] = np.cross(tangents[i], n1[i])

    n_theta = 72
    ths = np.linspace(0.0, 2.0 * math.pi, n_theta, endpoint=False)
    cos_t, sin_t = np.cos(ths), np.sin(ths)
    rings = (C[:, None, :]
             + R[:, None, None] * (cos_t[None, :, None] * n1[:, None, :]
                                   + sin_t[None, :, None] * n2[:, None, :]))

    wall_tris = []
    for i in range(len(C) - 1):
        for j in range(n_theta):
            jn = (j + 1) % n_theta
            p00, p01 = rings[i, j], rings[i, jn]
            p10, p11 = rings[i + 1, j], rings[i + 1, jn]
            wall_tris.append([p00, p10, p11])
            wall_tris.append([p00, p11, p01])
    in_tris = [[C[0], rings[0, (j + 1) % n_theta], rings[0, j]] for j in range(n_theta)]
    out_tris = [[C[-1], rings[-1, j], rings[-1, (j + 1) % n_theta]] for j in range(n_theta)]

    tri_dir.mkdir(parents=True, exist_ok=True)
    write_ascii_stl(tri_dir / 'inlet.stl', 'inlet', np.array(in_tris))
    write_ascii_stl(tri_dir / 'outlet.stl', 'outlet', np.array(out_tris))
    write_ascii_stl(tri_dir / 'outerWall.stl', 'outerWall', np.array(wall_tris))

    bbox_min = rings.reshape(-1, 3).min(axis=0) - 0.006
    bbox_max = rings.reshape(-1, 3).max(axis=0) + 0.006
    u_in_vec = (Q_M3S / (math.pi * R[0]**2)) * tangents[0]
    return bbox_min, bbox_max, u_in_vec


def build_unified_obstacle_stl(stl_path: Path, cfg: dict):
    """Build pore-resolved 3D internal STL obstacle:
       - Optional coarse built-in inlet trash strainer at 18 mm hose entrance (2.4 mm holes, 0.7 mm ribs)
       - Optional fused 3-passage curved annular distributor + 4 spokes
       - Pore-resolved 2-stage phase-continuous graded Sheet-Gyroid (or pure all-gyroid diffuser!)
    """
    flow_r = cfg['flow_r']
    expand_h = cfg['expand_h']
    gyroid_h = cfg['gyroid_h']
    foam_h = cfg['foam_h']
    hex_len = cfg['hex_len']
    has_grid = cfg['has_grid']

    x_hex_in = (-1.2 if has_grid else 0.0) - hex_len
    x_foam_in = x_hex_in - foam_h
    x_gyr_in = x_foam_in - gyroid_h
    # In monolithic unified print, there is NO 4.5 mm removable-plate bevel step!
    bevel_h = 4.5 if cfg['modular_ref'] else 0.0
    x_exp_end = x_gyr_in
    x_z0 = x_exp_end - bevel_h
    x_neck = x_z0 - expand_h
    x_land = x_neck - 0.8

    dx_mm = 0.18 if cfg['cell_end'] <= 4.0 else 0.22
    x_min = x_neck - 5.8
    x_max = x_foam_in + 1.2
    r_lim = flow_r + 1.2

    xs = np.arange(x_min, x_max + dx_mm, dx_mm, dtype=np.float32)
    ys = np.arange(-r_lim, r_lim + dx_mm, dx_mm, dtype=np.float32)
    zs = np.arange(-r_lim, r_lim + dx_mm, dx_mm, dtype=np.float32)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
    R = np.sqrt(Y**2 + Z**2)

    t_exp = np.clip((X - x_neck) / expand_h, 0.0, 1.0)
    f = guide_f(t_exp).astype(np.float32)
    df = guide_df(t_exp).astype(np.float32)
    r_hull = np.where(X < x_neck, 9.0,
                      np.where(X < x_z0, 9.0 + (flow_r - 9.0) * f, flow_r)).astype(np.float32)

    solid = np.full(X.shape, -1.0, dtype=np.float32)

    # 1. Optional built-in coarse inlet trash strainer right inside 18 mm throat (x_neck - 4.4 .. x_neck - 3.2)
    if cfg.get('inlet_strainer', False):
        sx0, sx1 = x_neck - 4.4, x_neck - 3.2
        pitch_st, web_st = 3.10, 0.70  # 2.4 mm openings -> blocks leaves/flakes, 60% open
        in_st_ax = (X >= sx0) & (X <= sx1) & (R <= 8.85)
        bar_y = np.abs(((Y + 0.5 * pitch_st) % pitch_st) - 0.5 * pitch_st) <= 0.5 * web_st
        bar_z = np.abs(((Z + 0.5 * pitch_st) % pitch_st) - 0.5 * pitch_st) <= 0.5 * web_st
        solid = np.where(in_st_ax & (bar_y | bar_z), 1.0, solid)

    # 2. Optional 3-passage curved annular distributor + 4 spokes
    if cfg.get('has_distributor', True):
        scale_r = flow_r / 30.0
        hub_exit = 3.60 * scale_r
        z_loc = x_exp_end - X
        z_land = x_exp_end - x_land
        s_hub = np.clip((z_loc - z_land) / 1.5, 0.0, 1.0)
        r_hub = np.where(z_loc > z_land,
                         np.sqrt(np.maximum(0.0, 0.80**2 * (1.0 - s_hub**2))),
                         0.80 + (hub_exit - 0.80) * f)
        in_hub = (X >= x_land - 1.5) & (X <= x_exp_end) & (R <= r_hub)
        solid = np.where(in_hub, 1.0, solid)

        s_vane = np.clip((z_loc - z_land) / 1.1, 0.0, 1.0)
        w_cap = np.sqrt(np.maximum(0.0, 0.95**2 * (1.0 - s_vane**2)))
        for ri, ro in ((3.15, 10.70 * scale_r), (6.10, 19.75 * scale_r)):
            rc = ri + (ro - ri) * f
            slope = (ro - ri) * df / expand_h
            w_body = (0.95 + 0.15 * f) * np.sqrt(1.0 + slope**2)
            w = np.where(z_loc > z_land, w_cap, w_body)
            in_vane = (X >= x_land - 1.1) & (X <= x_exp_end) & (np.abs(R - rc) <= 0.5 * w)
            solid = np.where(in_vane, 1.0, solid)

        x_spoke_start = x_z0 - 0.74 * expand_h
        in_spoke_ax = (X >= x_spoke_start) & (X <= x_exp_end) & (R <= r_hull - 0.22)
        in_spoke_cross = (np.abs(Y) <= 0.50) | (np.abs(Z) <= 0.50)
        solid = np.where(in_spoke_ax & in_spoke_cross, 1.0, solid)

    # 3. Pore-resolved Sheet-Gyroid:
    #    - If has_distributor: fills [x_gyr_in + 0.35 .. x_foam_in - 0.35] with phase-continuous
    #      chirped Sheet-Gyroid morphing from cell_start -> cell_end!
    #    - If NOT has_distributor (All-Gyroid diffuser!): starts halfway up the widening cone
    #      [x_neck + 4.0 .. x_foam_in - 0.35], morphing from coarse 9.2 mm -> dense cell_end!
    if gyroid_h > 0:
        gx0 = (x_gyr_in + 0.35) if cfg.get('has_distributor', True) else (x_neck + 4.0)
        gx1 = x_foam_in - 0.35
        L_g = max(1.0, gx1 - gx0)
        s_g = np.clip((X - gx0) / L_g, 0.0, 1.0)
        c0, c1 = cfg['cell_start'], cfg['cell_end']
        # Transverse cell size uses harmonic mean / dense target; axial phase integrates k(x) smoothly!
        c_xy = 0.5 * (c0 + c1) if c0 != c1 else c0
        k_xy = 2.0 * math.pi / c_xy
        k0 = 2.0 * math.pi / c0
        k1 = 2.0 * math.pi / c1
        phi_x = (X - gx0) * (k0 + 0.5 * (k1 - k0) * s_g)
        g = np.sin(phi_x) * np.cos(k_xy * Y) + np.sin(k_xy * Y) * np.cos(k_xy * Z) + np.sin(k_xy * Z) * np.cos(phi_x)
        # Iso-threshold controls wall thickness: t_wall ~ 2 * iso_thr / (|grad g| ~ 1.25 * k_local)
        k_loc = k0 + (k1 - k0) * s_g
        iso_thr = np.clip(0.62 * cfg['gyr_wall_mm'] * k_loc, 0.24, 0.48)
        in_gyr = (X >= gx0) & (X <= gx1) & (R <= r_hull - 0.28) & (np.abs(g) <= iso_thr)
        solid = np.where(in_gyr, 1.0, solid)

    solid[0, :, :] = -1.0
    solid[-1, :, :] = -1.0
    solid[:, 0, :] = -1.0
    solid[:, -1, :] = -1.0
    solid[:, :, 0] = -1.0
    solid[:, :, -1] = -1.0

    verts, faces, _, _ = marching_cubes(solid, level=0.0, spacing=(dx_mm, dx_mm, dx_mm))
    verts[:, 0] += x_min
    verts[:, 1] -= r_lim
    verts[:, 2] -= r_lim
    verts *= 1e-3
    write_binary_stl(stl_path, verts[faces])
    return x_neck, x_exp_end, x_foam_in, x_hex_in


def run_unified_hose3d_worker(job):
    work_root, tag, cfg, resume = job
    flow_r = cfg['flow_r']
    expand_h = cfg['expand_h']
    gyroid_h = cfg['gyroid_h']
    foam_h = cfg['foam_h']
    hex_len = cfg['hex_len']
    settle_h = cfg['settle_h']
    nozzle_h = cfg['nozzle_h']
    has_grid = cfg['has_grid']

    x_hex_out = -1.2 if has_grid else 0.0
    x_hex_in = x_hex_out - hex_len
    x_foam_in = x_hex_in - foam_h
    x_gyr_in = x_foam_in - gyroid_h
    bevel_h = 4.5 if cfg['modular_ref'] else 0.0
    x_exp_end = x_gyr_in - bevel_h
    x_neck = x_exp_end - expand_h
    x_throat = x_neck - 6.0
    x_exit = settle_h + nozzle_h + 0.4

    cdir = work_root / tag
    done = False
    if resume and (cdir / 'constant' / 'polyMesh' / 'owner').exists():
        snaps = list_time_dirs(cdir, t_min=1.0)
        if snaps and snaps[-1][0] >= 160.0:
            done = True

    if not done:
        if cdir.exists():
            shutil.rmtree(cdir)
        (cdir / '0').mkdir(parents=True, exist_ok=True)
        (cdir / 'constant').mkdir(parents=True, exist_ok=True)
        (cdir / 'system').mkdir(parents=True, exist_ok=True)
        tri_dir = cdir / 'constant' / 'triSurface'
        bbox_min, bbox_max, u_in_vec = build_unified_duct_stls(
            tri_dir, flow_r=flow_r, expand_h=expand_h,
            x_exp_end=x_exp_end, settle_h=settle_h, nozzle_h=nozzle_h)
        build_unified_obstacle_stl(tri_dir / 'obstacle.stl', cfg)

        dx_base = 0.0020 if cfg['cell_end'] <= 4.6 else 0.0024
        nx = max(10, int(math.ceil((bbox_max[0] - bbox_min[0]) / dx_base)))
        ny = max(10, int(math.ceil((bbox_max[1] - bbox_min[1]) / dx_base)))
        nz = max(10, int(math.ceil((bbox_max[2] - bbox_min[2]) / dx_base)))
        x0, y0, z0 = bbox_min
        x1, y1, z1 = bbox_min + np.array([nx, ny, nz]) * dx_base

        (cdir / 'system' / 'blockMeshDict').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class dictionary; object blockMeshDict;
}}
scale 1;
vertices
(
    ({x0:.6f} {y0:.6f} {z0:.6f})
    ({x1:.6f} {y0:.6f} {z0:.6f})
    ({x1:.6f} {y1:.6f} {z0:.6f})
    ({x0:.6f} {y1:.6f} {z0:.6f})
    ({x0:.6f} {y0:.6f} {z1:.6f})
    ({x1:.6f} {y0:.6f} {z1:.6f})
    ({x1:.6f} {y1:.6f} {z1:.6f})
    ({x0:.6f} {y1:.6f} {z1:.6f})
);
blocks ( hex (0 1 2 3 4 5 6 7) ({nx} {ny} {nz}) simpleGrading (1 1 1) );
edges ();
boundary
(
    bgBoundary
    {{
        type patch;
        faces ( (0 3 2 1) (4 5 6 7) (0 1 5 4) (2 3 7 6) (0 4 7 3) (1 2 6 5) );
    }}
);
""")

        r_box = (flow_r + 1.5) * 1e-3
        obs_lvl = 2
        gyr_start_x = x_gyr_in if cfg.get('has_distributor', True) else x_neck
        gyr_geom = f"""
    gyroidZoneBox
    {{
        type searchableBox;
        min ({(gyr_start_x - 1.0)*1e-3:.5f} {-r_box:.5f} {-r_box:.5f});
        max ({(x_foam_in + 1.0)*1e-3:.5f}  {r_box:.5f}  {r_box:.5f});
    }}"""
        gyr_ref = f"""
        gyroidZoneBox {{ mode inside; levels ((1E15 2)); }}"""

        loc_x = 0.5 * settle_h * 1e-3
        (cdir / 'system' / 'snappyHexMeshDict').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class dictionary; object snappyHexMeshDict;
}}
castellatedMesh true;
snap            true;
addLayers       false;
geometry
{{
    inlet.stl     {{ type triSurfaceMesh; name inlet; }}
    outlet.stl    {{ type triSurfaceMesh; name outlet; }}
    outerWall.stl {{ type triSurfaceMesh; name outerWall; }}
    obstacle.stl  {{ type triSurfaceMesh; name obstacle; }}
    distBox
    {{
        type searchableBox;
        min ({(x_neck - 6.0)*1e-3:.5f} {-r_box:.5f} {-r_box:.5f});
        max ({(x_gyr_in + 2.0)*1e-3:.5f} {r_box:.5f} {r_box:.5f});
    }}
    tipBox
    {{
        type searchableBox;
        min ({(x_exit - 24.0)*1e-3:.5f} -0.012 -0.012);
        max ({(x_exit + 2.0)*1e-3:.5f}   0.012  0.012);
    }}{gyr_geom}
}}
castellatedMeshControls
{{
    maxLocalCells       1400000;
    maxGlobalCells      1800000;
    minRefinementCells  5;
    maxLoadUnbalance    0.15;
    nCellsBetweenLevels 2;
    features            ();
    refinementSurfaces
    {{
        inlet     {{ level (1 1); patchInfo {{ type patch; }} }}
        outlet    {{ level (2 2); patchInfo {{ type patch; }} }}
        outerWall {{ level (1 2); patchInfo {{ type wall; }} }}
        obstacle  {{ level (2 {obs_lvl}); patchInfo {{ type wall; }} }}
    }}
    resolveFeatureAngle 35;
    refinementRegions
    {{
        distBox {{ mode inside; levels ((1E15 1)); }}
        tipBox  {{ mode inside; levels ((1E15 2)); }}{gyr_ref}
    }}
    locationInMesh ({loc_x + 0.00037:.5f} 0.00041 -0.00029);
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 3; tolerance 2.0; nSolveIter 30; nRelaxIter 5;
}}
addLayersControls
{{
    relativeSizes true; layers {{}} expansionRatio 1.2; finalLayerThickness 0.3; minThickness 0.1;
    nGrow 0; featureAngle 60; nRelaxIter 3; nSmoothSurfaceNormals 1; nSmoothNormals 3;
    nSmoothThickness 10; maxFaceThicknessRatio 0.5; maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90; nBufferCellsNoExtrude 0; nLayerIter 50;
}}
meshQualityControls
{{
    maxNonOrtho 70; maxBoundarySkewness 20; maxInternalSkewness 4; maxConcave 80;
    minVol 1e-16; minTetQuality -1e30; minArea -1; minTwist 0.01; minDeterminant 0.001;
    minFaceWeight 0.02; minVolRatio 0.01; minTriangleTwist -1; nSmoothScale 4; errorReduction 0.75;
}}
mergeTolerance 1e-6;
""")

        r_cyl = (flow_r + 2.0) * 1e-3
        topo_actions = [f"""
    {{
        name    strawCells;
        type    cellSet;
        action  new;
        source  cylinderToCell;
        sourceInfo {{ p1 ({x_hex_in*1e-3:.5f} 0 0); p2 ({x_hex_out*1e-3:.5f} 0 0); radius {r_cyl:.4f}; }}
    }}
    {{
        name    strawZone;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        sourceInfo {{ set strawCells; }}
    }}"""]
        if foam_h > 0:
            topo_actions.append(f"""
    {{
        name    foamCells;
        type    cellSet;
        action  new;
        source  cylinderToCell;
        sourceInfo {{ p1 ({x_foam_in*1e-3:.5f} 0 0); p2 ({x_hex_in*1e-3:.5f} 0 0); radius {r_cyl:.4f}; }}
    }}
    {{
        name    foamZone;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        sourceInfo {{ set foamCells; }}
    }}""")
        if has_grid:
            topo_actions.append(f"""
    {{
        name    screenCells;
        type    cellSet;
        action  new;
        source  cylinderToCell;
        sourceInfo {{ p1 (-0.0012 0 0); p2 (0.0000 0 0); radius {r_cyl:.4f}; }}
    }}
    {{
        name    screenZone;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        sourceInfo {{ set screenCells; }}
    }}""")

        (cdir / 'system' / 'topoSetDict').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class dictionary; object topoSetDict;
}}
actions
({''.join(topo_actions)}
);
""")

        # Exact Hagen-Poiseuille + entrance/exit loss for round straws vs regular hexagonal tubes!
        d_m = cfg['d_cell'] * 1e-3
        phi_t = cfg['phi_tube']
        shape_c = 32.0 if cfg['modular_ref'] else 29.63  # exact laminar hex duct constant (f*Re = 53.33 -> 29.63)
        d_tube_ax = shape_c / (phi_t * d_m * d_m)
        # Borda-Carnot expansion (1/phi - 1)^2 + sudden contraction 0.5*(1 - phi), distributed over L
        k_minor = (1.0 / phi_t - 1.0)**2 + 0.5 * (1.0 - phi_t)
        f_tube_ax = k_minor / (hex_len * 1e-3)

        fv_blocks = [f"""
strawPorosity
{{
    type            explicitPorositySource;
    active          yes;
    explicitPorositySourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        strawZone;
        type            DarcyForchheimer;
        DarcyForchheimerCoeffs
        {{
            d   ({d_tube_ax:.4e} 1.0e9 1.0e9);
            f   ({f_tube_ax:.3f} 400.0 400.0);
            coordinateSystem
            {{
                type cartesian; origin (0 0 0);
                coordinateRotation {{ type axesRotation; e1 (1 0 0); e2 (0 1 0); }}
            }}
        }}
    }}
}}"""]
        if foam_h > 0:
            foam_k = 1e-7
            d_foam = 1.0 / foam_k
            f_foam = 0.24 / math.sqrt(foam_k)
            fv_blocks.append(f"""
foamPorosity
{{
    type            explicitPorositySource;
    active          yes;
    explicitPorositySourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        foamZone;
        type            DarcyForchheimer;
        DarcyForchheimerCoeffs
        {{
            d   ({d_foam:.4e} {d_foam:.4e} {d_foam:.4e});
            f   ({f_foam:.4f} {f_foam:.4f} {f_foam:.4f});
            coordinateSystem
            {{
                type cartesian; origin (0 0 0);
                coordinateRotation {{ type axesRotation; e1 (1 0 0); e2 (0 1 0); }}
            }}
        }}
    }}
}}""")
        if has_grid:
            fv_blocks.append("""
screenPorosity
{
    type            explicitPorositySource;
    active          yes;
    explicitPorositySourceCoeffs
    {
        selectionMode   cellZone;
        cellZone        screenZone;
        type            DarcyForchheimer;
        DarcyForchheimerCoeffs
        {
            d   (0 0 0);
            f   (683.33 683.33 683.33);
            coordinateSystem
            {
                type cartesian; origin (0 0 0);
                coordinateRotation { type axesRotation; e1 (1 0 0); e2 (0 1 0); }
            }
        }
    }
}""")

        (cdir / 'constant' / 'fvOptions').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class dictionary; object fvOptions;
}}
{''.join(fv_blocks)}
""")

        (cdir / 'constant' / 'transportProperties').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class dictionary; object transportProperties;
}}
transportModel Newtonian;
nu [0 2 -1 0 0 0 0] {NU:.6e};
""")
        (cdir / 'constant' / 'turbulenceProperties').write_text("""FoamFile
{
    version 2.0; format ascii; class dictionary; object turbulenceProperties;
}
simulationType RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs off; }
""")

        u_mag = float(np.linalg.norm(u_in_vec))
        k_in = 1.5 * (0.05 * u_mag)**2
        om_in = math.sqrt(k_in) / (0.09**0.25 * 0.07 * 0.018)
        u_sup = Q_M3S / (math.pi * (flow_r * 1e-3)**2)

        (cdir / '0' / 'U').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class volVectorField; object U;
}}
dimensions [0 1 -1 0 0 0 0];
internalField uniform ({u_sup:.5f} 0 0);
boundaryField
{{
    inlet
    {{
        type flowRateInletVelocity;
        volumetricFlowRate constant {Q_M3S:.8e};
        value uniform ({u_in_vec[0]:.6f} {u_in_vec[1]:.6f} {u_in_vec[2]:.6f});
    }}
    outlet
    {{
        type pressureInletOutletVelocity;
        value uniform (1.989 0 0);
    }}
    "(outerWall|obstacle)" {{ type noSlip; }}
}}
""")
        (cdir / '0' / 'p').write_text("""FoamFile
{
    version 2.0; format ascii; class volScalarField; object p;
}
dimensions [0 2 -2 0 0 0 0];
internalField uniform 0;
boundaryField
{
    inlet                  { type zeroGradient; }
    outlet                 { type fixedValue; value uniform 0; }
    "(outerWall|obstacle)" { type zeroGradient; }
}
""")
        (cdir / '0' / 'k').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class volScalarField; object k;
}}
dimensions [0 2 -2 0 0 0 0];
internalField uniform {k_in:.6e};
boundaryField
{{
    inlet                  {{ type fixedValue; value uniform {k_in:.6e}; }}
    outlet                 {{ type inletOutlet; inletValue uniform {k_in:.6e}; value uniform {k_in:.6e}; }}
    "(outerWall|obstacle)" {{ type kLowReWallFunction; value uniform 1e-10; }}
}}
""")
        (cdir / '0' / 'omega').write_text(f"""FoamFile
{{
    version 2.0; format ascii; class volScalarField; object omega;
}}
dimensions [0 0 -1 0 0 0 0];
internalField uniform {om_in:.6e};
boundaryField
{{
    inlet                  {{ type fixedValue; value uniform {om_in:.6e}; }}
    outlet                 {{ type inletOutlet; inletValue uniform {om_in:.6e}; value uniform {om_in:.6e}; }}
    "(outerWall|obstacle)" {{ type omegaWallFunction; value uniform {om_in:.6e}; }}
}}
""")
        (cdir / '0' / 'nut').write_text("""FoamFile
{
    version 2.0; format ascii; class volScalarField; object nut;
}
dimensions [0 2 -1 0 0 0 0];
internalField uniform 1e-6;
boundaryField
{
    inlet                  { type calculated; value uniform 0; }
    outlet                 { type calculated; value uniform 0; }
    "(outerWall|obstacle)" { type nutkWallFunction; value uniform 0; }
}
""")
        (cdir / 'system' / 'controlDict').write_text("""FoamFile
{
    version 2.0; format ascii; class dictionary; object controlDict;
}
application     simpleFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         165;
deltaT          1;
writeControl    timeStep;
writeInterval   55;
purgeWrite      2;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable false;
""")
        (cdir / 'system' / 'fvSchemes').write_text("""FoamFile
{
    version 2.0; format ascii; class dictionary; object fvSchemes;
}
ddtSchemes { default steadyState; }
gradSchemes
{
    default         cellLimited Gauss linear 1;
    grad(U)         cellLimited Gauss linear 1;
}
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div(phi,k)      bounded Gauss upwind;
    div(phi,omega)  bounded Gauss upwind;
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear limited 0.5; }
interpolationSchemes { default linear; }
snGradSchemes { default limited 0.5; }
wallDist { method meshWave; }
""")
        (cdir / 'system' / 'fvSolution').write_text("""FoamFile
{
    version 2.0; format ascii; class dictionary; object fvSolution;
}
solvers
{
    p
    {
        solver          GAMG;
        smoother        GaussSeidel;
        tolerance       1e-6;
        relTol          0.05;
    }
    "(U|k|omega)"
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-6;
        relTol          0.1;
    }
}
SIMPLE
{
    nNonOrthogonalCorrectors 2;
    consistent      yes;
    pRefCell        0;
    pRefValue       0;
}
relaxationFactors
{
    fields { p 0.3; }
    equations { U 0.6; k 0.5; omega 0.5; }
}
""")
        run_cmd(['blockMesh'], cdir, cdir / 'log.blockMesh')
        run_cmd(['snappyHexMesh', '-overwrite'], cdir, cdir / 'log.snappyHexMesh')
        run_cmd(['topoSet'], cdir, cdir / 'log.topoSet')
        run_cmd(['checkMesh'], cdir, cdir / 'log.checkMesh')
        run_cmd(['simpleFoam'], cdir, cdir / 'log.simpleFoam')

    C = read_cell_centres(cdir)
    n_cells = len(C)
    valid_snaps = [(tv, td) for tv, td in list_time_dirs(cdir, t_min=1.0)
                   if (td / 'U').exists() and (td / 'p').exists()]
    t_last, t_dir = valid_snaps[-1]
    U = read_internal_vector(t_dir / 'U', n_cells)
    p = read_internal_scalar(t_dir / 'p', n_cells)

    xm, ym, zm = C[:, 0] * 1000.0, C[:, 1] * 1000.0, C[:, 2] * 1000.0
    rm = np.hypot(ym, zm)

    def plane_metrics(x0_mm, dx_mm, r_lim):
        sl = (np.abs(xm - x0_mm) <= dx_mm) & (rm <= r_lim)
        ux = U[sl, 0]
        ut = np.hypot(U[sl, 1], U[sl, 2])
        ys_s, zs_s, rs_s = ym[sl], zm[sl], rm[sl]
        u_mean = float(np.mean(ux))
        in90 = rs_s <= 0.90 * flow_r
        u90 = ux[in90]
        cv90 = 100.0 * float(np.std(u90)) / max(1e-9, abs(float(np.mean(u90))))
        cross_pct = 100.0 * float(np.mean(ut)) / max(1e-9, abs(u_mean))
        # Quadrant skew across 4 azimuthal quadrants (measures 90-deg hose lopsided tilt)
        angs = np.arctan2(zs_s[in90], ys_s[in90])
        q_means = []
        for qk in range(4):
            a0 = -math.pi + qk * 0.5 * math.pi
            a1 = a0 + 0.5 * math.pi
            qm = (angs >= a0) & (angs < a1)
            if np.any(qm):
                q_means.append(float(np.mean(u90[qm])))
        skew_pct = 100.0 * (max(q_means) - min(q_means)) / max(1e-9, abs(float(np.mean(u90))))
        return cv90, skew_pct, cross_pct

    # Evaluate entering hex tubes, mid-settling chamber, and 8 mm exit lip!
    hex_in_cv, hex_in_skew, hex_in_cross = plane_metrics(x_hex_in + 2.0, 1.5, flow_r - 0.5)
    set_cv, set_skew, set_cross = plane_metrics(0.5 * settle_h, 1.4, flow_r - 0.5)
    ex_sl = (xm >= x_exit - 1.2) & (rm <= 3.7)
    ex_ux = U[ex_sl, 0]
    ex_cv = 100.0 * float(np.std(ex_ux)) / max(1e-9, abs(float(np.mean(ex_ux))))

    # Static pressure drop from upstream of strainer/throat (x_throat - 1.5) to exit
    p_thr_sl = (np.abs(xm - (x_throat - 1.5)) <= 1.2) & (rm <= 8.6)
    p_out_sl = xm >= x_exit - 0.8
    dp_nozzle_pa = RHO * float(np.mean(p[p_thr_sl]) - np.mean(p[p_out_sl]))
    dp_hose_pa = hose_dp_pa(6.0, length_m=1.5)
    u_thr = Q_M3S / (math.pi * 0.009**2)
    bucket_cm = 100.0 * (dp_nozzle_pa + 0.5 * RHO * u_thr**2 + dp_hose_pa) / (RHO * 9.80665)

    # Exact assembled outer length & barrel OD
    seat_depth = 12.6
    cone_seat_h = 3.8  # 45-deg self-sealing hose cone seat (zero horizontal overhang)
    bevel_len = 4.5 if cfg['modular_ref'] else 0.0
    grid_len = 1.2 if has_grid else 0.0
    inlet_neck = 6.0 if cfg['modular_ref'] else (4.0 + cone_seat_h)
    total_len_mm = seat_depth + inlet_neck + expand_h + bevel_len + gyroid_h + foam_h + hex_len + grid_len + settle_h + nozzle_h + 0.4
    max_od_mm = 67.0 if cfg['modular_ref'] else round(2.0 * (flow_r + 2.8), 1)  # 53.6 mm barrel!

    return dict(
        case=tag,
        fdm_nozzle_mm=cfg['fdm_noz'],
        cells=n_cells,
        iters=int(t_last),
        total_len_mm=round(total_len_mm, 1),
        max_od_mm=max_od_mm,
        has_distributor=int(cfg.get('has_distributor', True)),
        inlet_strainer=int(cfg.get('inlet_strainer', False)),
        gyroid_h_mm=gyroid_h,
        gyroid_cells_mm=f"{cfg['cell_start']}->{cfg['cell_end']}",
        hex_len_mm=hex_len,
        hex_d_mm=cfg['d_cell'],
        dp_nozzle_Pa=round(dp_nozzle_pa, 1),
        bucket_height_cm=round(bucket_cm, 1),
        hex_in_cv_pct=round(hex_in_cv, 2),
        hex_in_skew_pct=round(hex_in_skew, 2),
        settle_cv_pct=round(set_cv, 2),
        settle_skew_pct=round(set_skew, 2),
        settle_cross_pct=round(set_cross, 2),
        exit_cv_pct=round(ex_cv, 2),
    )


# ===========================================================================
# PART 3: Real PrusaSlicer Print-Time & Filament Benchmark (0.4, 0.3, 0.2 mm)
# ===========================================================================
def build_slicer_benchmark_stl(stl_p: Path, noz_d, hex_d, hex_w, gyr_c, gyr_iso, gyr_h, hex_h):
    """Fast watertight marching-cubes monolithic shell + distributor + graded gyroid + hex + nozzle."""
    dx = 0.28 if noz_d >= 0.35 else (0.22 if noz_d >= 0.28 else 0.18)
    flow_r, wall = 24.0, 2.8
    outer_r = flow_r + wall
    settle_h, noz_h = 8.0, 42.0
    z_gyr0 = 44.0
    z_hex0 = z_gyr0 + gyr_h
    z_noz0 = z_hex0 + hex_h
    z_top = z_noz0 + settle_h + noz_h

    xs = np.arange(-outer_r - 1.0, outer_r + 1.0 + dx, dx, dtype=np.float32)
    X2, Y2 = np.meshgrid(xs, xs, indexing='ij')
    R2 = np.hypot(X2, Y2)
    pitch = hex_d + hex_w
    hex_hole = np.zeros_like(R2, dtype=bool)
    n_rng = int(math.ceil(flow_r / pitch)) + 2
    c30 = math.sqrt(3.0) * 0.5
    for j in range(-n_rng, n_rng + 1):
        py = pitch * j * c30
        if abs(py) > flow_r:
            continue
        for i in range(-n_rng, n_rng + 1):
            px = pitch * (i + (abs(j) % 2) * 0.5)
            if math.hypot(px, py) > flow_r - hex_d * 0.45:
                continue
            ux = np.abs(X2 - px)
            uy = np.abs(Y2 - py)
            hex_hole |= (ux <= 0.5 * hex_d) & (0.5 * ux + c30 * uy <= 0.5 * hex_d)

    zs = np.arange(-0.6, z_top + 0.8, dx, dtype=np.float32)
    vol = np.full((len(xs), len(xs), len(zs)), -1.0, dtype=np.float32)
    for kz, z in enumerate(zs):
        if z < 0.0 or z > z_top:
            continue
        if z < 44.0:
            ro = 19.0 + (outer_r - 19.0) * min(1.0, max(0.0, (z - 17.0) / 27.0)) if z > 17.0 else 19.0
            if z < 12.6:
                ri = 13.5
            elif z < 17.1:
                ri = 13.5 - (13.5 - 9.0) * ((z - 12.6) / 4.5)
            else:
                t = (z - 17.1) / 26.9
                s = t*t*t*(10.0 + t*(-15.0 + 6.0*t))
                ri = 9.0 + (flow_r - 9.0) * s
            m = (R2 >= ri) & (R2 <= ro)
            if z >= 18.0:
                t = (z - 17.1) / 26.9
                s = t*t*t*(10.0 + t*(-15.0 + 6.0*t))
                r1 = 3.15 + (8.56 - 3.15) * s
                r2 = 6.10 + (15.80 - 6.10) * s
                rh = 0.80 + (2.88 - 0.80) * s
                m |= (R2 <= rh) | (np.abs(R2 - r1) <= 0.48) | (np.abs(R2 - r2) <= 0.48)
                m |= (R2 <= ri) & ((np.abs(X2) <= 0.48) | (np.abs(Y2) <= 0.48))
            vol[:, :, kz] = np.where(m, 1.0, -1.0)
        elif z < z_hex0:
            s_g = (z - z_gyr0) / max(1.0, gyr_h)
            c0 = 8.5 if noz_d >= 0.35 else (8.0 if noz_d >= 0.28 else 7.6)
            k_xy = 2.0 * math.pi / (0.5 * (c0 + gyr_c))
            k0, k1 = 2.0 * math.pi / c0, 2.0 * math.pi / gyr_c
            pz = (z - z_gyr0) * (k0 + 0.5 * (k1 - k0) * s_g)
            g = np.sin(k_xy * X2) * np.cos(k_xy * Y2) + np.sin(k_xy * Y2) * math.cos(pz) + math.sin(pz) * np.cos(k_xy * X2)
            m = ((R2 >= flow_r - 0.15) & (R2 <= outer_r)) | ((R2 <= outer_r) & (np.abs(g) <= gyr_iso))
            vol[:, :, kz] = np.where(m, 1.0, -1.0)
        elif z < z_noz0:
            vol[:, :, kz] = np.where((R2 <= outer_r) & (~hex_hole), 1.0, -1.0)
        else:
            zn = z - z_noz0
            if zn <= settle_h:
                ri, ro = flow_r, outer_r
            else:
                t = min(1.0, (zn - settle_h) / noz_h)
                s = t*t*t*(10.0 + t*(-15.0 + 6.0*t))
                ri = flow_r - (flow_r - 4.0) * s
                ro = ri + max(0.45, wall * (1.0 - 0.84 * t))
            vol[:, :, kz] = np.where((R2 >= ri) & (R2 <= ro), 1.0, -1.0)

    verts, faces, _, _ = marching_cubes(vol, level=0.0, spacing=(dx, dx, dx))
    verts[:, 0] += xs[0]
    verts[:, 1] += xs[0]
    verts[:, 2] += zs[0]
    write_binary_stl(stl_p, verts[faces])


def run_slicer_benchmarks(work_root: Path):
    """Build representative full-height monolithic shells + hex + gyroid and slice in PrusaSlicer."""
    sdir = work_root / 'slicer_bench'
    sdir.mkdir(parents=True, exist_ok=True)
    specs = [
        ('S_04mm_142', 0.4, 0.16, 3.2, 0.52, 5.6, 0.42, 16.0, 28.0),
        ('S_04mm_153', 0.4, 0.16, 3.2, 0.52, 5.6, 0.42, 20.0, 35.0),
        ('S_03mm_146', 0.3, 0.12, 2.6, 0.36, 4.5, 0.38, 17.0, 31.0),
        ('S_02mm_142', 0.2, 0.10, 2.2, 0.25, 3.8, 0.35, 16.0, 28.0),
    ]
    rows = []
    for tag, noz_d, lh, hex_d, hex_w, gyr_c, gyr_iso, gyr_h, hex_h in specs:
        stl_p = sdir / f'{tag}.stl'
        gcode_p = sdir / f'{tag}.gcode'
        if not stl_p.exists():
            build_slicer_benchmark_stl(stl_p, noz_d, hex_d, hex_w, gyr_c, gyr_iso, gyr_h, hex_h)

        perims = max(4, int(round(2.4 / (noz_d * 1.12))))
        ew = round(noz_d * 1.12, 2)
        if not gcode_p.exists() or gcode_p.stat().st_size < 10000:
            run_cmd([
                'prusa-slicer', '--export-gcode',
                '--nozzle-diameter', str(noz_d),
                '--layer-height', str(lh),
                '--first-layer-height', str(min(0.20, round(lh * 1.25, 2))),
                '--extrusion-width', str(ew),
                '--perimeters', str(perims),
                '--top-solid-layers', '5',
                '--bottom-solid-layers', '5',
                '--fill-density', '25%',
                '--fill-pattern', 'gyroid',
                '-o', str(gcode_p),
                str(stl_p),
            ], sdir)
        gtxt = gcode_p.read_text()
        cm3 = float(re.search(r';\s*filament used \[cm3\]\s*=\s*([0-9.]+)', gtxt).group(1))
        t_m = re.search(r';\s*estimated printing time \(normal mode\)\s*=\s*([^\n]+)', gtxt).group(1).strip()
        retracts = len(re.findall(r'^G1 E[0-9.-]+ F2400', gtxt, re.M)) // 2
        z_top = 44.0 + gyr_h + hex_h + 8.0 + 42.0
        layers = max(1, int(round(z_top / lh)))
        # Parse print time into hours
        d_m = re.search(r'(\d+)d', t_m)
        h_m = re.search(r'(\d+)h', t_m)
        m_m = re.search(r'(\d+)m', t_m)
        hrs = (int(d_m.group(1)) * 24 if d_m else 0) + (int(h_m.group(1)) if h_m else 0) + (int(m_m.group(1)) / 60.0 if m_m else 0)
        rows.append(dict(
            slicer_case=tag,
            fdm_nozzle_mm=noz_d,
            layer_height_mm=lh,
            filament_cm3=round(cm3, 1),
            print_time_str=t_m,
            print_hours=round(hrs, 2),
            total_retracts=retracts,
            retracts_per_layer=round(retracts / layers, 2),
        ))
        print(f"  [Slicer] {tag}: {cm3:.1f} cm3 | time = {t_m} ({hrs:.2f} h) | retracts/layer = {retracts/layers:.2f}")
    return rows


def write_csv(path: Path, rows: list):
    if not rows:
        return
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--resume', action='store_true', default=True)
    args = ap.parse_args()

    sim_dir = Path(__file__).resolve().parent
    work_root = Path('/tmp/laminar_cfd/unified')
    work_root.mkdir(parents=True, exist_ok=True)

    # 1. Unsteady Discrete Wake DNS Cases (6 wedges)
    dns_specs = [
        ('DNS_M0_modular',       dict(fdm_noz=0.4, mode='modular', d_cell=3.36, w_wall=0.60, settle_h=8.0,  taper_crest=False)),
        ('DNS_U1_04noz_s8',      dict(fdm_noz=0.4, mode='hex',     d_cell=3.20, w_wall=0.52, settle_h=8.0,  taper_crest=False)),
        ('DNS_U2_04noz_s11',     dict(fdm_noz=0.4, mode='hex',     d_cell=3.20, w_wall=0.52, settle_h=11.0, taper_crest=False)),
        ('DNS_U3_04noz_taper',   dict(fdm_noz=0.4, mode='hex',     d_cell=3.20, w_wall=0.52, settle_h=8.0,  taper_crest=True)),
        ('DNS_U4_03noz_s8',      dict(fdm_noz=0.3, mode='hex',     d_cell=2.60, w_wall=0.36, settle_h=8.0,  taper_crest=False)),
        ('DNS_U5_02noz_s8',      dict(fdm_noz=0.2, mode='hex',     d_cell=2.20, w_wall=0.25, settle_h=8.0,  taper_crest=False)),
    ]
    print("=== Running 6 Unsteady Discrete Hex-Wall Wake DNS Cases (pimpleFoam) ===")
    dns_jobs = [(work_root / 'dns', tag, cfg, args.resume) for tag, cfg in dns_specs]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(dns_jobs))) as ex:
        dns_rows = list(ex.map(run_unified_dns_worker, dns_jobs))
    for r in dns_rows:
        print(f"  [DNS] {r['case']:20s} | wake4_CV={r['wake_4mm_cv90_pct']:5.2f}% | set_CV={r['contraction_in_cv90_pct']:5.2f}% | exit_Tu={r['exit_tu_axial_pct']:.4f}%")
    write_csv(sim_dir / 'unified_dns_results.csv', dns_rows)

    # 2. Full-3D Twisted 90-deg Hose + Strainer + Pore-Resolved Graded Gyroid + Hex Cases (7 cases)
    h3d_specs = [
        ('3D_M0_modular_mini', dict(
            modular_ref=True, fdm_noz=0.4, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=False,
            gyroid_h=7.5, cell_start=8.8, cell_end=8.8, gyr_wall_mm=0.90,
            foam_h=7.5, hex_len=28.0, d_cell=3.36, phi_tube=0.59, has_grid=True,
            settle_h=8.0, nozzle_h=42.0,
        )),
        ('3D_U1_all_gyroid_04noz', dict(
            modular_ref=False, fdm_noz=0.4, flow_r=24.0, expand_h=24.0,
            has_distributor=False, inlet_strainer=True,
            gyroid_h=16.0, cell_start=9.2, cell_end=5.4, gyr_wall_mm=0.56,
            foam_h=0.0, hex_len=28.0, d_cell=3.20, phi_tube=0.740, has_grid=False,
            settle_h=8.0, nozzle_h=42.0,
        )),
        ('3D_U2_dist_gyr_04noz_142', dict(
            modular_ref=False, fdm_noz=0.4, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=True,
            gyroid_h=16.0, cell_start=8.5, cell_end=5.4, gyr_wall_mm=0.56,
            foam_h=0.0, hex_len=28.0, d_cell=3.20, phi_tube=0.740, has_grid=False,
            settle_h=8.0, nozzle_h=42.0,
        )),
        ('3D_U3_dist_gyr_04noz_154', dict(
            modular_ref=False, fdm_noz=0.4, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=True,
            gyroid_h=20.0, cell_start=8.5, cell_end=5.2, gyr_wall_mm=0.55,
            foam_h=0.0, hex_len=35.0, d_cell=3.00, phi_tube=0.743, has_grid=False,
            settle_h=9.0, nozzle_h=42.0,
        )),
        ('3D_U4_dist_gyr_03noz_146', dict(
            modular_ref=False, fdm_noz=0.3, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=True,
            gyroid_h=17.0, cell_start=8.0, cell_end=4.4, gyr_wall_mm=0.40,
            foam_h=0.0, hex_len=31.0, d_cell=2.60, phi_tube=0.772, has_grid=False,
            settle_h=8.0, nozzle_h=42.0,
        )),
        ('3D_U5_dist_gyr_02noz_142', dict(
            modular_ref=False, fdm_noz=0.2, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=True,
            gyroid_h=16.0, cell_start=7.6, cell_end=3.8, gyr_wall_mm=0.28,
            foam_h=0.0, hex_len=28.0, d_cell=2.20, phi_tube=0.806, has_grid=False,
            settle_h=8.0, nozzle_h=42.0,
        )),
        ('3D_U6_04noz_nostrainer', dict(
            modular_ref=False, fdm_noz=0.4, flow_r=24.0, expand_h=24.0,
            has_distributor=True, inlet_strainer=False,
            gyroid_h=20.0, cell_start=8.5, cell_end=5.2, gyr_wall_mm=0.55,
            foam_h=0.0, hex_len=35.0, d_cell=3.00, phi_tube=0.743, has_grid=False,
            settle_h=9.0, nozzle_h=42.0,
        )),
    ]
    print("\n=== Running 7 Full-3D Bent-Hose + Pore-Resolved Graded-Gyroid Cases (simpleFoam) ===")
    h3d_jobs = [(work_root / 'hose3d', tag, cfg, args.resume) for tag, cfg in h3d_specs]
    with ProcessPoolExecutor(max_workers=min(args.workers, len(h3d_jobs))) as ex:
        h3d_rows = list(ex.map(run_unified_hose3d_worker, h3d_jobs))
    for r in h3d_rows:
        print(f"  [3D] {r['case']:25s} | L={r['total_len_mm']:5.1f}mm | bucket={r['bucket_height_cm']:4.1f}cm | "
              f"settle_CV={r['settle_cv_pct']:4.2f}% (skew={r['settle_skew_pct']:4.2f}%) | exit_CV={r['exit_cv_pct']:4.2f}%")
    write_csv(sim_dir / 'unified_hose3d_results.csv', h3d_rows)

    # 3. PrusaSlicer Print-Time & Retraction Benchmarks (0.4, 0.3, 0.2 mm nozzles)
    print("\n=== Running PrusaSlicer Print-Time & Retraction Benchmarks ===")
    slicer_rows = run_slicer_benchmarks(work_root)
    write_csv(sim_dir / 'unified_slicer_results.csv', slicer_rows)
    print("\nALL UNIFIED PRINT-IN-PLACE STUDIES COMPLETE!")


if __name__ == '__main__':
    main()
