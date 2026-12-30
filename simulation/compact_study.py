"""Multi-fidelity compactness & size-reduction study for the garden-hose laminar jet.

Tests individual and combined length & width (diameter) reductions without touching
laminar.scad or prints/*.stl:
  1. Axisymmetric 7-12 um boundary-layer + swirl FEM (16 cases): checks wall flow
     separation in steeper cones, exit boundary-layer thickness, swirl damping, and
     extra gravity-bucket height required.
  2. Transient discrete-straw + retaining-grid DNS via Gmsh + OpenFOAM pimpleFoam
     (6 axisymmetric 5-deg wedge cases): checks wake wobble and straw-jet print-through
     when shortening settle_h or narrowing flow_r (higher internal straw/grid speed).
  3. Full-3D twisted 90-deg curved garden hose + 4-spoke distributor + pore-resolved
     3D Sheet-Gyroid OpenFOAM simpleFoam RANS (10 cases): directly tests shorter straws
     with vs. without the gyroid puck, steeper expansion/thinner pad, 10%/20%/30%
     narrower bores, and combined compact packages.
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

from flow import RHO, NU, guide_f, guide_df, integrate
from swirl_head import hose_dp_pa
from of_hose3d import write_ascii_stl, write_binary_stl
from of_grid_dns import write_common_of_dicts, patch_boundary_types
from of_io import read_cell_centres, read_internal_scalar, read_internal_vector, list_time_dirs

os.environ.setdefault('WM_PROJECT_DIR', '/usr/share/openfoam')
if Path('/tmp/libumfpack_flow.so').exists():
    os.environ.setdefault('FLOW_LIB', '/tmp/libumfpack_flow.so')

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


# ---------------------------------------------------------------------------
# 0. CAD Dimension, Overhang, Straw-Count & Plastic-Volume Budget Calculator
# ---------------------------------------------------------------------------
def design_geometry_budget(flow_r=30.0, expand_h=36.0, gyroid_h=9.5, foam_h=9.5,
                           cut_len=45.0, settle_h=12.0, nozzle_h=62.0, land_h=0.4,
                           wall=4.4, slim_shell=False):
    """Compute exact assembled length, outer collar OD, overhangs, straw count, and plastic volume."""
    inlet_r = 9.0
    exit_r = 4.0
    seat_depth = 12.6
    grid_h = 1.2
    pad_h = gyroid_h + foam_h
    straw_len = cut_len + grid_h

    if slim_shell:
        # Tighter support-free radial & axial screw-joint stack (still >=3.2 mm under O-ring)
        chamber_r = flow_r + 1.5
        oring_root_r = flow_r + 3.3
        spigot_r = oring_root_r + 2.15
        seal_bore_r = oring_root_r + 2.40
        shell_depth = 1.4
        shell_r_min = spigot_r + 0.95
        shell_major = shell_r_min + shell_depth
        stop_mouth_r = shell_major + 1.8
        shell_od_r = stop_mouth_r + 1.4
        joint_overlap = 21.5  # 2.25 turns of 4 mm pitch thread + O-ring gland + 45-deg stop
    else:
        dr = flow_r - 30.0
        chamber_r = 32.0 + dr
        oring_root_r = 33.8 + dr
        spigot_r = 35.95 + dr
        seal_bore_r = 36.2 + dr
        shell_depth = 1.6
        shell_r_min = 37.2 + dr
        shell_major = 38.8 + dr
        stop_mouth_r = 41.5 + dr
        shell_od_r = 43.8 + dr
        joint_overlap = 27.3

    insert_r = chamber_r - 0.30
    bevel_axial = (3.0 - 0.30) + (chamber_r - flow_r)  # 4.7 mm standard, 4.2 mm slim
    base_h = joint_overlap + straw_len + pad_h + bevel_axial + expand_h + 6.0 + seat_depth
    tip_z = settle_h + nozzle_h + land_h
    total_len_mm = base_h + tip_z - joint_overlap
    collar_od_mm = 2.0 * shell_od_r
    barrel_od_mm = 2.0 * (chamber_r + wall)

    exp_overhang_deg = math.degrees(math.atan(1.25 * (flow_r - inlet_r) / expand_h))
    noz_overhang_deg = math.degrees(math.atan(1.875 * (flow_r - exit_r) / nozzle_h))

    # Hex-packed 3.96 mm OD cocktail straws fitting inside r <= flow_r - 2.0
    straw_count = 0
    for j in range(-12, 13):
        for i in range(-12, 13):
            px = 4.0 * (i + (abs(j) % 2) * 0.5)
            py = 4.0 * (j * math.sqrt(3.0) * 0.5)
            if math.hypot(px, py) <= flow_r - 2.0:
                straw_count += 1

    # Standard metric x 3 mm O-ring ID ( ~1.5-2.5% stretch over 2*oring_root_r )
    oring_id_mm = int(2 * round((2.0 * oring_root_r * 0.98) / 2.0))

    # Calibrated part plastic volumes (cm^3), anchored to PrusaSlicer exact 270.6 cm^3 baseline:
    body_r = chamber_r + wall
    # Base shell: collar + cylindrical conditioner barrel + tapered expansion + hose socket
    v_collar_base = math.pi * (shell_od_r**2 - seal_bore_r**2) * joint_overlap * 0.92
    v_barrel_base = math.pi * (body_r**2 - chamber_r**2) * (straw_len + pad_h + bevel_axial)
    r_exp_in_avg = 0.5 * (flow_r + inlet_r)
    r_exp_out_avg = 0.5 * (body_r + 19.0)
    v_exp_base = math.pi * (r_exp_out_avg**2 - r_exp_in_avg**2) * expand_h
    v_hose_socket = math.pi * (19.0**2 - 11.2**2) * (6.0 + seat_depth) * 0.88
    v_base_cm3 = (v_collar_base + v_barrel_base + v_exp_base + v_hose_socket) * 1e-3 * 1.032

    # Annular distributor + sleeve + gyroid
    v_annular_cm3 = 10.2 * (flow_r / 30.0) * ((expand_h + 7.0) / 43.0)
    v_gyroid_cm3 = 0.0
    if gyroid_h > 0:
        v_gyr_core = math.pi * flow_r**2 * gyroid_h * 0.242
        v_gyr_rim = math.pi * (insert_r**2 - flow_r**2) * gyroid_h
        v_gyroid_cm3 = (v_gyr_core + v_gyr_rim) * 1e-3
    v_sleeve_wall = math.pi * (insert_r**2 - flow_r**2) * straw_len
    v_sleeve_grid = math.pi * ((flow_r - 1.8)**2 * 0.371 + (flow_r**2 - (flow_r - 1.8)**2)) * grid_h
    v_sleeve_cm3 = (v_sleeve_wall + v_sleeve_grid) * 1e-3

    # Nozzle cone: male spigot/collar + tapered contraction shell
    v_noz_joint = math.pi * (shell_major**2 - flow_r**2) * joint_overlap * 0.88
    v_noz_collar = math.pi * (shell_od_r**2 - (flow_r * 0.92)**2) * (8.5 if slim_shell else 13.5)
    z_rem = max(4.0, tip_z - (joint_overlap + (8.5 if slim_shell else 13.5)))
    # Integrate tapered nozzle wall over remaining length
    ts = np.linspace(1.0 - z_rem / max(1.0, nozzle_h), 1.0, 40)
    ts = np.clip(ts, 0.0, 1.0)
    r_in_t = flow_r - (flow_r - exit_r) * (ts**3 * (10 - 15 * ts + 6 * ts**2))
    r_out_t = r_in_t + wall * (0.35 + 0.65 * (1.0 - ts))
    v_noz_cone = float(np.trapezoid(math.pi * (r_out_t**2 - r_in_t**2), np.linspace(0, z_rem, 40)))
    v_nozzle_cm3 = (v_noz_joint + v_noz_collar + v_noz_cone) * 1e-3 * 0.985

    total_cm3 = v_base_cm3 + v_annular_cm3 + v_gyroid_cm3 + v_sleeve_cm3 + v_nozzle_cm3
    return dict(
        total_len_mm=round(total_len_mm, 1),
        collar_od_mm=round(collar_od_mm, 1),
        barrel_od_mm=round(barrel_od_mm, 1),
        contraction_ratio=round((flow_r / exit_r)**2, 2),
        exp_overhang_deg=round(exp_overhang_deg, 1),
        noz_overhang_deg=round(noz_overhang_deg, 1),
        straw_count=straw_count,
        oring_spec=f"{oring_id_mm}x3mm",
        plastic_cm3=round(total_cm3, 1),
        petg_grams=round(total_cm3 * 1.27 * 0.42 + total_cm3 * 1.27 * 0.58 * 0.82, 0),  # thin walls mostly perimeters (~89% solid)
    )


# ---------------------------------------------------------------------------
# 1. Parameterized Axisymmetric 7-12 um Boundary-Layer + Swirl FEM Solver
# ---------------------------------------------------------------------------
def mesh_bl_compact(h=0.72, flow_r=30.0, expand_h=36.0, pad_h=19.0,
                    cut_len=45.0, settle_h=12.0, nozzle_h=62.0, land_h=0.4):
    def axis(edges, steps):
        parts = [np.linspace(a, b, max(2, int(np.ceil((b - a) / (s * h)))), endpoint=False)
                 for (a, b), s in zip(zip(edges, edges[1:]), steps)]
        return np.r_[np.concatenate(parts), edges[-1]]

    x_straw_in = -1.2 - cut_len
    x_foam_in = x_straw_in - pad_h
    x_z0 = x_foam_in - 4.7
    x_neck = x_z0 - expand_h
    x_land = x_neck - 0.8
    x_vtip = x_land - 1.1
    x_htip = x_land - 1.5
    x_inlet = x_neck - 6.0
    x_c1 = settle_h + nozzle_h
    x_tip = x_c1 + max(0.25, land_h)

    scale_r = flow_r / 30.0
    hub_exit = 3.60 * scale_r
    ris = (3.15, 6.10)
    exits = (10.70 * scale_r, 19.75 * scale_r)

    edges = [
        x_inlet, x_htip, x_vtip, x_land, x_neck,
        x_neck + 0.30 * expand_h, x_neck + 0.70 * expand_h,
        x_z0, x_foam_in, x_foam_in + min(3.2, 0.35 * pad_h),
        x_straw_in, -1.2, 0.0, settle_h,
        settle_h + 0.38 * nozzle_h, settle_h + 0.69 * nozzle_h,
        settle_h + 0.90 * nozzle_h, settle_h + 0.985 * nozzle_h, x_tip
    ]
    steps = [.55, .24, .24, .28, .52, .58, .52, .40, .38,
             1.0, 2.0, .46, .85, .95, .75, .40, .18, .12]

    x = axis(edges, steps)
    z = x_foam_in - x
    z_neck, z_land = x_foam_in - x_neck, x_foam_in - x_land
    t_vane = np.clip((z_neck - z) / expand_h, 0.0, 1.0)
    f, df = guide_f(t_vane), guide_df(t_vane)

    R_out = np.where(x < x_neck, 9.0, np.where(x < x_foam_in, 9.0 + (flow_r - 9.0) * f, flow_r))
    t_noz = np.clip((x - settle_h) / nozzle_h, 0.0, 1.0)
    R_out = np.where(x > x_foam_in, flow_r - (flow_r - 4.0) * t_noz**3 * (10 - 15 * t_noz + 6 * t_noz**2), R_out)

    s_hub = np.clip((z - z_land) / 1.5, 0.0, 1.0)
    r_hub = np.where(z > z_land, np.sqrt(0.20**2 + (0.80**2 - 0.20**2) * (1.0 - s_hub**2)),
                     0.80 + (hub_exit - 0.80) * f)
    r_hub = np.where(x > x_foam_in, hub_exit * R_out / flow_r, r_hub)

    s_vane = np.clip((z - z_land) / 1.1, 0.0, 1.0)
    w_cap = np.sqrt(0.28**2 + (0.95**2 - 0.28**2) * (1.0 - s_vane**2))

    def vane(ri, ro):
        rc = np.where(x > x_foam_in, ro * R_out / flow_r, ri + (ro - ri) * f)
        slope = (ro - ri) * df / expand_h
        w_body = (0.95 + (1.10 - 0.95) * f) * np.sqrt(1.0 + slope**2)
        w = np.where(z > z_land, w_cap, np.where(x > x_foam_in, 1.10 * R_out / flow_r, w_body))
        return rc - w / 2, rc + w / 2

    v1_in, v1_out = vane(ris[0], exits[0])
    v2_in, v2_out = vane(ris[1], exits[1])
    bounds = np.column_stack([np.zeros_like(x), r_hub, v1_in, v1_out, v2_in, v2_out, R_out])
    assert np.all(np.diff(bounds, axis=1) > 0.05), "Mesh radial band overlap!"

    def stretch_sym(n):
        u = np.linspace(0, 1, n + 1)
        return 0.65 * u + 0.35 * (0.5 - 0.5 * np.cos(np.pi * u))

    def stretch_outer_bl(n):
        u = np.linspace(0, 1, n + 1)
        beta_bl = 2.45
        s_wall = np.tanh(beta_bl * u) / np.tanh(beta_bl)
        return 0.07 * u + 0.93 * s_wall

    nb = [max(3, int(round(3.0 / h))),
          max(6, int(round(7.0 * scale_r / h))),
          max(2, int(round(1.6 / h))),
          max(7, int(round(8.0 * scale_r / h))),
          max(2, int(round(1.6 / h))),
          max(24, int(round(16.0 / h)))]
    cols, band_id = [], []
    for k, nk in enumerate(nb):
        if k == 5:
            s = stretch_outer_bl(nk)
        elif k in (1, 3):
            s = stretch_sym(nk)
        else:
            s = np.linspace(0, 1, nk + 1)
        rb = bounds[:, k:k + 1] + (bounds[:, k + 1:k + 2] - bounds[:, k:k + 1]) * s[None, :]
        cols.append(rb if k == 0 else rb[:, 1:])
        band_id.extend([k] * nk)
    r = np.hstack(cols)
    band_id = np.array(band_id)
    X = np.broadcast_to(x[:, None], r.shape)
    ids = np.arange(r.size).reshape(r.shape)
    cell = ids[:-1, :-1]
    xc = 0.5 * (x[:-1] + x[1:])
    solid = (
        ((xc[:, None] > x_htip) & (xc[:, None] < x_foam_in) & (band_id[None, :] == 0)) |
        ((xc[:, None] > x_vtip) & (xc[:, None] < x_foam_in) & ((band_id[None, :] == 2) | (band_id[None, :] == 4)))
    )
    i = cell[~solid]
    n = r.shape[1]
    tri = np.vstack((np.c_[i, i + n, i + n + 1], np.c_[i, i + n + 1, i + 1]))
    used, idx = np.unique(tri, return_inverse=True)
    tri = idx.reshape(tri.shape)
    pos = np.column_stack((X.ravel()[used], r.ravel()[used])) * 0.001

    # Map structured outer-wall adjacent nodes (col = -2) to check wall separation tau_wall!
    inv_used = np.full(r.size, -1, dtype=np.int32)
    inv_used[used] = np.arange(len(used))
    adj_nodes = inv_used[ids[:, -2]]
    wall_nodes = inv_used[ids[:, -1]]

    edges_arr = np.sort(np.vstack([tri[:, [a, b]] for a, b in [(0, 1), (1, 2), (2, 0)]]), axis=1)
    edges_arr, count = np.unique(edges_arr, axis=0, return_counts=True)
    bd = edges_arr[count == 1]
    x0, r0 = pos.T
    wall = np.unique(bd[(r0[bd].max(1) > 0) & (x0[bd].max(1) > x0.min()) & (x0[bd].min(1) < x0.max())])
    fixed = np.zeros((len(pos), 4), bool)
    fixed[wall, :3] = True
    fixed[r0 == 0, 1:3] = True
    fixed[x0 == x0.min(), :3] = True
    meta = dict(x_mm=x, R_out_mm=R_out, adj_nodes=adj_nodes, wall_nodes=wall_nodes,
                x_neck=x_neck, x_z0=x_z0, x_foam_in=x_foam_in, x_straw_in=x_straw_in,
                settle_h=settle_h, nozzle_h=nozzle_h)
    return pos, tri, fixed, meta


def solve_fem_compact(tag, flow_r=30.0, expand_h=36.0, pad_h=19.0, cut_len=45.0,
                      settle_h=12.0, nozzle_h=62.0, land_h=0.4, lpm=6.0,
                      swirl_in=0.25, foam_k=1e-7, h=0.72):
    pos, tri, fixed, meta = mesh_bl_compact(
        h=h, flow_r=flow_r, expand_h=expand_h, pad_h=pad_h,
        cut_len=cut_len, settle_h=settle_h, nozzle_h=nozzle_h, land_h=land_h)
    p = pos[tri]
    z, r = p.mean(axis=1).T
    cross = ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
             - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0]))
    assert np.all(cross > 0)
    volume = cross * r / 2
    edge = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)
    grad = edge[:, :, [1, 0]] * [1, -1] / cross[:, None, None]
    g2 = (grad**2).sum((1, 2))

    x_mm = z * 1000.0
    x_foam_in = meta['x_foam_in']
    x_straw_in = meta['x_straw_in']
    spoke_len_m = (4.7 + 0.74 * expand_h) * 0.001

    drag = np.zeros((len(tri), 3))
    beta = np.zeros((len(tri), 3))

    # 1. 4 radial spokes in expansion + seating bevel
    zone_sp = (x_mm > x_foam_in - spoke_len_m * 1000.0) & (x_mm < x_foam_in)
    s = np.maximum(0.001, np.pi * r[zone_sp] / 2 - 0.001)
    phi_s = np.clip(s / (s + 0.001), 0.4, 0.99)
    lin_sp = 12 * NU / (phi_s * s * s)
    bet_sp = 0.25 / (spoke_len_m * phi_s**2)
    drag[zone_sp, :2] += lin_sp[:, None]
    beta[zone_sp, :2] += bet_sp[:, None]
    drag[zone_sp, 2] += 3.0 * lin_sp
    beta[zone_sp, 2] += 4.0 / np.maximum(0.003, np.pi * r[zone_sp])

    # 2. Gyroid + sponge conditioner pad
    pad = (x_mm > x_foam_in) & (x_mm < x_straw_in)
    if foam_k > 0:
        drag[pad] = NU / foam_k
        beta[pad] = 0.12 / np.sqrt(foam_k)

    # 3. Cocktail straw bundle (with 1.8 mm outer rim blocker -> zero open bypass!)
    bundle = (x_mm > x_straw_in) & (x_mm < -1.2)
    d_st, phi_st, len_st = 0.00336, 0.59, cut_len * 0.001
    drag[bundle, 0] = 32 * NU / (phi_st * d_st * d_st)
    drag[bundle, 1] = 10000.0
    drag[bundle, 2] = 64 * NU / (phi_st * d_st * d_st) + 250.0
    beta[bundle, 0] = 1.0 / (2 * len_st * phi_st**2)
    beta[bundle, 1:] = 200.0

    # 4. Upgraded 62.9%-open retaining grid (K_loss ~ 0.82 over 1.2 mm) + 1.8 mm outer rim blocker
    screen = (x_mm > -1.2) & (x_mm < 0.0)
    r_blk = (flow_r - 1.8) * 0.001
    screen_open = screen & (r <= r_blk)
    screen_rim = screen & (r > r_blk)
    beta[screen_open, :] = 0.82 / (2 * 0.0012)
    drag[screen_rim, :] = 5.0e5
    beta[screen_rim, :] = 5.0e4

    inlet = np.isclose(pos[:, 0], pos[:, 0].min(), atol=1e-9)
    outlet = np.isclose(pos[:, 0], pos[:, 0].max(), atol=1e-9)
    q = lpm / 60000.0
    U = np.zeros((len(pos), 4), dtype=float)
    ri = pos[inlet, 1]
    order_in = np.argsort(ri)
    ri_sorted = ri[order_in]
    eta = ri / ri.max()
    uin = np.maximum(0.0, 1.0 - eta)**(1.0 / 6.0)
    U[inlet, 0] = uin * (q / integrate(ri_sorted, uin[order_in]))
    u_mean_in = q / (np.pi * ri.max()**2)
    U[inlet, 2] = swirl_in * u_mean_in * (2.6 * eta * (1.0 - eta)**0.5)

    eq = np.full(U.shape, -1, dtype=np.int32)
    n = int((~fixed).sum())
    eq[~fixed] = np.arange(n)
    dofs = eq[tri].reshape(-1, 12)
    ii, jj = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
    valid = (ii >= 0) & (jj >= 0)
    row, col = ii[valid], jj[valid]
    free = dofs >= 0

    N = 1.0 / 3.0
    div = grad.copy()
    div[:, :, 1] += N / r[:, None]
    stiffness = grad @ grad.transpose(0, 2, 1)
    eddy = 1.2e-5 * (lpm / 6.0) * np.clip((x_foam_in - x_mm + 2.0) / 6.0, 0.0, 1.0)

    if 'FLOW_LIB' in os.environ and Path(os.environ['FLOW_LIB']).exists():
        import ctypes as ct
        direct = ct.CDLL(os.environ['FLOW_LIB']).solve_coo
        direct.argtypes = [ct.c_int, ct.c_long] + [ct.c_void_p] * 4

        def linear_solve(values, rhs):
            sol = rhs.copy()
            if direct(n, len(row), row.ctypes.data, col.ctypes.data, values.ctypes.data, sol.ctypes.data):
                raise RuntimeError('Sparse LU failed')
            return sol
    else:
        from scipy.sparse import coo_matrix
        from scipy.sparse.linalg import spsolve

        def linear_solve(values, rhs):
            return spsolve(coo_matrix((values, (row, col)), shape=(n, n)).tocsc(), rhs)

    def assemble(multiplier):
        nu = multiplier * NU + eddy
        uv = U[tri]
        mean = uv.mean(axis=1)
        vel = mean[:, :3]
        vel_mer = mean[:, :2]
        du = uv.transpose(0, 2, 1) @ grad
        speed = np.maximum(1e-10, np.linalg.norm(vel, axis=1))
        adv = np.einsum('tib,tb->ti', grad, vel_mer)

        damping = drag + beta * speed[:, None]
        damping[:, 1] += nu / r**2
        damping[:, 2] += nu / r**2

        nu_vec = np.column_stack([nu, nu, nu])
        tau = 1.0 / np.sqrt((2.0 * adv**2).sum(1)[:, None] + (2.0 * (nu_vec * g2[:, None]))**2 + damping**2)
        bulk = 1.15 / (g2 * tau[:, :2].max(1))

        mom = np.einsum('tab,tb->ta', du[:, :3], vel_mer) + damping * vel
        mom[:, 1] -= vel[:, 2]**2 / r
        mom[:, 2] += vel[:, 1] * vel[:, 2] / r

        strong = mom.copy()
        strong[:, :2] += du[:, 3]
        strong -= nu_vec * du[:, :3, 1] / r[:, None]

        cont = du[:, 0, 0] + du[:, 1, 1] + vel[:, 1] / r
        R = np.zeros_like(uv)
        J = np.zeros((len(tri), 3, 4, 3, 4))
        pspg = 0.12
        R[:, :, 3] = N * cont[:, None] + pspg * np.einsum('tia,ta->ti', grad, tau[:, :2] * strong[:, :2])

        for a in range(2):
            W = tau[:, a, None] * adv
            G = pspg * tau[:, a, None] * grad[:, :, a]
            D = div[:, :, a]
            R[:, :, a] = (N * mom[:, a, None] + nu[:, None] * np.einsum('tib,tb->ti', grad, du[:, a])
                          + D * (bulk * cont - mean[:, 3])[:, None] + W * strong[:, a, None])
            J[:, :, a, :, 3] = -N * D[:, :, None] + W[:, :, None] * grad[:, None, :, a]
            J[:, :, 3, :, 3] += G[:, :, None] * grad[:, None, :, a]
            for b in range(2):
                dm = N * (du[:, a, b] + beta[:, a] * vel[:, a] * vel[:, b] / speed)[:, None]
                ds = dm
                if a == b:
                    dm = dm + adv + N * damping[:, a, None]
                    ds = dm - nu[:, None] * grad[:, :, 1] / r[:, None]
                    J[:, :, a, :, b] += nu[:, None, None] * stiffness
                    J[:, :, 3, :, b] += N * div[:, None, :, b]
                J[:, :, a, :, b] += (N * dm[:, None, :] + W[:, :, None] * ds[:, None, :]
                                     + (N * tau[:, a] * strong[:, a])[:, None, None] * grad[:, :, b, None]
                                     + (bulk[:, None] * D)[:, :, None] * div[:, None, :, b])
                J[:, :, 3, :, b] += G[:, :, None] * ds[:, None, :]
            dm_th = N * (beta[:, a] * vel[:, a] * vel[:, 2] / speed)[:, None]
            if a == 1:
                dm_th = dm_th - N * (2.0 * vel[:, 2] / r)[:, None]
            J[:, :, a, :, 2] += N * dm_th[:, None, :] + W[:, :, None] * dm_th[:, None, :]
            J[:, :, 3, :, 2] += G[:, :, None] * dm_th[:, None, :]

        W2 = tau[:, 2, None] * adv
        R[:, :, 2] = (N * mom[:, 2, None] + nu[:, None] * np.einsum('tib,tb->ti', grad, du[:, 2])
                      + W2 * strong[:, 2, None])
        J[:, :, 2, :, 2] += nu[:, None, None] * stiffness
        dm22 = adv + N * (damping[:, 2] + vel[:, 1] / r + beta[:, 2] * vel[:, 2]**2 / speed)[:, None]
        ds22 = dm22 - nu[:, None] * grad[:, :, 1] / r[:, None]
        J[:, :, 2, :, 2] += N * dm22[:, None, :] + W2[:, :, None] * ds22[:, None, :]
        for b in range(2):
            dm2b = N * (du[:, 2, b] + beta[:, 2] * vel[:, 2] * vel[:, b] / speed)[:, None]
            if b == 1:
                dm2b = dm2b + N * (vel[:, 2] / r)[:, None]
            J[:, :, 2, :, b] += (N * dm2b[:, None, :] + W2[:, :, None] * dm2b[:, None, :]
                                 + (N * tau[:, 2] * strong[:, 2])[:, None, None] * grad[:, :, b, None])

        rhs = np.bincount(dofs[free], weights=(-R * volume[:, None, None]).reshape(-1, 12)[free], minlength=n)
        values = (J.reshape(-1, 12, 12) * volume[:, None, None])[valid]
        return values, rhs

    for viscosity in [15, 5, 2, 1]:
        for step in range(28):
            values, rhs = assemble(viscosity)
            stepvec = linear_solve(values, rhs)
            change = float(np.max(abs(stepvec)))
            if change > 1e4:
                raise RuntimeError(f'Divergence (change={change})')
            U[~fixed] += (0.65 if step < 3 else 1.0) * stepvec
            if change < (1e-6 if viscosity == 1 else 1e-3):
                break

    ro = pos[outlet, 1]
    ord_o = np.argsort(ro)
    ro_s = ro[ord_o]
    ux_o = U[outlet, 0][ord_o]
    uth_o = U[outlet, 2][ord_o]
    po_s = U[outlet, 3][ord_o]
    pi_s = U[inlet, 3][order_in]

    qo = integrate(ro_s, ux_o)
    assert abs(qo / q - 1.0) < 1e-9
    dp_pa = RHO * (integrate(ri_sorted, pi_s) / (np.pi * ri_sorted[-1]**2)
                   - integrate(ro_s, po_s) / (np.pi * ro_s[-1]**2))

    # Required bucket height (cm) at 6 L/min including 1.5 m of 5/8" garden hose
    dp_tot_pa = dp_pa + hose_dp_pa(lpm, length_m=1.5)
    bucket_cm = 100.0 * dp_tot_pa / (RHO * 9.81)

    R_exit = ro_s[-1]
    u_core = float(ux_o[0])
    u_mean_out = float(qo / (np.pi * R_exit**2))
    delta_star_um = 1e6 * integrate(ro_s, np.clip(1.0 - ux_o / u_core, 0.0, 1.0)) / (2.0 * np.pi * R_exit)
    theta_um = 1e6 * integrate(ro_s, (ux_o / u_core) * np.clip(1.0 - ux_o / u_core, 0.0, 1.0)) / (2.0 * np.pi * R_exit)
    shape_H = delta_star_um / max(1e-6, theta_um)
    swirl_exit_max_pct = 100.0 * float(np.max(np.abs(uth_o)) / u_mean_out)

    # Check outer-wall tangential shear stress tau_wall(x) along expansion & nozzle contraction
    xs_grid = meta['x_mm']
    Rs_grid = meta['R_out_mm']
    slopes = np.gradient(Rs_grid, xs_grid)
    adj = meta['adj_nodes']
    wn = meta['wall_nodes']
    valid_w = (adj >= 0) & (wn >= 0)
    tau_w = np.full(len(xs_grid), np.nan)
    idx_v = np.where(valid_w)[0]
    tx = 1.0 / np.sqrt(1.0 + slopes[idx_v]**2)
    tr = slopes[idx_v] * tx
    ut_adj = U[adj[idx_v], 0] * tx + U[adj[idx_v], 1] * tr
    dn = np.hypot(pos[wn[idx_v], 0] - pos[adj[idx_v], 0], pos[wn[idx_v], 1] - pos[adj[idx_v], 1]) * tx
    tau_w[idx_v] = RHO * NU * ut_adj / np.maximum(1e-9, dn)

    exp_mask = (xs_grid >= meta['x_neck'] + 1.5) & (xs_grid <= meta['x_z0'] - 1.0) & np.isfinite(tau_w)
    noz_mask = (xs_grid >= settle_h + 1.5) & (xs_grid <= settle_h + nozzle_h - 0.2) & np.isfinite(tau_w)
    min_tau_exp = float(np.min(tau_w[exp_mask])) if np.any(exp_mask) else 0.0
    min_tau_noz = float(np.min(tau_w[noz_mask])) if np.any(noz_mask) else 0.0

    # Distributor 3-passage splits 1.5 mm ahead of foam
    scale_r = flow_r / 30.0
    x_probe = (x_foam_in - 1.5) * 0.001
    xs_all = pos[:, 0]
    at_p = np.isclose(xs_all, xs_all[np.argmin(np.abs(xs_all - x_probe))], atol=1e-9)
    rr_p = pos[at_p, 1]
    uu_p = U[at_p, 0]
    op = np.argsort(rr_p)
    rr_p, uu_p = rr_p[op], uu_p[op]
    bands = [
        (0.0034 * scale_r, 0.0102 * scale_r),
        (0.0112 * scale_r, 0.0193 * scale_r),
        (0.0202 * scale_r, (flow_r + 0.1) * 0.001),
    ]
    qs = [integrate(rr_p[(rr_p >= a) & (rr_p <= b)], uu_p[(rr_p >= a) & (rr_p <= b)])
          if np.sum((rr_p >= a) & (rr_p <= b)) >= 2 else 0.0 for a, b in bands]
    qt = max(1e-12, sum(qs))
    q_splits = tuple(round(100.0 * qi / qt, 1) for qi in qs)

    return dict(
        case=tag,
        flow_r_mm=flow_r,
        expand_h_mm=expand_h,
        pad_h_mm=pad_h,
        cut_len_mm=cut_len,
        settle_h_mm=settle_h,
        nozzle_h_mm=nozzle_h,
        dp_nozzle_Pa=round(float(dp_pa), 1),
        bucket_cm_6lpm=round(float(bucket_cm), 1),
        delta_star_um=round(float(delta_star_um), 1),
        shape_H=round(float(shape_H), 3),
        swirl_exit_max_pct=round(float(swirl_exit_max_pct), 4),
        min_tau_exp_Pa=round(min_tau_exp, 4),
        min_tau_noz_Pa=round(min_tau_noz, 4),
        Q1_pct=q_splits[0],
        Q2_pct=q_splits[1],
        Q3_pct=q_splits[2],
    )


def _fem_worker(job):
    tag, kw = job
    return solve_fem_compact(tag, **kw)


# ---------------------------------------------------------------------------
# 2. Parameterized Transient Discrete-Straw + Retaining-Grid Wedge DNS
# ---------------------------------------------------------------------------
def build_compact_wedge_geo(geo_path: Path, flow_r=30.0, settle_h=12.0, nozzle_h=62.0,
                            grid_open=2.3, grid_web=0.60, grid_rim=1.8):
    theta = 2.5 * math.pi / 180.0
    r_chamber = flow_r * 1e-3
    r_block_in = (flow_r - grid_rim) * 1e-3
    x_in = -0.026
    x_s0 = -0.020
    x_s1 = -0.0012
    x_g1 = 0.0
    x_c0 = settle_h * 1e-3
    x_c1 = x_c0 + nozzle_h * 1e-3
    x_out = x_c1 + 0.0010

    n_noz = 36
    noz_pts = []
    for k in range(1, n_noz):
        t = k / n_noz
        s5 = t**3 * (10.0 - 15.0 * t + 6.0 * t**2)
        rk = (flow_r - (flow_r - 4.0) * s5) * 1e-3
        xk = x_c0 + (nozzle_h * 1e-3) * t
        noz_pts.append((xk, rk))

    straw_walls = []
    r_cursor = 0.00168
    while r_cursor + 0.0006 <= r_block_in + 0.0001:
        straw_walls.append((r_cursor, r_cursor + 0.0006))
        r_cursor += 0.00396

    pitch = (grid_open + grid_web) * 1e-3
    hw = 0.5 * grid_web * 1e-3
    grid_bars = []
    k = 0
    while True:
        rc = (k + 0.5) * pitch
        r0, r1 = rc - hw, rc + hw
        if r1 >= r_block_in - 0.00025:
            break
        if r0 > 0.00025:
            grid_bars.append((r0, r1))
        k += 1

    poly = [
        (x_in, 0.0),
        (x_out, 0.0),
        (x_out, 0.004),
        (x_c1, 0.004),
    ] + list(reversed(noz_pts)) + [
        (x_c0, r_chamber),
        (x_g1, r_chamber),
        (x_g1, r_block_in),
        (x_s1, r_block_in),
        (x_s1, r_chamber),
        (x_in, r_chamber),
    ]

    lines = ["Mesh.MshFileVersion = 2.2;"]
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
Field[1].XMax = {max(0.014, x_c0 + 0.004):.6f};
Field[1].YMin = 0.0;
Field[1].YMax = {r_chamber + 0.0005:.6f};
Field[1].ZMin = -0.01;
Field[1].ZMax = 0.01;
Field[1].Thickness = 0.008;

Field[2] = Box;
Field[2].VIn = 0.00045;
Field[2].VOut = 0.00075;
Field[2].XMin = -0.021;
Field[2].XMax = -0.003;
Field[2].YMin = 0.0;
Field[2].YMax = {r_chamber + 0.0005:.6f};
Field[2].ZMin = -0.01;
Field[2].ZMax = 0.01;

Field[3] = Box;
Field[3].VIn = 0.00055;
Field[3].VOut = 0.00078;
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
    wall_indices = ([f"out[{k}]" for k in range(3, n_outer)]
                    + [f"out[{k}]" for k in range(n_outer + 1, n_outer + 4 * n_holes + 1)])
    lines.append(f"""
Physical Volume("fluid") = {{out[1]}};
Physical Surface("wedgeBack") = {{1}};
Physical Surface("wedgeFront") = {{out[0]}};
Physical Surface("outlet") = {{out[2]}};
Physical Surface("inlet") = {{out[{n_outer}]}};
Physical Surface("walls") = {{{', '.join(wall_indices)}}};
""")
    geo_path.write_text('\n'.join(lines))


def run_wedge_dns_worker(job):
    work_root, tag, flow_r, settle_h, nozzle_h, resume = job
    cdir = work_root / tag
    u_sup = Q_M3S / (math.pi * (flow_r * 1e-3)**2)
    cr = (flow_r / 4.0)**2

    done = False
    if resume and (cdir / 'constant' / 'polyMesh' / 'owner').exists():
        snaps = list_time_dirs(cdir, t_min=0.56)
        if snaps:
            done = True

    if not done:
        if cdir.exists():
            shutil.rmtree(cdir)
        write_common_of_dicts(cdir, end_time=0.60, dt=8.0e-4, write_interval=0.04, max_co=9.0, n_procs=1)
        build_compact_wedge_geo(cdir / 'domain.geo', flow_r=flow_r, settle_h=settle_h, nozzle_h=nozzle_h)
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
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      U;
}}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform ({u_sup:.6f} 0 0);
boundaryField
{{
    inlet       {{ type fixedValue; value uniform ({u_sup:.6f} 0 0); }}
    outlet      {{ type inletOutlet; inletValue uniform (0 0 0); value uniform ({u_sup * cr:.6f} 0 0); }}
    walls       {{ type noSlip; }}
    wedgeFront  {{ type wedge; }}
    wedgeBack   {{ type wedge; }}
    defaultFaces {{ type slip; }}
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
    x_out = x_c0 + nozzle_h * 1e-3 + 0.0010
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

    _, cv_set, tux_set, tur_set = station_stats(x_c0, 0.0008, r_ch)
    u_ex, cv_ex, tux_ex, tur_ex = station_stats(x_out - 0.0005, 0.0005, 0.004)
    in_sl = (x_m >= -0.0255) & (x_m <= -0.0235)
    out_sl = x_m >= x_out - 0.0009
    dp_pa = RHO * float(p_all[:, in_sl].mean() - p_all[:, out_sl].mean())

    return dict(
        case=tag,
        cells=n_cells,
        flow_r_mm=flow_r,
        settle_h_mm=settle_h,
        nozzle_h_mm=nozzle_h,
        contraction_in_cv90_pct=round(cv_set, 2),
        contraction_in_tu_pct=round(tux_set, 3),
        exit_cv90_pct=round(cv_ex, 3),
        exit_tu_axial_pct=round(tux_ex, 4),
        exit_tu_radial_pct=round(tur_ex, 4),
        dp_postgrid_Pa=round(dp_pa, 1),
    )


# ---------------------------------------------------------------------------
# 3. Parameterized Full-3D Curved Garden Hose + 4-Spoke Distributor + Gyroid
# ---------------------------------------------------------------------------
def bore_radius_compact_mm(x_mm: np.ndarray, flow_r=30.0, expand_h=36.0,
                           x_dist_out=-65.2, settle_h=12.0, nozzle_h=62.0) -> np.ndarray:
    x_z0 = x_dist_out - 4.7
    x_neck = x_z0 - expand_h
    z = x_dist_out - x_mm
    z_neck = x_dist_out - x_neck
    t_vane = np.clip((z_neck - z) / expand_h, 0.0, 1.0)
    f = guide_f(t_vane)
    r_out = np.where(x_mm < x_neck, 9.0,
                     np.where(x_mm < x_dist_out, 9.0 + (flow_r - 9.0) * f, flow_r))
    t_noz = np.clip((x_mm - settle_h) / nozzle_h, 0.0, 1.0)
    s5 = t_noz**3 * (10.0 - 15.0 * t_noz + 6.0 * t_noz**2)
    r_out = np.where(x_mm > x_dist_out, flow_r - (flow_r - 4.0) * s5, r_out)
    return r_out


def build_compact_duct_stls(tri_dir: Path, flow_r=30.0, expand_h=36.0,
                            x_dist_out=-65.2, settle_h=12.0, nozzle_h=62.0):
    x_z0 = x_dist_out - 4.7
    x_neck = x_z0 - expand_h
    x_throat = x_neck - 6.0      # e.g. -111.9 mm at baseline
    x_bend_end = x_throat - 4.0  # e.g. -115.9 mm at baseline
    x_exit = settle_h + nozzle_h + 1.6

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

    x_body = np.linspace(x_bend_end + 1.4, x_exit, 175)
    C = np.vstack([upstream, np.column_stack([x_body, np.zeros_like(x_body), np.zeros_like(x_body)])]) * 1e-3
    R = np.concatenate([
        np.full(len(upstream), 9.0),
        bore_radius_compact_mm(x_body, flow_r=flow_r, expand_h=expand_h,
                               x_dist_out=x_dist_out, settle_h=settle_h, nozzle_h=nozzle_h),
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


def build_compact_obstacle_stl(stl_path: Path, flow_r=30.0, expand_h=36.0,
                               x_dist_out=-65.2, gyroid_h=9.5, dx_mm=0.26):
    x_z0 = x_dist_out - 4.7
    x_neck = x_z0 - expand_h
    x_land = x_neck - 0.8
    x_min = x_neck - 4.0
    x_max = (x_dist_out + gyroid_h + 1.8) if gyroid_h > 0 else (x_dist_out + 2.0)
    r_lim = flow_r + 1.4

    xs = np.arange(x_min, x_max + dx_mm, dx_mm, dtype=np.float32)
    ys = np.arange(-r_lim, r_lim + dx_mm, dx_mm, dtype=np.float32)
    zs = np.arange(-r_lim, r_lim + dx_mm, dx_mm, dtype=np.float32)
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing='ij')
    R = np.sqrt(Y**2 + Z**2)

    z_loc = x_dist_out - X
    z_neck, z_land = x_dist_out - x_neck, x_dist_out - x_land
    t_vane = np.clip((z_neck - z_loc) / expand_h, 0.0, 1.0)
    f = guide_f(t_vane).astype(np.float32)
    df = guide_df(t_vane).astype(np.float32)
    r_hull = np.where(X < x_neck, 9.0, np.where(X < x_dist_out, 9.0 + (flow_r - 9.0) * f, flow_r)).astype(np.float32)

    scale_r = flow_r / 30.0
    hub_exit = 3.60 * scale_r
    solid = np.full(X.shape, -1.0, dtype=np.float32)

    # 1. Hub + 2:1 elliptical nosecone
    s_hub = np.clip((z_loc - z_land) / 1.5, 0.0, 1.0)
    r_hub = np.where(z_loc > z_land,
                     np.sqrt(np.maximum(0.0, 0.80**2 * (1.0 - s_hub**2))),
                     0.80 + (hub_exit - 0.80) * f)
    in_hub = (X >= x_land - 1.5) & (X <= x_dist_out) & (R <= r_hub)
    solid = np.where(in_hub, 1.0, solid)

    # 2. Two curved annular vanes
    s_vane = np.clip((z_loc - z_land) / 1.1, 0.0, 1.0)
    w_cap = np.sqrt(np.maximum(0.0, 0.95**2 * (1.0 - s_vane**2)))
    for ri, ro in ((3.15, 10.70 * scale_r), (6.10, 19.75 * scale_r)):
        rc = ri + (ro - ri) * f
        slope = (ro - ri) * df / expand_h
        w_body = (0.95 + 0.15 * f) * np.sqrt(1.0 + slope**2)
        w = np.where(z_loc > z_land, w_cap, w_body)
        in_vane = (X >= x_land - 1.1) & (X <= x_dist_out) & (np.abs(R - rc) <= 0.5 * w)
        solid = np.where(in_vane, 1.0, solid)

    # 3. Four 3/4-height 1.0 mm radial spokes
    x_spoke_start = x_z0 - 0.74 * expand_h
    in_spoke_ax = (X >= x_spoke_start) & (X <= x_dist_out) & (R <= r_hull - 0.25)
    in_spoke_cross = (np.abs(Y) <= 0.52) | (np.abs(Z) <= 0.52)
    solid = np.where(in_spoke_ax & in_spoke_cross, 1.0, solid)

    # 4. Optional downstream 3D Sheet-Gyroid pre-mixer puck
    if gyroid_h > 0:
        cell_mm = max(7.8, 9.5 * min(1.0, gyroid_h / 9.0))
        k = 2.0 * math.pi / cell_mm
        g = np.sin(k * X) * np.cos(k * Y) + np.sin(k * Y) * np.cos(k * Z) + np.sin(k * Z) * np.cos(k * X)
        gx0 = x_dist_out + 0.45
        gx1 = x_dist_out + gyroid_h - 0.30
        in_gyr = (X >= gx0) & (X <= gx1) & (R <= flow_r - 0.35) & (np.abs(g) <= 0.29)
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


def run_hose3d_compact_worker(job):
    work_root, tag, cfg, resume = job
    flow_r = cfg['flow_r']
    expand_h = cfg['expand_h']
    gyroid_h = cfg['gyroid_h']
    foam_h = cfg['foam_h']
    cut_len = cfg['cut_len']
    settle_h = cfg['settle_h']
    nozzle_h = cfg['nozzle_h']

    x_straw_in = -1.2 - cut_len
    x_foam_in = x_straw_in - foam_h
    x_dist_out = x_foam_in - gyroid_h
    x_z0 = x_dist_out - 4.7
    x_neck = x_z0 - expand_h
    x_throat = x_neck - 6.0
    x_exit = settle_h + nozzle_h + 1.6

    cdir = work_root / tag
    done = False
    if resume and (cdir / 'constant' / 'polyMesh' / 'owner').exists():
        snaps = list_time_dirs(cdir, t_min=1.0)
        if snaps and snaps[-1][0] >= 195.0:
            done = True

    if not done:
        if cdir.exists():
            shutil.rmtree(cdir)
        (cdir / '0').mkdir(parents=True, exist_ok=True)
        (cdir / 'constant').mkdir(parents=True, exist_ok=True)
        (cdir / 'system').mkdir(parents=True, exist_ok=True)
        tri_dir = cdir / 'constant' / 'triSurface'
        bbox_min, bbox_max, u_in_vec = build_compact_duct_stls(
            tri_dir, flow_r=flow_r, expand_h=expand_h,
            x_dist_out=x_dist_out, settle_h=settle_h, nozzle_h=nozzle_h)
        build_compact_obstacle_stl(
            tri_dir / 'obstacle.stl', flow_r=flow_r, expand_h=expand_h,
            x_dist_out=x_dist_out, gyroid_h=gyroid_h,
            dx_mm=0.24 if flow_r < 26.0 else 0.27)

        dx_base = 0.0025 if flow_r < 26.0 else 0.0028
        nx = max(10, int(math.ceil((bbox_max[0] - bbox_min[0]) / dx_base)))
        ny = max(10, int(math.ceil((bbox_max[1] - bbox_min[1]) / dx_base)))
        nz = max(10, int(math.ceil((bbox_max[2] - bbox_min[2]) / dx_base)))
        x0, y0, z0 = bbox_min
        x1, y1, z1 = bbox_min + np.array([nx, ny, nz]) * dx_base

        (cdir / 'system' / 'blockMeshDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}}
scale   1;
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
        gyr_geom, gyr_ref = '', ''
        if gyroid_h > 0:
            gyr_geom = f"""
    gyroidZoneBox
    {{
        type searchableBox;
        min ({(x_dist_out - 1.0)*1e-3:.5f} {-r_box:.5f} {-r_box:.5f});
        max ({(x_foam_in + 1.0)*1e-3:.5f}  {r_box:.5f}  {r_box:.5f});
    }}"""
            gyr_ref = """
        gyroidZoneBox { mode inside; levels ((1E15 2)); }"""

        loc_x = 0.5 * settle_h * 1e-3
        (cdir / 'system' / 'snappyHexMeshDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      snappyHexMeshDict;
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
        max ({(x_dist_out + 2.0)*1e-3:.5f} {r_box:.5f} {r_box:.5f});
    }}
    tipBox
    {{
        type searchableBox;
        min ({(x_exit - 26.0)*1e-3:.5f} -0.012 -0.012);
        max ({(x_exit + 2.0)*1e-3:.5f}   0.012  0.012);
    }}{gyr_geom}
}}
castellatedMeshControls
{{
    maxLocalCells       600000;
    maxGlobalCells      1600000;
    minRefinementCells  5;
    maxLoadUnbalance    0.15;
    nCellsBetweenLevels 2;
    features            ();
    refinementSurfaces
    {{
        inlet     {{ level (1 1); patchInfo {{ type patch; }} }}
        outlet    {{ level (2 2); patchInfo {{ type patch; }} }}
        outerWall {{ level (1 2); patchInfo {{ type wall; }} }}
        obstacle  {{ level (2 2); patchInfo {{ type wall; }} }}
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
    nSmoothPatch    3;
    tolerance       2.0;
    nSolveIter      30;
    nRelaxIter      5;
}}
addLayersControls
{{
    relativeSizes true;
    layers {{}}
    expansionRatio 1.2;
    finalLayerThickness 0.3;
    minThickness 0.1;
    nGrow 0;
    featureAngle 60;
    nRelaxIter 3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    minMedianAxisAngle 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
}}
meshQualityControls
{{
    maxNonOrtho 70;
    maxBoundarySkewness 20;
    maxInternalSkewness 4;
    maxConcave 80;
    minVol 1e-16;
    minTetQuality -1e30;
    minArea -1;
    minTwist 0.01;
    minDeterminant 0.001;
    minFaceWeight 0.02;
    minVolRatio 0.01;
    minTriangleTwist -1;
    nSmoothScale 4;
    errorReduction 0.75;
}}
mergeTolerance 1e-6;
""")

        r_cyl = (flow_r + 2.0) * 1e-3
        (cdir / 'system' / 'topoSetDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      topoSetDict;
}}
actions
(
    {{
        name    foamCells;
        type    cellSet;
        action  new;
        source  cylinderToCell;
        sourceInfo {{ p1 ({x_foam_in*1e-3:.5f} 0 0); p2 ({x_straw_in*1e-3:.5f} 0 0); radius {r_cyl:.4f}; }}
    }}
    {{
        name    foamZone;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        sourceInfo {{ set foamCells; }}
    }}
    {{
        name    strawCells;
        type    cellSet;
        action  new;
        source  cylinderToCell;
        sourceInfo {{ p1 ({x_straw_in*1e-3:.5f} 0 0); p2 (-0.0012 0 0); radius {r_cyl:.4f}; }}
    }}
    {{
        name    strawZone;
        type    cellZoneSet;
        action  new;
        source  setToCellZone;
        sourceInfo {{ set strawCells; }}
    }}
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
    }}
);
""")

        foam_k = 1e-7
        d_foam = 1.0 / foam_k
        f_foam = 0.24 / math.sqrt(foam_k)
        # Straw entrance/exit minor loss scales as 1 / (cut_len_m * phi^2) -> f = 2 * beta!
        f_straw_ax = 1.0 / ((cut_len * 1e-3) * 0.59**2)
        (cdir / 'constant' / 'fvOptions').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvOptions;
}}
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
}}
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
            d   (4.8037e6 1.0e9 1.0e9);
            f   ({f_straw_ax:.3f} 400.0 400.0);
            coordinateSystem
            {{
                type cartesian; origin (0 0 0);
                coordinateRotation {{ type axesRotation; e1 (1 0 0); e2 (0 1 0); }}
            }}
        }}
    }}
}}
screenPorosity
{{
    type            explicitPorositySource;
    active          yes;
    explicitPorositySourceCoeffs
    {{
        selectionMode   cellZone;
        cellZone        screenZone;
        type            DarcyForchheimer;
        DarcyForchheimerCoeffs
        {{
            d   (0 0 0);
            f   (683.33 683.33 683.33);
            coordinateSystem
            {{
                type cartesian; origin (0 0 0);
                coordinateRotation {{ type axesRotation; e1 (1 0 0); e2 (0 1 0); }}
            }}
        }}
    }}
}}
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
endTime         160;
deltaT          1;
writeControl    timeStep;
writeInterval   40;
purgeWrite      1;
writeFormat     ascii;
writePrecision  7;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
""")
        (cdir / 'system' / 'fvSchemes').write_text("""FoamFile
{
    version 2.0; format ascii; class dictionary; object fvSchemes;
}
ddtSchemes { default steadyState; }
gradSchemes { default cellLimited Gauss linear 1; }
divSchemes
{
    default none;
    div(phi,U) bounded Gauss linearUpwind grad(U);
    div(phi,k) bounded Gauss upwind;
    div(phi,omega) bounded Gauss upwind;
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
    p { solver PCG; preconditioner DIC; tolerance 1e-7; relTol 0.02; }
    "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0.05; }
}
SIMPLE { nNonOrthogonalCorrectors 1; consistent yes; pRefCell 0; pRefValue 0; }
relaxationFactors
{
    fields { p 0.35; }
    equations { U 0.7; k 0.6; omega 0.6; }
}
""")

        run_cmd(['blockMesh'], cdir, cdir / 'log.blockMesh')
        run_cmd(['snappyHexMesh', '-overwrite'], cdir, cdir / 'log.snappyHexMesh')
        run_cmd(['topoSet'], cdir, cdir / 'log.topoSet')
        run_cmd(['checkMesh'], cdir, cdir / 'log.checkMesh')
        run_cmd(['simpleFoam'], cdir, cdir / 'log.simpleFoam')

    # Post-process 3D fields
    C = read_cell_centres(cdir)
    n_cells = len(C)
    valid_snaps = [(tv, td) for tv, td in list_time_dirs(cdir, t_min=1.0)
                   if (td / 'U').exists() and (td / 'p').exists()]
    _, t_dir = valid_snaps[-1]
    U = read_internal_vector(t_dir / 'U', n_cells)
    p = read_internal_scalar(t_dir / 'p', n_cells)

    x_mm = C[:, 0] * 1000.0
    y_mm = C[:, 1] * 1000.0
    z_mm = C[:, 2] * 1000.0
    r_mm = np.sqrt(y_mm**2 + z_mm**2)
    ang = np.arctan2(z_mm, y_mm)

    def get_slice(x0_mm, dx_mm=1.1, r_lim_mm=flow_r + 0.4):
        m = (x_mm >= x0_mm - dx_mm) & (x_mm <= x0_mm + dx_mm) & (r_mm <= r_lim_mm)
        rs = r_mm[m]
        angs = ang[m]
        Us = U[m]
        ps = p[m]
        ux = Us[:, 0]
        ur = Us[:, 1] * np.cos(angs) + Us[:, 2] * np.sin(angs)
        uth = -Us[:, 1] * np.sin(angs) + Us[:, 2] * np.cos(angs)
        return rs, angs, ux, ur, uth, ps

    def quad_skew(angs, ux):
        q_means = []
        for q_idx in range(4):
            a0 = q_idx * 0.5 * math.pi
            mask = np.cos(angs - a0) >= math.cos(0.25 * math.pi) - 1e-6
            if np.any(mask):
                q_means.append(float(np.mean(ux[mask])))
        qa = np.array(q_means)
        return 100.0 * float(qa.max() - qa.min()) / max(1e-9, abs(float(qa.mean())))

    def slice_cv(rs, ux, r_max, frac=0.90):
        inner = rs <= frac * r_max
        if not np.any(inner):
            inner = np.ones_like(rs, dtype=bool)
        um = float(np.mean(ux[inner]))
        return 100.0 * float(np.std(ux[inner])) / max(1e-9, abs(um))

    rs_d, _, ux_d, _, _, _ = get_slice(x_dist_out + 0.25, dx_mm=0.9)
    rs_s, ang_s, ux_s, ur_s, uth_s, _ = get_slice(x_straw_in - 0.55, dx_mm=0.9)
    rs_c, ang_c, ux_c, ur_c, uth_c, _ = get_slice(0.5 * settle_h, dx_mm=max(0.9, 0.12 * settle_h))
    rs_e, ang_e, ux_e, ur_e, uth_e, p_e = get_slice(x_exit - 0.9, dx_mm=0.9, r_lim_mm=4.05)
    _, _, _, _, _, p_in = get_slice(x_throat, dx_mm=1.2, r_lim_mm=9.1)

    dp_housing_pa = RHO * float(np.mean(p_in) - np.mean(p_e))
    bucket_cm = 100.0 * (dp_housing_pa + hose_dp_pa(6.0, length_m=1.5)) / (RHO * 9.81)

    dist_rev_pct = 100.0 * float(np.mean(ux_d < -0.002)) if len(ux_d) else 0.0
    straw_in_cv = slice_cv(rs_s, ux_s, flow_r)
    straw_in_skew = quad_skew(ang_s, ux_s)
    straw_in_cf = 100.0 * float(np.sqrt(np.mean(ur_s**2 + uth_s**2))) / max(1e-9, abs(float(np.mean(ux_s))))

    settle_cv = slice_cv(rs_c, ux_c, flow_r, frac=0.90)
    settle_skew = quad_skew(ang_c[rs_c <= 0.90 * flow_r], ux_c[rs_c <= 0.90 * flow_r])
    settle_cf = 100.0 * float(np.sqrt(np.mean(ur_c**2 + uth_c**2))) / max(1e-9, abs(float(np.mean(ux_c))))

    core_e = rs_e <= 2.9
    exit_core_cv = slice_cv(rs_e, ux_e, 4.0, frac=0.72)
    u_ex_mean = max(1e-9, float(np.mean(ux_e[core_e] if np.any(core_e) else ux_e)))
    exit_swirl_pct = 100.0 * float(np.percentile(np.abs(uth_e[core_e] if np.any(core_e) else uth_e), 95)) / u_ex_mean

    bud = design_geometry_budget(
        flow_r=flow_r, expand_h=expand_h, gyroid_h=gyroid_h, foam_h=foam_h,
        cut_len=cut_len, settle_h=settle_h, nozzle_h=nozzle_h,
        wall=cfg.get('wall', 4.4), slim_shell=cfg.get('slim_shell', False))

    return dict(
        case=tag,
        cells=n_cells,
        flow_r_mm=flow_r,
        expand_h_mm=expand_h,
        gyroid_h_mm=gyroid_h,
        foam_h_mm=foam_h,
        cut_len_mm=cut_len,
        settle_h_mm=settle_h,
        nozzle_h_mm=nozzle_h,
        total_len_mm=bud['total_len_mm'],
        collar_od_mm=bud['collar_od_mm'],
        plastic_cm3=bud['plastic_cm3'],
        straw_count=bud['straw_count'],
        oring_spec=bud['oring_spec'],
        exp_overhang_deg=bud['exp_overhang_deg'],
        noz_overhang_deg=bud['noz_overhang_deg'],
        dp_housing_Pa=round(dp_housing_pa, 1),
        bucket_cm_6lpm=round(bucket_cm, 1),
        dist_reverse_pct=round(dist_rev_pct, 2),
        straw_in_CV_pct=round(straw_in_cv, 2),
        straw_in_quad_skew_pct=round(straw_in_skew, 2),
        straw_in_crossflow_pct=round(straw_in_cf, 2),
        settle_CV_pct=round(settle_cv, 2),
        settle_quad_skew_pct=round(settle_skew, 2),
        settle_crossflow_pct=round(settle_cf, 3),
        exit_core_CV_pct=round(exit_core_cv, 3),
        exit_swirl_pct=round(exit_swirl_pct, 3),
    )


def run_all(work_dir: Path, out_dir: Path, resume=True):
    work_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Axisymmetric BL + Swirl FEM Campaign (16 standard + 5 dense-sponge width cases)
    fem_csv = out_dir / 'compact_fem_results.csv'
    fem_specs = [
        ('FEM_B0_current',       dict(flow_r=30, expand_h=36, pad_h=19, cut_len=45, settle_h=12, nozzle_h=62)),
        ('FEM_straw35',          dict(flow_r=30, expand_h=36, pad_h=19, cut_len=35, settle_h=12, nozzle_h=62)),
        ('FEM_straw28',          dict(flow_r=30, expand_h=36, pad_h=19, cut_len=28, settle_h=12, nozzle_h=62)),
        ('FEM_straw22',          dict(flow_r=30, expand_h=36, pad_h=19, cut_len=22, settle_h=12, nozzle_h=62)),
        ('FEM_straw14',          dict(flow_r=30, expand_h=36, pad_h=19, cut_len=14, settle_h=12, nozzle_h=62)),
        ('FEM_exp32',            dict(flow_r=30, expand_h=32, pad_h=19, cut_len=45, settle_h=12, nozzle_h=62)),
        ('FEM_exp28_43deg',      dict(flow_r=30, expand_h=28, pad_h=19, cut_len=45, settle_h=12, nozzle_h=62)),
        ('FEM_pad15',            dict(flow_r=30, expand_h=36, pad_h=15, cut_len=45, settle_h=12, nozzle_h=62)),
        ('FEM_pad12',            dict(flow_r=30, expand_h=36, pad_h=12, cut_len=45, settle_h=12, nozzle_h=62)),
        ('FEM_noz55',            dict(flow_r=30, expand_h=36, pad_h=19, cut_len=45, settle_h=12, nozzle_h=55)),
        ('FEM_noz50_44deg',      dict(flow_r=30, expand_h=36, pad_h=19, cut_len=45, settle_h=12, nozzle_h=50)),
        ('FEM_W1_r27_10pct',     dict(flow_r=27, expand_h=28, pad_h=17, cut_len=32, settle_h=9,  nozzle_h=48)),
        ('FEM_W2_r24_20pct',     dict(flow_r=24, expand_h=24, pad_h=15, cut_len=28, settle_h=8,  nozzle_h=42)),
        ('FEM_W3_r21_30pct',     dict(flow_r=21, expand_h=19, pad_h=14, cut_len=20, settle_h=7,  nozzle_h=36)),
        ('FEM_W4_r18_40pct',     dict(flow_r=18, expand_h=15, pad_h=14, cut_len=20, settle_h=6,  nozzle_h=30)),
        ('FEM_C1_compact_r30',   dict(flow_r=30, expand_h=28, pad_h=15, cut_len=28, settle_h=8,  nozzle_h=50)),
        # Denser filter sponge (K = 1.5e-8 m^2, e.g. 45-60 PPI sponge) sensitivity across widths:
        ('FEM_dense_B0_r30',     dict(flow_r=30, expand_h=36, pad_h=10, cut_len=45, settle_h=12, nozzle_h=62, foam_k=1.5e-8)),
        ('FEM_dense_W1_r27',     dict(flow_r=27, expand_h=28, pad_h=8.5, cut_len=32, settle_h=9, nozzle_h=48, foam_k=1.5e-8)),
        ('FEM_dense_W2_r24',     dict(flow_r=24, expand_h=24, pad_h=7.5, cut_len=28, settle_h=8, nozzle_h=42, foam_k=1.5e-8)),
        ('FEM_dense_W3_r21',     dict(flow_r=21, expand_h=19, pad_h=7.0, cut_len=20, settle_h=7, nozzle_h=36, foam_k=1.5e-8)),
        ('FEM_dense_W4_r18',     dict(flow_r=18, expand_h=15, pad_h=7.0, cut_len=20, settle_h=6, nozzle_h=30, foam_k=1.5e-8)),
    ]
    existing_fem = {}
    if resume and fem_csv.exists():
        with fem_csv.open() as f:
            for row in csv.DictReader(f):
                existing_fem[row['case']] = row
    todo_fem = [(t, kw) for t, kw in fem_specs if t not in existing_fem]
    print(f"=== [1/3] Axisymmetric 12-um BL & Swirl FEM ({len(todo_fem)} new, {len(existing_fem)} cached) ===", flush=True)
    if todo_fem:
        with ProcessPoolExecutor(max_workers=4) as ex:
            for r in ex.map(_fem_worker, todo_fem):
                existing_fem[r['case']] = r
                print(f"  {r['case']:20s} | bucket={r['bucket_cm_6lpm']:4.1f} cm | d*={r['delta_star_um']:5.1f} um | "
                      f"min_tau(exp/noz)={r['min_tau_exp_Pa']:.3f}/{r['min_tau_noz_Pa']:.2f} Pa", flush=True)
    fem_rows = [existing_fem[t] for t, _ in fem_specs]
    with fem_csv.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(fem_rows[0].keys()))
        w.writeheader()
        w.writerows(fem_rows)

    # 2. Transient Discrete-Straw + Retaining-Grid Wedge DNS (6 cases, ~60s total!)
    print("\n=== [2/3] Running 6 Transient Discrete-Straw & Grid Wake DNS Cases ===", flush=True)
    dns_root = work_dir / 'dns_wedge'
    dns_specs = [
        (dns_root, 'DNS_B0_r30_set12_noz62', 30.0, 12.0, 62.0, resume),
        (dns_root, 'DNS_C1_r30_set8_noz50',  30.0,  8.0, 50.0, resume),
        (dns_root, 'DNS_S5_r30_set5_noz50',  30.0,  5.0, 50.0, resume),
        (dns_root, 'DNS_W1_r27_set9_noz48',  27.0,  9.0, 48.0, resume),
        (dns_root, 'DNS_W2_r24_set8_noz42',  24.0,  8.0, 42.0, resume),
        (dns_root, 'DNS_W3_r21_set7_noz36',  21.0,  7.0, 36.0, resume),
    ]
    dns_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(run_wedge_dns_worker, dns_specs):
            dns_rows.append(r)
            print(f"  {r['case']:24s} | settle_CV={r['contraction_in_cv90_pct']:5.2f}% | "
                  f"exit_CV90={r['exit_cv90_pct']:5.3f}% | exit_Tu={r['exit_tu_axial_pct']:.4f}%", flush=True)
    with (out_dir / 'compact_dns_results.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(dns_rows[0].keys()))
        w.writeheader()
        w.writerows(dns_rows)

    # 3. Full-3D Twisted 90-deg Curved Hose + 4-Spoke Distributor + Gyroid RANS (10 cases)
    print("\n=== [3/3] Running 10 Full-3D Curved-Hose + Gyroid OpenFOAM Cases ===", flush=True)
    h3d_root = work_dir / 'hose3d_compact'
    h3d_specs = [
        ('3D_B0_current', dict(
            flow_r=30.0, expand_h=36.0, gyroid_h=9.5, foam_h=9.5, cut_len=45.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_S1_gyroid_straw30', dict(
            flow_r=30.0, expand_h=36.0, gyroid_h=9.5, foam_h=9.5, cut_len=30.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_S2_gyroid_straw22', dict(
            flow_r=30.0, expand_h=36.0, gyroid_h=9.5, foam_h=9.5, cut_len=22.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_S3_gyroid_straw14', dict(
            flow_r=30.0, expand_h=36.0, gyroid_h=9.5, foam_h=9.5, cut_len=14.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_S4_nogyroid_straw22', dict(
            flow_r=30.0, expand_h=36.0, gyroid_h=0.0, foam_h=19.0, cut_len=22.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_T1_exp28_pad15', dict(
            flow_r=30.0, expand_h=28.0, gyroid_h=7.5, foam_h=7.5, cut_len=45.0,
            settle_h=12.0, nozzle_h=62.0, wall=4.4, slim_shell=False)),
        ('3D_C1_compact_std_r30', dict(
            flow_r=30.0, expand_h=28.0, gyroid_h=7.5, foam_h=7.5, cut_len=28.0,
            settle_h=8.0, nozzle_h=50.0, wall=3.2, slim_shell=True)),
        ('3D_W1_narrow10_r27', dict(
            flow_r=27.0, expand_h=28.0, gyroid_h=8.5, foam_h=8.5, cut_len=32.0,
            settle_h=9.0, nozzle_h=48.0, wall=3.4, slim_shell=True)),
        ('3D_W2_narrow20_r24', dict(
            flow_r=24.0, expand_h=24.0, gyroid_h=7.5, foam_h=7.5, cut_len=28.0,
            settle_h=8.0, nozzle_h=42.0, wall=3.2, slim_shell=True)),
        ('3D_W3_narrow30_r21', dict(
            flow_r=21.0, expand_h=19.0, gyroid_h=7.0, foam_h=7.0, cut_len=20.0,
            settle_h=7.0, nozzle_h=36.0, wall=3.0, slim_shell=True)),
    ]
    h3d_jobs = [(h3d_root, tag, cfg, resume) for tag, cfg in h3d_specs]
    h3d_rows = []
    with ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(run_hose3d_compact_worker, h3d_jobs):
            h3d_rows.append(r)
            print(f"  {r['case']:24s} | {r['total_len_mm']:5.1f}x{r['collar_od_mm']:4.1f} mm ({r['plastic_cm3']:5.1f} cm3) | "
                  f"bucket={r['bucket_cm_6lpm']:4.1f} cm | settle_CV={r['settle_CV_pct']:4.2f}% "
                  f"(skew={r['settle_quad_skew_pct']:4.2f}%) | exit_swirl={r['exit_swirl_pct']:.2f}%", flush=True)
    with (out_dir / 'compact_hose3d_results.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(h3d_rows[0].keys()))
        w.writeheader()
        w.writerows(h3d_rows)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work-dir', type=Path, default=Path('/tmp/laminar_cfd/compact'))
    ap.add_argument('--out-dir', type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument('--fresh', action='store_true')
    args = ap.parse_args()
    run_all(args.work_dir, args.out_dir, resume=not args.fresh)
