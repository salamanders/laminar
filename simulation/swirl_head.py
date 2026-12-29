"""Boundary-layer-graded axisymmetric Navier-Stokes + swirl solver & bucket head model.

Extends flow.py (keeping flow.py untouched) to 4 nodal DOFs: (u_x, u_r, u_theta, p/rho),
with ~12-15 um near-wall radial grading at the 8 mm lip, outer straw-wall gap swirl/axial
bypass modeling, land_h exit boundary-layer sweeps, and gravity-bucket operating curves.
"""
import argparse
import csv
import os
from pathlib import Path
import numpy as np
from flow import RHO, NU, guide_f, guide_df, integrate


def mesh_bl(h=0.56, land_h=1.6, cut_len=45.0, slip_contraction=False):
    """Body-fitted mesh with near-wall geometric boundary-layer clustering at R_out."""
    if slip_contraction:
        # Pure 30 mm -> 4 mm smooth quintic contraction benchmark for r * u_theta invariance
        x = np.linspace(0.0, 75.6, int(round(75.6 / h)) + 1)
        t_noz = np.clip((x - 12.0) / 62.0, 0.0, 1.0)
        R_out = 30.0 - 26.0 * t_noz**3 * (10 - 15 * t_noz + 6 * t_noz**2)
        nr = max(24, int(round(26.0 / h)))
        s = np.linspace(0.0, 1.0, nr + 1)
        r = R_out[:, None] * s[None, :]
        X = np.broadcast_to(x[:, None], r.shape)
        ids = np.arange(r.size).reshape(r.shape)
        i = ids[:-1, :-1].ravel()
        n = r.shape[1]
        tri = np.vstack((np.c_[i, i + n, i + n + 1], np.c_[i, i + n + 1, i + 1]))
        pos = np.column_stack((X.ravel(), r.ravel())) * 0.001
        x0, r0 = pos.T
        wall = np.isclose(r0, np.interp(x0 * 1000, x, R_out) * 0.001, atol=1e-7)
        fixed = np.zeros((len(pos), 4), bool)
        fixed[r0 == 0, 1:3] = True
        fixed[x0 == x0.min(), :3] = True
        # Impermeable meridian wall (u_x = u_r = 0), free-slip azimuthal wall (u_theta free)
        fixed[wall & (x0 > x0.min()) & (r0 > 0), :2] = True
        return pos, tri, fixed

    def axis(edges, steps):
        parts = [np.linspace(a, b, max(2, int(np.ceil((b - a) / (s * h)))), endpoint=False)
                 for (a, b), s in zip(zip(edges, edges[1:]), steps)]
        return np.r_[np.concatenate(parts), edges[-1]]

    # Shift upstream coordinates cleanly when cut_len != 45.0 mm
    d_cut = cut_len - 45.0
    x_straw_in = -46.2 - d_cut
    x_foam_in = -65.2 - d_cut
    x_z0 = -69.9 - d_cut
    L_exp = 36.0
    x_neck = x_z0 - L_exp
    x_land = x_neck - 0.8
    x_vtip = x_land - 1.1
    x_htip = x_land - 1.5
    x_inlet = x_neck - 6.0
    x_tip = 74.0 + land_h
    ris, exits = (3.15, 6.10), (10.70, 19.75)

    edges = [x_inlet, x_htip, x_vtip, x_land, x_neck, x_neck + 11.0, x_neck + 25.0,
             x_z0, x_foam_in, x_foam_in + 3.2, x_straw_in, -1.2, 0.0, 12.0, 36.0, 55.0, 68.0, 73.2]
    steps = [.55, .24, .24, .28, .52, .58, .52, .40, .38,
             1.0, 2.2, .46, .90, .95, .75, .40, .20]
    if x_tip > 73.35:
        edges.append(x_tip)
        steps.append(.12)
    else:
        edges[-1] = x_tip

    x = axis(edges, steps)
    z = x_foam_in - x
    z_neck, z_land = x_foam_in - x_neck, x_foam_in - x_land
    t_vane = np.clip((z_neck - z) / L_exp, 0.0, 1.0)
    f, df = guide_f(t_vane), guide_df(t_vane)

    R_out = np.where(x < x_neck, 9.0, np.where(x < x_foam_in, 9.0 + 21.0 * f, 30.0))
    t_noz = np.clip((x - 12.0) / 62.0, 0.0, 1.0)
    R_out = np.where(x > x_foam_in, 30.0 - 26.0 * t_noz**3 * (10 - 15 * t_noz + 6 * t_noz**2), R_out)

    s_hub = np.clip((z - z_land) / 1.5, 0.0, 1.0)
    r_hub = np.where(z > z_land, np.sqrt(0.20**2 + (0.80**2 - 0.20**2) * (1.0 - s_hub**2)),
                     0.80 + (3.60 - 0.80) * f)
    r_hub = np.where(x > x_foam_in, 3.60 * R_out / 30.0, r_hub)

    s_vane = np.clip((z - z_land) / 1.1, 0.0, 1.0)
    w_cap = np.sqrt(0.28**2 + (0.95**2 - 0.28**2) * (1.0 - s_vane**2))

    def vane(ri, ro):
        rc = np.where(x > x_foam_in, ro * R_out / 30.0, ri + (ro - ri) * f)
        slope = (ro - ri) * df / L_exp
        w_body = (0.95 + (1.10 - 0.95) * f) * np.sqrt(1.0 + slope**2)
        w = np.where(z > z_land, w_cap, np.where(x > x_foam_in, 1.10 * R_out / 30.0, w_body))
        return rc - w / 2, rc + w / 2

    v1_in, v1_out = vane(ris[0], exits[0])
    v2_in, v2_out = vane(ris[1], exits[1])
    bounds = np.column_stack([np.zeros_like(x), r_hub, v1_in, v1_out, v2_in, v2_out, R_out])
    assert np.all(np.diff(bounds, axis=1) > 0.05)

    def stretch_sym(n):
        u = np.linspace(0, 1, n + 1)
        return 0.65 * u + 0.35 * (0.5 - 0.5 * np.cos(np.pi * u))

    def stretch_outer_bl(n):
        # Clusters strongly toward outer wall (u -> 1) so exit lip has ~12 um radial cells
        u = np.linspace(0, 1, n + 1)
        beta_bl = 2.45
        s_wall = np.tanh(beta_bl * u) / np.tanh(beta_bl)
        return 0.07 * u + 0.93 * s_wall

    nb = [max(3, int(round(3.0 / h))),
          max(7, int(round(7.0 / h))),
          max(2, int(round(1.6 / h))),
          max(8, int(round(8.0 / h))),
          max(2, int(round(1.6 / h))),
          max(26, int(round(16.0 / h)))]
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
    edges_arr = np.sort(np.vstack([tri[:, [a, b]] for a, b in [(0, 1), (1, 2), (2, 0)]]), axis=1)
    edges_arr, count = np.unique(edges_arr, axis=0, return_counts=True)
    bd = edges_arr[count == 1]
    x0, r0 = pos.T
    wall = np.unique(bd[(r0[bd].max(1) > 0) & (x0[bd].max(1) > x0.min()) & (x0[bd].min(1) < x0.max())])
    fixed = np.zeros((len(pos), 4), bool)
    fixed[wall, :3] = True
    fixed[r0 == 0, 1:3] = True
    fixed[x0 == x0.min(), :3] = True
    return pos, tri, fixed


def resistance_swirl(x_mm, r_m, foam_k=1e-7, cut_len=45.0, spokes=True, wall_gap_mm=0.0):
    """Anisotropic Brinkman-Darcy-Forchheimer drag for (u_x, u_r, u_theta)."""
    d_cut = cut_len - 45.0
    x_straw_in = -46.2 - d_cut
    x_foam_in = -65.2 - d_cut

    linear = np.zeros((len(x_mm), 3))
    beta = np.zeros((len(x_mm), 3))

    if spokes:
        zone = (x_mm > x_foam_in - 31.34) & (x_mm < x_foam_in)
        s = np.maximum(0.001, np.pi * r_m[zone] / 2 - 0.001)
        phi_s = np.clip(s / (s + 0.001), 0.4, 0.99)
        lin_sp = 12 * NU / (phi_s * s * s)
        bet_sp = 0.25 / (0.03134 * phi_s**2)
        linear[zone, :2] += lin_sp[:, None]
        beta[zone, :2] += bet_sp[:, None]
        # 4 radial flat-plate spokes strongly baffle azimuthal swirl u_theta
        linear[zone, 2] += 3.0 * lin_sp
        beta[zone, 2] += 4.0 / np.maximum(0.003, np.pi * r_m[zone])

    pad = (x_mm > x_foam_in) & (x_mm < x_straw_in)
    if foam_k > 0:
        linear[pad] = NU / foam_k
        beta[pad] = 0.12 / np.sqrt(foam_k)

    bundle = (x_mm > x_straw_in) & (x_mm < -1.2)
    d, phi, length = 0.00336, 0.59, cut_len * 0.001
    r_gap = 0.030 - wall_gap_mm * 0.001
    core_bundle = bundle & (r_m <= r_gap)
    linear[core_bundle, 0] = 32 * NU / (phi * d * d)
    linear[core_bundle, 1] = 10000.0
    # Impermeable circular straw walls arrest macro-azimuthal cross-flow within ~1-2 straw IDs
    linear[core_bundle, 2] = 64 * NU / (phi * d * d) + 250.0
    beta[core_bundle, 0] = 1.0 / (2 * length * phi**2)
    beta[core_bundle, 1:] = 200.0

    if wall_gap_mm > 0:
        gap_zone = bundle & (r_m > r_gap)
        dg = max(0.5e-3, wall_gap_mm * 0.001)
        phi_g = 0.82  # open peripheral crescent cusp ring between outer straws & sleeve bore
        linear[gap_zone, 0] = 12 * NU / (phi_g * dg * dg)
        linear[gap_zone, 1] = 800.0
        # Azimuthal swirl can snake around the unbaffled outer crescent perimeter gap!
        linear[gap_zone, 2] = 12 * NU / (phi_g * dg * dg)
        beta[gap_zone, 0] = 1.0 / (2 * length * phi_g**2)
        beta[gap_zone, 1] = 40.0
        beta[gap_zone, 2] = 4.0 / length

    screen = (x_mm > -1.2) & (x_mm < 0.0)
    beta[screen, :] = 2.0 / (2 * 0.0012)
    return linear, beta


def solve_swirl(h=0.56, lpm=6.0, swirl_in=0.0, foam_k=1e-7, cut_len=45.0,
                land_h=1.6, spokes=True, wall_gap_mm=0.0, mixing=1.2e-5,
                inlet_profile='turb', slip_contraction=False, out_npz=None):
    pos, tri, fixed = mesh_bl(h=h, land_h=land_h, cut_len=cut_len, slip_contraction=slip_contraction)
    p = pos[tri]
    z, r = p.mean(axis=1).T
    cross = ((p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1])
             - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0]))
    assert np.all(cross > 0)
    volume = cross * r / 2
    edge = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)
    grad = edge[:, :, [1, 0]] * [1, -1] / cross[:, None, None]
    g2 = (grad**2).sum((1, 2))

    if slip_contraction:
        drag = np.zeros((len(tri), 3))
        beta = np.zeros((len(tri), 3))
    else:
        drag, beta = resistance_swirl(z * 1000, r, foam_k=foam_k, cut_len=cut_len,
                                      spokes=spokes, wall_gap_mm=wall_gap_mm)

    inlet = np.isclose(pos[:, 0], pos[:, 0].min(), atol=1e-9)
    outlet = np.isclose(pos[:, 0], pos[:, 0].max(), atol=1e-9)
    q = lpm / 60000.0
    U = np.zeros((len(pos), 4), dtype=float)
    ri = pos[inlet, 1]
    order_in = np.argsort(ri)
    ri_sorted = ri[order_in]
    eta = ri / ri.max()
    if slip_contraction:
        uin = np.ones_like(eta)
    elif inlet_profile == 'parab':
        uin = 1.0 - eta**2
    elif inlet_profile == 'turb':
        uin = np.maximum(0.0, 1.0 - eta)**(1.0 / 6.0)
    else:
        uin = 1.0 - eta**8

    scale_u = q / integrate(ri_sorted, uin[order_in])
    U[inlet, 0] = uin * scale_u
    u_mean_in = q / (np.pi * ri.max()**2)
    if slip_contraction:
        # Smooth Rankine-like interior swirl vanishing at r=0 for clean slip test
        U[inlet, 2] = swirl_in * u_mean_in * (eta * (1.5 - 0.5 * eta**2))
    else:
        # Realistic pipe swirl profile: solid-body core tapering to zero at pipe wall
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

    d_cut = cut_len - 45.0
    start = (-65.2 - d_cut) if foam_k > 0 else (-46.2 - d_cut)
    eddy = mixing * (lpm / 6.0) * np.clip((start - z * 1000 + 2.0) / 6.0, 0.0, 1.0)
    if slip_contraction:
        eddy[:] = 0.0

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
        nu_sw = np.full_like(nu, 1e-9) if slip_contraction else nu
        uv = U[tri]
        mean = uv.mean(axis=1)
        vel = mean[:, :3]          # (u_x, u_r, u_theta)
        vel_mer = mean[:, :2]      # (u_x, u_r)
        du = uv.transpose(0, 2, 1) @ grad  # shape (T, 4, 2): d(u_x,u_r,u_th,p)/d(x,r)
        speed = np.maximum(1e-10, np.linalg.norm(vel, axis=1))
        adv = np.einsum('tib,tb->ti', grad, vel_mer)  # shape (T, 3)

        damping = drag + beta * speed[:, None]
        damping[:, 1] += nu / r**2
        if not slip_contraction:
            damping[:, 2] += nu_sw / r**2

        nu_vec = np.column_stack([nu, nu, nu_sw])
        tau = 1.0 / np.sqrt((2.0 * adv**2).sum(1)[:, None] + (2.0 * (nu_vec * g2[:, None]))**2 + damping**2)
        bulk = 1.15 / (g2 * tau[:, :2].max(1))

        # Momentum residuals for a = 0 (axial), 1 (radial), 2 (azimuthal)
        mom = np.einsum('tab,tb->ta', du[:, :3], vel_mer) + damping * vel
        mom[:, 1] -= vel[:, 2]**2 / r              # centrifugal acceleration -u_theta^2 / r
        mom[:, 2] += vel[:, 1] * vel[:, 2] / r     # angular-momentum spin-up +u_r * u_theta / r

        strong = mom.copy()
        strong[:, :2] += du[:, 3]
        strong -= nu_vec * du[:, :3, 1] / r[:, None]

        cont = du[:, 0, 0] + du[:, 1, 1] + vel[:, 1] / r
        R = np.zeros_like(uv)
        J = np.zeros((len(tri), 3, 4, 3, 4))
        pspg = 0.12
        R[:, :, 3] = N * cont[:, None] + pspg * np.einsum('tia,ta->ti', grad, tau[:, :2] * strong[:, :2])

        # Meridian momentum & continuity coupling (a = 0, 1)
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
            # Coupling from u_theta (b = 2) into meridian momentum (centrifugal + Forchheimer speed)
            dm_th = N * (beta[:, a] * vel[:, a] * vel[:, 2] / speed)[:, None]
            if a == 1:
                dm_th = dm_th - N * (2.0 * vel[:, 2] / r)[:, None]
            J[:, :, a, :, 2] += N * dm_th[:, None, :] + W[:, :, None] * dm_th[:, None, :]
            J[:, :, 3, :, 2] += G[:, :, None] * dm_th[:, None, :]

        # Azimuthal swirl momentum (a = 2)
        W2 = tau[:, 2, None] * adv
        R[:, :, 2] = (N * mom[:, 2, None] + nu_sw[:, None] * np.einsum('tib,tb->ti', grad, du[:, 2])
                      + W2 * strong[:, 2, None])
        J[:, :, 2, :, 2] += nu_sw[:, None, None] * stiffness
        dm22 = adv + N * (damping[:, 2] + vel[:, 1] / r + beta[:, 2] * vel[:, 2]**2 / speed)[:, None]
        ds22 = dm22 - nu_sw[:, None] * grad[:, :, 1] / r[:, None]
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

    mults = [15, 5, 2, 1]
    change = 0.0
    for viscosity in mults:
        for step in range(28):
            values, rhs = assemble(viscosity)
            stepvec = linear_solve(values, rhs)
            change = float(np.max(abs(stepvec)))
            if change > 1e4:
                raise RuntimeError(f'Divergence (change={change})')
            relax = 0.65 if step < 3 else 1.0
            U[~fixed] += relax * stepvec
            if change < (1e-6 if viscosity == 1 else 1e-3):
                break
        if not np.all(np.isfinite(U)) or (change > 1e-5 and viscosity == 1):
            raise RuntimeError(f'No steady solution (change={change})')

    ro = pos[outlet, 1]
    ord_o = np.argsort(ro)
    ro_s = ro[ord_o]
    ux_o = U[outlet, 0][ord_o]
    uth_o = U[outlet, 2][ord_o]
    po_s = U[outlet, 3][ord_o]

    ux_i = U[inlet, 0][order_in]
    uth_i = U[inlet, 2][order_in]
    pi_s = U[inlet, 3][order_in]

    qo = integrate(ro_s, ux_o)
    mass_err = abs(qo / q - 1.0)
    assert mass_err < 1e-10, f'Mass balance violation: {mass_err}'

    dp_pa = RHO * (integrate(ri_sorted, pi_s) / (np.pi * ri_sorted[-1]**2)
                   - integrate(ro_s, po_s) / (np.pi * ro_s[-1]**2))

    # Boundary-layer integral thicknesses at the 8 mm exit plane:
    # Axisymmetric definitions: 2*pi * int_0^R (1 - u/U_core) r dr = 2*pi * R * delta_star
    R_exit = ro_s[-1]
    u_core = float(ux_o[0])
    u_mean_out = float(qo / (np.pi * R_exit**2))
    delta_star_mm = 1000.0 * integrate(ro_s, np.clip(1.0 - ux_o / u_core, 0.0, 1.0)) / (2.0 * np.pi * R_exit)
    theta_mm = 1000.0 * integrate(ro_s, (ux_o / u_core) * np.clip(1.0 - ux_o / u_core, 0.0, 1.0)) / (2.0 * np.pi * R_exit)
    shape_H = delta_star_mm / max(1e-9, theta_mm)
    dr_wall_um = 1e6 * float(ro_s[-1] - ro_s[-2])
    tau_wall_pa = RHO * NU * float(ux_o[-2] - ux_o[-1]) / max(1e-9, float(ro_s[-1] - ro_s[-2]))

    # Angular momentum flux L_dot = rho * int (r * u_theta * u_x) 2*pi*r dr
    L_in = integrate(ri_sorted, ri_sorted * uth_i * ux_i)
    L_out = integrate(ro_s, ro_s * uth_o * ux_o)
    ang_mom_ratio = float(L_out / L_in) if abs(L_in) > 1e-18 else 0.0
    swirl_exit_max_pct = 100.0 * float(np.max(np.abs(uth_o)) / u_mean_out)

    # Passage flow splits at x = x_foam_in - 1.5 mm
    d_cut = cut_len - 45.0
    x_probe = (-66.7 - d_cut) * 0.001
    if not slip_contraction:
        xs = pos[:, 0]
        at_p = np.isclose(xs, xs[np.argmin(np.abs(xs - x_probe))], atol=1e-9)
        rr_p = pos[at_p, 1]
        uu_p = U[at_p, 0]
        op = np.argsort(rr_p)
        rr_p, uu_p = rr_p[op], uu_p[op]
        qs = [integrate(rr_p[(rr_p >= a) & (rr_p <= b)], uu_p[(rr_p >= a) & (rr_p <= b)])
              for a, b in [(0.0035, 0.0102), (0.0112, 0.0193), (0.0202, 0.0301)]]
        qt = sum(qs)
        q_splits = tuple(round(100.0 * qi / qt, 2) for qi in qs)
    else:
        q_splits = (0.0, 0.0, 0.0)

    if out_npz is not None:
        np.savez_compressed(out_npz, pos=pos, tri=tri, U=U, lpm=lpm, swirl_in=swirl_in,
                            foam_k=foam_k, cut_len=cut_len, land_h=land_h, wall_gap_mm=wall_gap_mm)

    return dict(
        elements=len(tri),
        lpm=lpm,
        swirl_in=swirl_in,
        foam_k=foam_k,
        cut_len_mm=cut_len,
        land_h_mm=land_h,
        wall_gap_mm=wall_gap_mm,
        dp_Pa=round(float(dp_pa), 2),
        dr_wall_um=round(dr_wall_um, 2),
        u_mean_exit_m_s=round(u_mean_out, 4),
        u_core_exit_m_s=round(u_core, 4),
        delta_star_um=round(delta_star_mm * 1000.0, 2),
        theta_um=round(theta_mm * 1000.0, 2),
        shape_H=round(shape_H, 3),
        tau_wall_Pa=round(tau_wall_pa, 2),
        swirl_exit_max_pct=round(swirl_exit_max_pct, 4),
        ang_mom_retention_pct=round(100.0 * ang_mom_ratio, 4),
        Q1_pct=q_splits[0],
        Q2_pct=q_splits[1],
        Q3_pct=q_splits[2],
    )


def hose_dp_pa(lpm, length_m=1.5, id_m=0.015875):
    """Darcy-Weisbach + bucket exit/coupling minor losses for a 5/8-inch garden hose."""
    if lpm <= 1e-6:
        return 0.0
    q = lpm / 60000.0
    area = np.pi * (0.5 * id_m)**2
    u = q / area
    re = u * id_m / NU
    if re < 2100:
        f = 64.0 / max(1.0, re)
    else:
        # Blasius / Haaland smooth PVC/rubber garden hose (roughness ~ 0.015 mm)
        eps_d = 1.5e-5 / id_m
        f = (-1.8 * np.log10((eps_d / 3.7)**1.11 + 6.9 / re))**-2
    k_minor = 0.5 + 0.35  # sharp bucket tank outlet (0.5) + hose coupling washer transition (0.35)
    return 0.5 * RHO * u**2 * (f * length_m / id_m + k_minor)


def _solve_case_worker(job):
    tag, kw = job
    r = solve_swirl(**kw)
    r['case'] = tag
    return r


def run_campaign(out_dir: Path):
    from concurrent.futures import ProcessPoolExecutor
    out_dir.mkdir(parents=True, exist_ok=True)
    print('=== 1. Verification: Angular-Momentum Conservation in Slip 56:1 Contraction ===', flush=True)
    slip_res = solve_swirl(h=0.85, lpm=6.0, swirl_in=0.15, slip_contraction=True)
    print(f"Slip contraction r*u_theta flux retention: {slip_res['ang_mom_retention_pct']:.3f}% "
          f"(exit max u_theta/U = {slip_res['swirl_exit_max_pct']:.2f}%)", flush=True)
    assert abs(slip_res['ang_mom_retention_pct'] - 100.0) < 1.5, 'Angular momentum conservation check failed!'

    print('=== 2. Verification: Zero-Swirl Baseline Agreement with flow.py ===', flush=True)
    base_res = solve_swirl(h=0.78, lpm=6.0, swirl_in=0.0, foam_k=1e-7, cut_len=45.0,
                           land_h=1.6, spokes=True, wall_gap_mm=0.0,
                           out_npz=out_dir / 'swirl_base.npz')
    print(f"Zero-swirl BL-graded: dp={base_res['dp_Pa']} Pa (ref 2397.5 Pa), "
          f"splits={base_res['Q1_pct']}/{base_res['Q2_pct']}/{base_res['Q3_pct']}%, "
          f"dr_wall={base_res['dr_wall_um']} um, delta*={base_res['delta_star_um']} um, H={base_res['shape_H']}",
          flush=True)
    assert abs(base_res['dp_Pa'] - 2397.48) / 2397.48 < 0.015, f"Baseline dp mismatch: {base_res['dp_Pa']}"
    base_res['case'] = 'baseline_bl_graded'
    rows = [base_res]

    print('=== 3. Swirl Spin-Up, Straw Length & Outer Wall-Gap Bypass Sweep (4 workers) ===', flush=True)
    cases = [
        # (lpm, swirl_in, foam_k, cut_len, land_h, wall_gap_mm, tag)
        (6.0, 0.15, 1e-7, 45.0, 1.6, 0.0, 'swirl015_packed_45mm'),
        (6.0, 0.25, 1e-7, 45.0, 1.6, 0.0, 'swirl025_packed_45mm'),
        (6.0, 0.15, 1e-7, 45.0, 1.6, 1.8, 'swirl015_wallgap1p8_45mm'),
        (6.0, 0.25, 1e-7, 45.0, 1.6, 1.8, 'swirl025_wallgap1p8_45mm'),
        (6.0, 0.25, 0.0,  45.0, 1.6, 1.8, 'swirl025_nofoam_wallgap1p8'),
        (6.0, 0.25, 1e-7, 35.0, 1.6, 1.8, 'swirl025_wallgap1p8_35mm'),
        (6.0, 0.25, 1e-7, 55.0, 1.6, 1.8, 'swirl025_wallgap1p8_55mm'),
        (8.0, 0.25, 1e-7, 45.0, 1.6, 1.8, 'swirl025_wallgap1p8_8lpm'),
        (6.0, 0.0,  1e-7, 45.0, 0.8, 0.0, 'land_0p8mm'),
        (6.0, 0.0,  1e-7, 45.0, 0.4, 0.0, 'land_0p4mm'),
        (6.0, 0.0,  1e-7, 45.0, 0.0, 0.0, 'land_0p0mm'),
    ]
    jobs = []
    for lpm, sw, fk, cl, lh, wg, tag in cases:
        save_p = (out_dir / 'swirl_gap.npz') if tag == 'swirl025_nofoam_wallgap1p8' else None
        jobs.append((tag, dict(h=0.78, lpm=lpm, swirl_in=sw, foam_k=fk, cut_len=cl,
                               land_h=lh, spokes=True, wall_gap_mm=wg, out_npz=save_p)))

    with ProcessPoolExecutor(max_workers=4) as ex:
        for r in ex.map(_solve_case_worker, jobs):
            rows.append(r)
            print(f"  {r['case']:28s} -> dp={r['dp_Pa']:7.1f} Pa | delta*={r['delta_star_um']:5.1f} um | "
                  f"H={r['shape_H']:.2f} | exit_swirl={r['swirl_exit_max_pct']:.3f}%", flush=True)

    cols = ['case'] + [k for k in base_res.keys() if k != 'case']
    with (out_dir / 'swirl_bl_results.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    print('=== 4. Foam Permeability & Gravity-Bucket Operating Curve Sweep (4 workers) ===', flush=True)
    q_grid = [2.0, 4.0, 6.0, 8.0]
    k_grid = [1e-8, 3e-8, 1e-7, 3e-7]
    qk_jobs = [(f'{fk}_{q_lpm}', dict(h=0.88, lpm=q_lpm, swirl_in=0.0, foam_k=fk))
               for fk in k_grid for q_lpm in q_grid]
    with ProcessPoolExecutor(max_workers=4) as ex:
        qk_out = list(ex.map(_solve_case_worker, qk_jobs))
    dp_table = {}
    idx_q = 0
    for fk in k_grid:
        dps = [qk_out[idx_q + j]['dp_Pa'] for j in range(len(q_grid))]
        idx_q += len(q_grid)
        dp_table[fk] = np.array(dps)
        print(f"  Foam K={fk:.0e} m^2 -> nozzle dp at 2/4/6/8 L/min = "
              f"{'/'.join(f'{v:.0f}' for v in dps)} Pa", flush=True)

    bucket_rows = []
    q_dense = np.linspace(0.2, 15.0, 1500)
    a_exit = np.pi * 0.004**2
    for fk in k_grid:
        A_mat = np.column_stack([q_grid, np.square(q_grid)])
        c1, c2 = np.linalg.lstsq(A_mat, dp_table[fk], rcond=None)[0]
        dp_noz_dense = c1 * q_dense + c2 * q_dense**2
        for hose_len in (1.5, 3.0):
            dp_tot = dp_noz_dense + np.array([hose_dp_pa(qv, length_m=hose_len) for qv in q_dense])
            heads_m = [0.25, 0.40, 0.50, 0.75, 1.00, 1.20]
            for h_m in heads_m:
                avail_pa = RHO * 9.81 * h_m
                q_eq = float(np.interp(avail_pa, dp_tot, q_dense))
                u_eq = (q_eq / 60000.0) / a_exit
                re_eq = u_eq * 0.008 / NU
                range_cm = 100.0 * u_eq**2 / 9.81
                dp_noz_eq = float(c1 * q_eq + c2 * q_eq**2)
                bucket_rows.append(dict(
                    foam_K_m2=f'{fk:.0e}',
                    hose_len_m=hose_len,
                    bucket_head_m=h_m,
                    flow_L_min=round(q_eq, 3),
                    sec_per_liter=round(60.0 / q_eq, 1),
                    exit_speed_m_s=round(u_eq, 3),
                    Re_exit=round(re_eq),
                    nozzle_dp_Pa=round(dp_noz_eq, 1),
                    hose_dp_Pa=round(avail_pa - dp_noz_eq, 1),
                    ideal_45deg_range_cm=round(range_cm, 1),
                ))

    with (out_dir / 'bucket_head_results.csv').open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(bucket_rows[0].keys()))
        w.writeheader()
        w.writerows(bucket_rows)
    print(f"Saved {out_dir / 'swirl_bl_results.csv'} and {out_dir / 'bucket_head_results.csv'}", flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out-dir', type=Path, default=Path(__file__).resolve().parent)
    args = ap.parse_args()
    run_campaign(args.out_dir)
