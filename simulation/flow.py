"""Body-fitted axisymmetric Navier-Stokes solver for the S-curve laminar.scad jet.

All solver variables are SI; x is axial (zero at the nozzle spigot nose), r is radial.
Three nodal unknowns: axial and radial superficial velocities, pressure/rho.
"""
import argparse
from pathlib import Path
import numpy as np

RHO = 998.2
NU = 1.004e-6


def guide_f(t):
    t = np.asarray(t, dtype=float)
    def low(x):
        u = 5 * x
        return np.where(x >= 0.2, 1.25 * (x - 0.1), 0.25 * u**3 * (1 - u / 2))
    return np.where(t > 0.5, 1 - low(1 - t), low(t))


def guide_df(t):
    t = np.asarray(t, dtype=float)
    u = np.minimum(1, np.minimum(5 * t, 5 * (1 - t)))
    return 1.25 * u * u * (3 - 2 * u)


def mesh(h, pipe=False):
    """Body-fitted mesh matching laminar.scad's 36 mm C2 S-curve base + annular distributor."""
    if pipe:  # straight 18 mm bore benchmark for Hagen-Poiseuille verification
        x = np.linspace(-111.9, -86.9, int(25 / h) + 1)
        ref = np.linspace(0, 9, int(9 / h) + 1)
        r = np.tile(ref, (len(x), 1))
        X = np.broadcast_to(x[:, None], r.shape)
        ids = np.arange(r.size).reshape(r.shape)
        i = ids[:-1, :-1].ravel()
        n = r.shape[1]
        tri = np.vstack((np.c_[i, i + n, i + n + 1], np.c_[i, i + n + 1, i + 1]))
        pos = np.column_stack((X.ravel(), r.ravel())) * 0.001
        x0, r0 = pos.T
        fixed = np.zeros((len(pos), 3), bool)
        fixed[r0 == r0.max(), :2] = True
        fixed[r0 == 0, 1] = True
        fixed[x0 == x0.min(), :2] = True
        return pos, tri, fixed

    def axis(edges, steps):
        parts = [np.linspace(a, b, max(2, int(np.ceil((b - a) / (s * h)))), endpoint=False)
                 for (a, b), s in zip(zip(edges, edges[1:]), steps)]
        return np.r_[np.concatenate(parts), edges[-1]]

    x_z0, L_exp = -69.9, 36.0
    x_neck = x_z0 - L_exp          # -105.9 mm
    x_land = x_neck - 0.8          # -106.7 mm
    x_vtip = x_land - 1.1          # -107.8 mm
    x_htip = x_land - 1.5          # -108.2 mm
    x_inlet = x_neck - 6.0         # -111.9 mm
    ris, exits = (3.15, 6.10), (10.70, 19.75)

    x = axis([x_inlet, x_htip, x_vtip, x_land, x_neck, x_neck + 11.0, x_neck + 25.0, x_z0, -65.2,
              -62.0, -46.2, -1.2, 0.0, 12.0, 36.0, 55.0, 68.0, 74.0, 75.6],
             [.55, .24, .24, .28, .52, .58, .52, .40, .38,
              1.0, 2.5, .46, 1.0, 1.0, .8, .45, .22, .18])

    z = -65.2 - x
    z_neck, z_land = -65.2 - x_neck, -65.2 - x_land
    t_vane = np.clip((z_neck - z) / L_exp, 0.0, 1.0)
    f, df = guide_f(t_vane), guide_df(t_vane)

    # Outer wall: 9 mm neck -> 36 mm C2 S-curve -> 30 mm chamber -> 62 mm quintic nozzle -> 4 mm lip.
    R_out = np.where(x < x_neck, 9.0, np.where(x < -65.2, 9.0 + (30.0 - 9.0) * f, 30.0))
    t_noz = np.clip((x - 12.0) / 62.0, 0.0, 1.0)
    R_out = np.where(x > -65.2, 30.0 - 26.0 * t_noz**3 * (10 - 15 * t_noz + 6 * t_noz**2), R_out)

    # Control curves [0, hub, v1_in, v1_out, v2_in, v2_out, R_out].
    s_hub = np.clip((z - z_land) / 1.5, 0.0, 1.0)
    r_hub = np.where(z > z_land, np.sqrt(0.20**2 + (0.80**2 - 0.20**2) * (1.0 - s_hub**2)),
                     0.80 + (3.60 - 0.80) * f)
    r_hub = np.where(x > -65.2, 3.60 * R_out / 30.0, r_hub)

    s_vane = np.clip((z - z_land) / 1.1, 0.0, 1.0)
    w_cap = np.sqrt(0.28**2 + (0.95**2 - 0.28**2) * (1.0 - s_vane**2))

    def vane(ri, ro):
        rc = np.where(x > -65.2, ro * R_out / 30.0, ri + (ro - ri) * f)
        slope = (ro - ri) * df / L_exp
        w_body = (0.95 + (1.10 - 0.95) * f) * np.sqrt(1.0 + slope**2)
        w = np.where(z > z_land, w_cap, np.where(x > -65.2, 1.10 * R_out / 30.0, w_body))
        return rc - w / 2, rc + w / 2

    v1_in, v1_out = vane(ris[0], exits[0])
    v2_in, v2_out = vane(ris[1], exits[1])
    bounds = np.column_stack([np.zeros_like(x), r_hub, v1_in, v1_out, v2_in, v2_out, R_out])
    assert np.all(np.diff(bounds, axis=1) > 0.05)

    def stretch(n):
        u = np.linspace(0, 1, n + 1)
        return 0.65 * u + 0.35 * (0.5 - 0.5 * np.cos(np.pi * u))

    nb = [max(3, int(round(3.0 / h))), max(7, int(round(7.0 / h))), max(2, int(round(1.6 / h))),
          max(8, int(round(8.0 / h))), max(2, int(round(1.6 / h))), max(9, int(round(9.5 / h)))]
    cols, band_id = [], []
    for k, nk in enumerate(nb):
        s = stretch(nk) if k in (1, 3, 5) else np.linspace(0, 1, nk + 1)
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
        ((xc[:, None] > x_htip) & (xc[:, None] < -65.2) & (band_id[None, :] == 0)) |
        ((xc[:, None] > x_vtip) & (xc[:, None] < -65.2) & ((band_id[None, :] == 2) | (band_id[None, :] == 4)))
    )
    i = cell[~solid]
    n = r.shape[1]
    tri = np.vstack((np.c_[i, i + n, i + n + 1], np.c_[i, i + n + 1, i + 1]))
    used, idx = np.unique(tri, return_inverse=True)
    tri = idx.reshape(tri.shape)
    pos = np.column_stack((X.ravel()[used], r.ravel()[used])) * 0.001
    edges = np.sort(np.vstack([tri[:, [a, b]] for a, b in [(0, 1), (1, 2), (2, 0)]]), axis=1)
    edges, count = np.unique(edges, axis=0, return_counts=True)
    bd = edges[count == 1]
    x0, r0 = pos.T
    wall = np.unique(bd[(r0[bd].max(1) > 0) & (x0[bd].max(1) > x0.min()) & (x0[bd].min(1) < x0.max())])
    fixed = np.zeros((len(pos), 3), bool)
    fixed[wall, :2] = True
    fixed[r0 == 0, 1] = True
    fixed[x0 == x0.min(), :2] = True
    return pos, tri, fixed


def integrate(r, f):
    """Exact 2*pi*r-weighted integral of a piecewise-linear nodal profile."""
    return np.pi / 3 * np.sum(np.diff(r) * ((2 * r[:-1] + r[1:]) * f[:-1] + (r[:-1] + 2 * r[1:]) * f[1:]))


def resistance(x, r, foam, straws, spokes=False):
    """Brinkman-Darcy-Forchheimer drag coefficients per unit mass (K [m^2], beta [1/m])."""
    linear = np.zeros((len(x), 2))
    beta = np.zeros(len(x))
    if spokes:
        zone = (x > -96.54) & (x < -65.2)
        s = np.maximum(0.001, np.pi * r[zone] / 2 - 0.001)
        phi_s = np.clip(s / (s + 0.001), 0.4, 0.99)
        linear[zone] += 12 * NU / (phi_s * s * s)[:, None]
        beta[zone] += 0.25 / (0.03134 * phi_s**2)
    pad = (x > -65.2) & (x < -46.2)
    if foam > 0:
        linear[pad] = NU / foam
        beta[pad] = 0.12 / np.sqrt(foam)
    if straws:
        bundle = (x > -46.2) & (x < -1.2)
        d, phi, length = 0.00336, 0.59, 0.045
        linear[bundle, 0] = 32 * NU / (phi * d * d)
        linear[bundle, 1] = 10000  # suppress cross-flow between parallel cocktail straws
        beta[bundle] = 1 / (2 * length * phi**2)
        screen = (x > -1.2) & (x < 0)
        beta[screen] = 2.0 / (2 * 0.0012)
    return linear, beta


def solve(h, lpm, foam, straws, out, mixing, spokes=False, inlet_profile='turb', pipe=False):
    pos, tri, fixed = mesh(h, pipe)
    p = pos[tri]
    z, r = p.mean(axis=1).T
    cross = (p[:, 1, 0] - p[:, 0, 0]) * (p[:, 2, 1] - p[:, 0, 1]) - (p[:, 1, 1] - p[:, 0, 1]) * (p[:, 2, 0] - p[:, 0, 0])
    assert np.all(cross > 0)
    volume = cross * r / 2
    edge = np.roll(p, -1, axis=1) - np.roll(p, 1, axis=1)
    grad = edge[:, :, [1, 0]] * [1, -1] / cross[:, None, None]
    g2 = (grad**2).sum((1, 2))
    drag, beta = resistance(z * 1000, r, 0 if pipe else foam, False if pipe else straws, False if pipe else spokes)
    inlet = pos[:, 0] == pos[:, 0].min()
    outlet = pos[:, 0] == pos[:, 0].max()
    q = lpm / 60000
    U = np.zeros_like(fixed, dtype=float)
    ri = pos[inlet, 1]
    eta = ri / ri[-1]
    if pipe or inlet_profile == 'parab':
        uin = 1 - eta**2
    elif inlet_profile == 'turb':
        uin = np.maximum(0.0, 1.0 - eta)**(1.0 / 6.0)
    else:
        uin = 1 - eta**8
    U[inlet, 0] = uin * q / integrate(ri, uin)

    eq = np.full(U.shape, -1, dtype=np.int32)
    n = (~fixed).sum()
    eq[~fixed] = np.arange(n)
    dofs = eq[tri].reshape(-1, 9)
    ii, jj = np.broadcast_arrays(dofs[:, :, None], dofs[:, None, :])
    valid = (ii >= 0) & (jj >= 0)
    row, col = ii[valid], jj[valid]
    free = dofs >= 0
    print(f'{len(pos)} nodes, {len(tri)} triangles, {n} unknowns', flush=True)

    N = 1 / 3
    div = grad.copy()
    div[:, :, 1] += N / r[:, None]
    stiffness = grad @ grad.transpose(0, 2, 1)
    start = -65.2 if foam else -46.2
    eddy = mixing * (lpm / 6) * np.clip((start - z * 1000 + 2) / 6, 0, 1)
    if pipe:
        eddy[:] = 0

    def assemble(multiplier):
        nu = multiplier * NU + eddy
        uv = U[tri]
        mean = uv.mean(axis=1)
        vel = mean[:, :2]
        du = uv.transpose(0, 2, 1) @ grad
        speed = np.maximum(1e-10, np.linalg.norm(vel, axis=1))
        adv = np.einsum('tib,tb->ti', grad, vel)
        damping = drag + (beta * speed)[:, None]
        damping[:, 1] += nu / r**2
        tau = 1 / np.sqrt((2 * adv**2).sum(1)[:, None] + (2 * (nu * g2)[:, None])**2 + damping**2)
        bulk = 1.15 / (g2 * tau.max(1))
        mom = np.einsum('tab,tb->ta', du[:, :2], vel) + damping * vel
        strong = mom + du[:, 2] - nu[:, None] * du[:, :2, 1] / r[:, None]
        cont = du[:, 0, 0] + du[:, 1, 1] + vel[:, 1] / r
        R = np.zeros_like(uv)
        J = np.zeros((len(tri), 3, 3, 3, 3))
        pspg = 0.12
        R[:, :, 2] = N * cont[:, None] + pspg * np.einsum('tia,ta->ti', grad, tau * strong)
        for a in range(2):
            W = tau[:, a, None] * adv
            G = pspg * tau[:, a, None] * grad[:, :, a]
            D = div[:, :, a]
            R[:, :, a] = (N * mom[:, a, None] + nu[:, None] * np.einsum('tib,tb->ti', grad, du[:, a])
                          + D * (bulk * cont - mean[:, 2])[:, None] + W * strong[:, a, None])
            J[:, :, a, :, 2] = -N * D[:, :, None] + W[:, :, None] * grad[:, None, :, a]
            J[:, :, 2, :, 2] += G[:, :, None] * grad[:, None, :, a]
            for b in range(2):
                dm = N * (du[:, a, b] + beta * vel[:, a] * vel[:, b] / speed)[:, None]
                ds = dm
                if a == b:
                    dm = dm + adv + N * damping[:, a, None]
                    ds = dm - nu[:, None] * grad[:, :, 1] / r[:, None]
                    J[:, :, a, :, b] += nu[:, None, None] * stiffness
                    J[:, :, 2, :, b] += N * div[:, None, :, b]
                J[:, :, a, :, b] += (N * dm[:, None, :] + W[:, :, None] * ds[:, None, :]
                                     + (N * tau[:, a] * strong[:, a])[:, None, None] * grad[:, :, b, None]
                                     + (bulk[:, None] * D)[:, :, None] * div[:, None, :, b])
                J[:, :, 2, :, b] += G[:, :, None] * ds[:, None, :]
        rhs = np.bincount(dofs[free], weights=(-R * volume[:, None, None]).reshape(-1, 9)[free], minlength=n)
        values = (J.reshape(-1, 9, 9) * volume[:, None, None])[valid]
        return values, rhs

    import os
    if 'FLOW_LIB' in os.environ:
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

    for viscosity in [15, 5, 2, 1]:
        for step in range(28):
            values, rhs = assemble(viscosity)
            stepvec = linear_solve(values, rhs)
            change = np.max(abs(stepvec))
            if change > 1e4:
                raise RuntimeError('Divergence')
            relax = 0.65 if step < 3 else 1.0
            U[~fixed] += relax * stepvec
            if change < (1e-6 if viscosity == 1 else 1e-3):
                break
        if not np.all(np.isfinite(U)) or (change > 1e-5 and viscosity == 1):
            raise RuntimeError('No steady solution')
    qo = integrate(pos[outlet, 1], U[outlet, 0])
    print(f'Outlet L/min: {qo * 60000:.6f}  mass error: {qo / q - 1:.2e}')
    if pipe:
        dp = (integrate(ri, U[inlet, 2]) - integrate(ri, U[outlet, 2])) / (np.pi * ri[-1]**2)
        analytic = 8 * NU * q * np.ptp(pos[:, 0]) / (np.pi * ri[-1]**4)
        error = np.max(abs(U[outlet, 0] - U[inlet, 0])) / U[inlet, 0].max()
        print(f'Pipe benchmark: pressure error {100 * (dp / analytic - 1):.3f}%  profile error {100 * error:.3f}%')
        assert abs(dp / analytic - 1) < 0.02 and error < 0.01
    np.savez_compressed(out, pipe=pipe, spokes=spokes, inlet_profile=inlet_profile, pos=pos, tri=tri, U=U,
                        lpm=lpm, h=h, foam=foam, straws=straws, mixing=mixing,
                        update=change, residual=np.max(abs(rhs)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('out', type=Path)
    parser.add_argument('--h', type=float, default=0.8, help='nominal mesh spacing in mm')
    parser.add_argument('--lpm', type=float, default=6.0)
    parser.add_argument('--mixing', type=float, default=1.2e-5, help='inlet eddy viscosity at 6 L/min, m²/s')
    parser.add_argument('--foam', type=float, default=1e-7, help='foam permeability in m², or 0 to remove foam')
    parser.add_argument('--no-straws', dest='straws', action='store_false', help='remove cocktail-straw resistance')
    parser.add_argument('--inlet-profile', choices=['turb', 'parab', 'flat8'], default='turb')
    parser.add_argument('--spokes', action='store_true', help='add distributed viscous drag for the 4 tall spokes')
    parser.add_argument('--pipe', action='store_true', help='run the straight-pipe Hagen-Poiseuille benchmark')
    solve(**vars(parser.parse_args()))
