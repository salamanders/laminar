"""Small-disturbance 3-D incompressible flow in one straight printed duct.

Lengths in flat widths, speeds in mean duct speeds. Uniform axial spacing,
staggered Cartesian cross-section. NumPy only for the solver. See duct3d.md.
"""
import numpy as np


def coordinates(mask, h):
    y, x = np.nonzero(mask)
    return h * (x - (mask.shape[1]-1)/2), h * (y - (mask.shape[0]-1)/2)


def laplace(mask, h, axis=None):
    """Positive wall Laplacian, zero on a normal face or halfway to a ghost."""
    n = mask.sum()
    index = np.full(mask.shape, -1, int)
    index[mask] = np.arange(n)
    a = np.zeros((n, n))
    for direction in (0, 1):
        for sign in (-1, 1):
            other = np.roll(index, sign, direction)[mask]
            valid = other >= 0
            a[np.arange(n), np.arange(n)] += np.where(valid | (direction == axis), 1., 2.)
            a[valid, other[valid]] = -1
    return a / h**2


class Duct:
    def __init__(self, n, shape='hex'):
        h = 1/n
        axis = (np.arange(n+2) - (n+1)/2)*h
        pad = int(np.ceil(n*.1)) + 2
        x, y = np.meshgrid(axis, (np.arange(n+2*pad)-(n+2*pad-1)/2)*h)
        mask = abs(x) < .5
        if shape == 'hex':
            mask &= abs(x) + np.sqrt(3)*abs(y) < 1
        elif shape == 'circle':
            mask &= x*x + y*y < .25
        elif shape == 'square':
            mask &= abs(y) < .5
        else:
            raise ValueError(shape)
        self.mask = mask
        self.n = n
        self.xy = np.array(coordinates(mask, h))
        self.count = m = mask.sum()
        self.lap = laplace(mask, h)
        poiseuille = np.linalg.solve(self.lap, np.ones(m))
        self.f_re = 2/poiseuille.mean()
        self.base = poiseuille / poiseuille.mean()
        # Each free face spans exactly two wet cells. Closed faces are zero.
        cells = np.full(mask.shape, -1, int)
        cells[mask] = np.arange(m)
        self.faces = []
        for axis in (1, 0):
            neighbour = np.roll(cells, -1, axis)
            wet = mask & (neighbour >= 0)
            l, r = cells[wet], neighbour[wet]
            div = np.zeros((m, len(l)))
            div[l, np.arange(len(l))] = 1/h
            div[r, np.arange(len(l))] = -1/h
            avg = np.abs(div.T)*h/2
            self.faces.append((laplace(wet, h, axis), div, avg))

    def inlets(self):
        # Modes are independent unit-RMS perturbations; the equations are linear.
        x, y = self.xy
        zero = x*0
        u = self.base
        patterns = [(u, zero, zero), (zero, u, zero), (-u*y, u*x, zero),
                    (u*x, -u*y, zero), (zero, zero, u*x)]
        t = np.vstack([avg.dot(np.array([p[i] for p in patterns]).T)
                       for i, (_, _, avg) in enumerate(self.faces)])
        w = np.array([p[2] for p in patterns]).T
        vel = np.vstack([t, w])
        return vel / np.sqrt((vel*vel).sum(0) / self.count)

    def blocks(self, re, dz, plug=False):
        """A q[k-1] + B q[k] + C q[k+1] = 0 for q=(u,v,w,p).

        u,v,p at z=(k+1/2)dz; axial w on the outgoing face z=(k+1)dz.
        Linearize advection about the exact discrete Poiseuille profile.
        """
        m = self.count
        nt = sum(len(f[0]) for f in self.faces)
        nv = nt + m
        w, p = slice(nt, nv), slice(nv, nv+m)
        size = nv+m
        a, b, c = (np.zeros((size, size)) for _ in range(3))
        base = np.ones(m) if plug else self.base
        offset = 0
        for lap, div, avg in self.faces:
            end = offset + len(lap)
            f = slice(offset, end)
            b[f, f] = lap/re
            b[p, f] = div
            b[f, p] = -div.T
            # Linear lift: u*dU/dx + v*dU/dy averaged to the outgoing z face.
            shear = avg.T * (-div.T.dot(base))[None, :]
            b[w, f] = c[w, f] = shear/2
            offset = end
        b[w, w] = self.lap/re
        speed = np.concatenate([avg.dot(base) for _, _, avg in self.faces] + [base])
        ix = np.arange(nv)
        diff = 1/(re*dz**2)
        a[ix, ix] = -diff-speed/dz
        b[ix, ix] += 2*diff+speed/dz
        c[ix, ix] = -diff
        a[p, w] = -np.eye(m)/dz
        b[p, w] = np.eye(m)/dz
        b[w, p] = -np.eye(m)/dz
        c[w, p] = np.eye(m)/dz
        # Prescribed inlet normal speed and transverse velocity at the boundary
        # half a step before the first pressure plane (linear ghost extension).
        inlet = self.inlets()
        first = b.copy()
        first[:, :nt] -= a[:, :nt]
        inlet[:nt] *= 2
        rhs = -a[:, :nv].dot(inlet)
        # Far outlet: continue velocity, set downstream ghost pressure to zero.
        last = b.copy()
        last[:, :nv] += c[:, :nv]
        return a, b, c, first, last, rhs


def reduction(a, b, c, first, last, rhs, levels):
    """Eliminate odd planes at once, reusing identical blocks along the duct."""
    d = len(b)
    history = []
    for _ in range(levels):
        transfer = np.linalg.solve(b, -np.hstack([a, c]))
        left, right = transfer[:, :d], transfer[:, d:]
        history.append((left, right))
        al, ar, cl, cr = a.dot(left), a.dot(right), c.dot(left), c.dot(right)
        first, last = first+cl, last+ar
        a, b, c = al, b+ar+cl, cr
    both = np.linalg.solve(np.block([[first, c], [a, last]]),
                           np.vstack([rhs, np.zeros_like(rhs)]))
    q = both.reshape(2, d, -1)
    for left, right in reversed(history):
        out = np.empty((2*len(q)-1, d, rhs.shape[1]))
        out[::2] = q
        j = q.shape[-1]
        x = q.transpose(1, 0, 2).reshape(d, -1)
        odd = left.dot(x[:, :-j]) + right.dot(x[:, j:])
        out[1::2] = odd.reshape(d, -1, j).transpose(1, 0, 2)
        q = out
    return q


MODES = ('tilt_x', 'tilt_y', 'spin', 'strain', 'axial_skew')


def solve(duct, re, levels=8, length=16., plug=False):
    dz = length/(2**levels+1)
    a, b, c, first, last, rhs = duct.blocks(re, dz, plug)
    q = reduction(a, b, c, first, last, rhs, levels)
    m = duct.count
    # Evaluate the original system, not just the final two reduced rows.
    x = q.transpose(1, 0, 2).reshape(len(b), -1)
    k = rhs.shape[1]
    residual = a.dot(x[:, :-2*k]) + b.dot(x[:, k:-k]) + c.dot(x[:, 2*k:])
    err = max(np.max(abs(residual)), np.max(abs(first.dot(q[0]) + c.dot(q[1]) - rhs)),
              np.max(abs(last.dot(q[-1]) + a.dot(q[-2]))))
    if not np.isfinite(q).all():
        raise ArithmeticError("Nonfinite solution")
    w = q[:, -2*m:-m, :]
    flux = abs(w.mean(axis=1)).max()
    if not (err < 1e-7 and flux < 1e-8):
        raise ArithmeticError((err, flux))
    t = q[:, :-2*m, :]
    z = (np.arange(len(q)) + .5)*dz
    trms = np.sqrt((t*t).sum(1) / m)
    wrms = np.sqrt((w*w).sum(1) / m)
    return z, trms, wrms, err, flux
