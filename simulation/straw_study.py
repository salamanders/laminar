#!/usr/bin/env python3
"""Reduced, fixed-flow model of 163 straight ducts and their shared settling space.

Units throughout: mm, seconds, mm of water. Run with python3 -B, see straw_study.md.
No mesh generation or modification; the binary STL is read only for verification.
"""
import argparse
import csv
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import shapely as sh

HERE = Path(__file__).resolve().parent
R, NU, G = 24., 1., 9810.
SQ3 = math.sqrt(3.)


def ring(n, r, start=0.):
    a = np.arange(n) * (2*np.pi/n) + start
    return r * np.column_stack((np.cos(a), np.sin(a)))


@lru_cache(None)
def disk(r):
    return sh.Polygon(ring(128, r))


BORE = disk(R)
RIM = sh.Polygon(ring(4096, R)).difference(sh.Polygon(ring(4096, 22.)))


@dataclass(frozen=True)
class Layout:
    width: float = 3.
    trim: float = 23.48
    cutoff: float = 23.10
    tip_gain: float = 0.   # increase across flats over the last 2 mm
    web: float = .52

    def centres(self):
        p = self.width + self.web
        return np.array([(x, y) for j in range(-9, 10) for i in range(-9, 10)
                         for x, y in [(p*(i + (j % 2)/2), p*j*SQ3/2)]
                         if math.hypot(x, y) <= self.cutoff])


BASE = Layout()
WIDE = Layout(3.08, 23.96, 23.62)
DESIGNS = {  # layout, flat top z, radial coefficient (positive = centre protrudes)
    'current': (BASE, 100., 0.), 'short': (BASE, 98., 0.),
    'dome': (BASE, 100., 2.), 'bowl': (BASE, 100., -2.),
    'trim': (Layout(trim=23.96), 100., 0.),
    'wide': (WIDE, 100., 0.), 'combined': (WIDE, 98., 0.),
    'taper': (Layout(tip_gain=.20), 100., 0.),
}
FEEDS = {'even': (0., 0.), 'centre': (.3, 0.), 'rim': (-.3, 0.), 'side': (0., .3)}


def polygon(d, trim, x, y):
    return sh.Polygon(ring(6, d/SQ3, np.pi/6) + (x, y)).intersection(disk(trim))


def section(stl, z):
    """Independent binary STL line cut. Polygonize only the individual water holes."""
    tri = np.memmap(stl, mode='r', offset=84,
                    dtype=[('normal', '<3f4'), ('v', '<f4', (3, 3)), ('attr', '<u2')])['v']
    tri = tri[(tri[:, :, 2].min(1) < z) & (tri[:, :, 2].max(1) > z)].astype(float)
    a, b = tri, np.roll(tri, -1, axis=1)
    cross = (a[:, :, 2] < z) != (b[:, :, 2] < z)
    a, b = a[cross], b[cross]
    points = a[:, :2] + (b-a)[:, :2] * ((z-a[:, 2:]) / (b-a)[:, 2:])
    faces = sh.get_parts(sh.polygonize(sh.linestrings(points.reshape(-1, 2, 2).round(6))))
    return sh.union_all(faces[sh.within(faces, BORE)])


def samples(v, ds):
    return np.concatenate([np.linspace(x, y, math.ceil(np.linalg.norm(x-y)/ds), endpoint=False)
                           for x, y in zip(v, np.roll(v, -1, axis=0))])


class Profile:
    """Solve -Laplacian phi = 1, phi = 0 at a convex polygon's walls.

    Particular quadratic plus harmonic correction from exterior logarithmic poles.
    Poles cluster at corners; only the boundary condition is fitted, not the PDE.
    """
    def __init__(self, poly):
        self.poly = poly
        self.origin = np.array(poly.centroid.coords[0])
        v = np.array(poly.exterior.coords[:-1]) - self.origin
        self.vertices = v
        poles = np.concatenate([v*s for s in (1.01, 1.04, 1.12, 1.3, 1.7)] +
                               [samples(v, .26)*1.4])
        self.poles = poles[:, 0] + 1j*poles[:, 1]
        s = samples(v, .012)
        self.coef = np.linalg.lstsq(self.basis(s), (s*s).sum(1)/4, rcond=1e-10)[0]
        self.k, self.r2 = self.moments(10)
        self.wall_error = abs(self.value(samples(v, .002))).max()/self.k

    def basis(self, x):
        dist = np.abs((x[:, 0] + 1j*x[:, 1])[:, None] - self.poles)
        return np.column_stack([np.ones(len(x)), np.log(dist)])

    def value(self, x):
        return np.einsum('ij,j->i', self.basis(x), self.coef) - (x*x).sum(1)/4

    def moments(self, n):
        # Triangle fans, mapped from unit squares with Jacobian proportional to radius.
        t, w = np.polynomial.legendre.leggauss(n)
        t, w = (t+1)/2, w/2
        v = self.vertices
        u = np.roll(v, -1, axis=0)
        det = abs(v[:, 0]*u[:, 1] - v[:, 1]*u[:, 0])
        edge = v[:, None, :] + (u-v)[:, None, :]*t[None, :, None]
        x = (edge[:, :, None, :]*t[None, None, :, None]).reshape(-1, 2)
        wt = (det[:, None, None]*w[None, :, None]*(t*w)[None, None, :]).ravel()/self.poly.area
        return np.sum(wt*self.value(x)), np.sum(wt*(x*x).sum(1))


@lru_cache(None)
def profile(d, trim, x, y):
    # Work in lattice-centred coordinates to share the uncut hex solution.
    return Profile(sh.Polygon(ring(6, d/SQ3, np.pi/6)).intersection(
        sh.Polygon(ring(128, trim) - (x, y))))


def ducts(layout, gain=0.):
    d = layout.width + gain
    return [profile(d, layout.trim, x, y) if math.hypot(x, y) + d/SQ3 > layout.trim*math.cos(np.pi/128)
            else profile(d, layout.trim, 0., 0.) for x, y in layout.centres()]


class Bundle:
    def __init__(self, layout, expected_count=163):
        self.layout = layout
        self.xy = layout.centres()
        if not len(self.xy) or (expected_count is not None and len(self.xy) != expected_count):
            raise ValueError(f"Unexpected channel count: {len(self.xy)}")
        self.base = ducts(layout)
        self.area = np.array([p.poly.area for p in self.base])
        self.dh = 4*self.area / np.array([p.poly.length for p in self.base])
        self.k = np.array([p.k for p in self.base])
        xy = self.xy + np.array([p.origin for p in self.base])
        self.radial = 1 - 2*((xy*xy).sum(1) + [p.r2 for p in self.base])/R**2
        self.side = xy[:, 0]/R
        self.tip_correction = np.zeros(len(self.base))
        if layout.tip_gain:
            # Integrate local fully developed resistance along a linear 2 mm flare.
            for t, weight in [(0., 1/6), (.5, 4/6), (1., 1/6)]:
                ps = ducts(layout, layout.tip_gain*t)
                self.tip_correction += 2*weight*(self.area / [p.poly.area*p.k for p in ps] - 1/self.k)
        self.openings = sh.MultiPolygon([polygon(layout.width + layout.tip_gain, layout.trim, x, y)
                                         for x, y in self.xy])
        self.open_pct = 100*self.openings.area/(np.pi*R**2)
        self.rim_pct = 100*self.openings.intersection(RIM).area/RIM.area

    def split(self, top, curve, feed, q, loss_k):
        # Specific pressure drop = a*speed + K/2*speed^2, fixed total flow.
        br, bx = FEEDS[feed]
        bias = 1 + br*self.radial + bx*self.side
        a = NU*((top-68 + curve*self.radial)/self.k + self.tip_correction)

        def speed(head):
            dp = head*bias
            return 2*dp/(a + np.sqrt(a*a + 2*loss_k*dp))

        lo, hi = 0., 1.
        while np.sum(self.area * speed(hi)) < q:
            hi *= 2
        for _ in range(55):
            mid = (lo+hi)/2
            if np.sum(self.area * speed(mid)) < q:
                lo = mid
            else:
                hi = mid
        v = speed(mid)
        flow = self.area*v
        assert abs(flow.sum()/q - 1) < 1e-12
        return flow, np.sum(flow*bias)*mid/(q*G), max(v*self.dh)/NU


class Grid:
    def __init__(self, n):
        self.h = 2*R/n
        self.axis = (np.arange(n+2) - (n+1)/2)*self.h
        x, y = np.meshgrid(self.axis, self.axis)
        self.radial = 1 - 2*(x*x+y*y)/R**2
        self.inside = sh.contains_xy(BORE, x, y)
        self.edge = self.inside & (x*x + y*y >= 22**2)
        # Mirrored ghost values put a zero-speed wall halfway across each cut link.
        # The number of missing neighbours is also the extra diagonal term.
        self.wall = (4 - neighbours(self.inside.astype(int)))*self.inside[1:-1, 1:-1]
        self.n = self.inside.sum()


def neighbours(u):
    return (u[1:-1, :-2] + u[1:-1, 2:] + u[:-2, 1:-1] + u[2:, 1:-1])


class Raster:
    """Per-duct weights conserve each individual flow on the Cartesian mesh."""
    def __init__(self, grid, bundle):
        self.grid, self.bundle = grid, bundle
        axis = grid.axis
        points = []
        for i, (p, (x, y)) in enumerate(zip(bundle.base, bundle.xy)):
            ix = np.where(abs(axis-x) < 2)[0]
            iy = np.where(abs(axis-y) < 2)[0]
            j, k = np.meshgrid(ix, iy)
            take = sh.contains_xy(p.poly, axis[j]-x, axis[k]-y)
            j, k = j[take], k[take]
            xy = np.column_stack([axis[j]-x, axis[k]-y])
            phi = np.maximum(p.value(xy-p.origin), 0.)
            points.append((k*len(axis)+j, np.full(len(j), i), phi/phi.sum()))
        self.ids, self.owners, self.weights = [np.concatenate(v) for v in zip(*points)]
        self.plug = 1/np.bincount(self.owners)[self.owners]

    def launch(self, flow, plug, tip_mode, step_limit=.15):
        u = np.zeros(self.grid.inside.shape)
        weights = self.weights*(1-plug) + self.plug*plug
        u.flat[self.ids] = flow[self.owners]*weights/self.grid.h**2
        if tip_mode == 'control' or (self.bundle.layout.tip_gain and tip_mode != 'frozen'):
            march_tip(u, self.grid, self.bundle, flow, step_limit)
        return u


def trim_limit(axis, r):
    # x extent at y (also y extent at x) from the half-planes of the 128-gon.
    a = np.pi*(2*np.arange(32)+1)/128
    return ((r*math.cos(np.pi/128) - abs(axis[:, None])*np.sin(a))/np.cos(a)).min(1)


def march_tip(u, grid, bundle, flow, step_limit):
    """Convect through last 2 mm with moving no-slip walls, each flux fixed.

    Nonuniform three-point stencil to the true wall intercept at cut links.
    Only excess diagonal stiffness is implicit. Pressure adjustment has the
    same denominator so each independent duct conserves flow even as it opens.
    """
    h, axis = grid.h, grid.axis
    layout = bundle.layout
    left = trim_limit(axis, layout.trim)
    cells = []
    for i, (x, y) in enumerate(bundle.xy):
        j, k = np.meshgrid(*[np.where(abs(axis-v) < 2)[0] for v in (x, y)])
        t = (abs(axis[j]) < left[k] - 1e-9)
        j, k = j[t], k[t]
        X, Y = abs(axis[j]-x), abs(axis[k]-y)
        a = (layout.width + layout.tip_gain)/2
        t = (X < a - 1e-9) & (X + SQ3*Y < 2*a - 1e-9)
        cells.append((j[t], k[t], np.full(t.sum(), i)))
    j, k, owner = [np.concatenate(v) for v in zip(*cells)]
    ix = k*len(axis)+j
    interior_ix = (k-1)*(len(axis)-2) + (j-1)
    x = axis[j]-bundle.xy[owner, 0]
    y = axis[k]-bundle.xy[owner, 1]
    # All interior points stay interior. Only the band near a wall needs intercepts.
    a = layout.width/2
    band = np.where((abs(x) >= a-h) | (abs(x)+SQ3*abs(y) >= 2*a-SQ3*h) |
                    (left[k]-abs(axis[j]) <= h) | (left[j]-abs(axis[k]) <= h))[0]
    x, y, j, k = x[band], y[band], j[band], k[band]
    shape = np.array([left[k]-axis[j], left[k]+axis[j], left[j]-axis[k], left[j]+axis[k]])
    tip_area = np.array([p.poly.area for p in ducts(layout, layout.tip_gain)])
    steps = max(math.ceil(2.4/step_limit), math.ceil(2*NU/(min(flow/tip_area)*h*h*step_limit)))
    target = flow/h**2
    for s in range(1, steps+1):
        t = s/steps
        a = (layout.width + t*layout.tip_gain)/2
        dx = np.minimum(a, 2*a-SQ3*abs(y))
        dy = (2*a-abs(x))/SQ3
        d = np.minimum(shape, [dx-x, dx+x, dy-y, dy+y])/h
        active = d.min(0) > 1e-8
        # For a missing neighbour, its Dirichlet value is zero; no next duct
        # can occupy that location (even the thinnest wall exceeds grid spacing).
        l, r, b, f = np.clip(d, 1e-8, 1.)
        area = bundle.area*(1-t) + tip_area*t
        mu = (NU*2/steps/h**2*area/flow)[owner]
        gain = np.ones_like(mu)
        gain[band] = active/(1 + mu[band]*(2/(l*r) + 2/(b*f) - 4))
        axial = u.ravel()[ix]
        nbr = neighbours(u).ravel()[interior_ix]
        nbr[band] = ((u[k, j-1]+u[k, j+1])*2/(l+r) + (u[k-1, j]+u[k+1, j])*2/(b+f))
        trial = (axial + mu*(nbr-4*axial))*gain
        add = (target - np.bincount(owner, trial))/np.bincount(owner, gain)
        u.flat[ix] = trial + gain*add[owner]
    assert abs(np.bincount(owner, u.flat[ix])/target - 1).max() < 1e-11


def diffuse(u, inside, wall, tau, h, step_limit=.15, fixed_flux=True):
    """Explicit heat evolution with halfway no-slip links; tau is length squared."""
    steps = math.ceil(tau/(h*h*step_limit))
    mu = tau/(steps*h*h)
    count = inside.sum()
    inner = inside[1:-1, 1:-1]
    factor = (1 - mu*(4+wall))*inner
    v = u[1:-1, 1:-1]
    for _ in range(steps):
        # The sum of wall-link losses is exactly the flux to put back.
        source = 2*mu*np.sum(wall*v)/count if fixed_flux else 0.
        v[:] = factor*v + (mu*neighbours(u) + source)*inner


def wake(u, grid, q, top, curve, mixing, step_limit):
    """Release each pixel at the local cut, then mix until z=110 mm."""
    h = grid.h
    dt_dz = NU*mixing/(q/BORE.area)
    if curve:
        # Flux across a link starts only when BOTH end pixels are released.
        # Unreleased portions keep their per-duct exit profile until that point.
        dz_total = 2*abs(curve)
        steps = max(40, math.ceil(dz_total*dt_dz/(h*h*step_limit)))
        mu = dt_dz*dz_total/(steps*h*h)
        release = abs(curve) + curve*grid.radial
        for i in range(steps):
            active = (release < (i+.5)*dz_total/steps) & grid.inside
            if not active.any():
                continue
            dx = np.diff(u, axis=1)*(active[:, 1:] & active[:, :-1])
            dy = np.diff(u, axis=0)*(active[1:] & active[:-1])
            a = active[1:-1, 1:-1]
            v = u[1:-1, 1:-1]
            loss = 2*grid.wall*v*a
            v += mu*(np.diff(dx, axis=1)[1:-1] + np.diff(dy, axis=0)[:, 1:-1]
                     - loss + a*(loss.sum()/a.sum()))
    diffuse(u, grid.inside, grid.wall, dt_dz*(110-top-abs(curve)), h, step_limit)
    assert np.isfinite(u).all() and u.min() >= -1e-10
    assert abs(u.sum()*h*h/q-1) < 1e-10
    u /= u.sum()/grid.n
    return u


def verify(bundles):
    checks = []

    def check(name, value, reference, tolerance):
        print(f'{name}: {value:.7g} (target {reference}, tolerance {tolerance})')
        if not abs(value-reference) <= tolerance:
            raise ValueError(f'failed check: {name}')
        checks.append(dict(check=name, value=value, reference=reference, tolerance=tolerance))

    for z in (70.1, 99.1):
        holes = section(HERE.parent / 'prints' / 'unified.stl', z)
        check(f'holes_z{z}', len(holes.geoms), 163, 0)
        delta = holes.symmetric_difference(bundles[BASE].openings)
        check(f'nonoverlap_mm2_z{z}', delta.area, 0, .01)
    check('square_Darcy_fRe', 8/Profile(sh.box(-1, -1, 1, 1)).k, 56.91, .02)
    check('hex_Darcy_fRe', 18/profile(3., 23.48, 0., 0.).k, 60.22, .02)
    ps = {p for layout in bundles for gain in (0, layout.tip_gain/2, layout.tip_gain)
          for p in ducts(layout, gain)}
    check('max_wall_residual_over_mean', max(p.wall_error for p in ps), 0, .005)
    check('max_relative_quadrature_change', max(abs(p.moments(16)[0]/p.k-1) for p in ps), 0, .0001)
    prev = None
    for n in (24, 48, 96):
        x = np.sin(np.pi*(np.arange(n)+.5)/n)
        u = np.pad(np.outer(x, x), 1)
        exact = u*math.exp(-2*np.pi**2*.05)
        inside = u > 0
        wall = 4 - neighbours(inside.astype(int))
        diffuse(u, inside, wall, .05, 1/n, fixed_flux=False)
        error = abs(u-exact).max()
        check(f'sine_max_error_n{n}', error, 0, 1/n**2)
        if prev:
            check(f'sine_error_ratio_n{n}', prev/error, 4, .1)
        prev = error
    # A zero-angle flare should leave a developed duct profile unchanged.
    b = bundles[BASE]
    grid = Grid(480)
    raster = Raster(grid, b)
    flow, _, _ = b.split(100, 0, 'even', 1e5, 1)
    u = raster.launch(flow, 0, 'normal')
    sham = raster.launch(flow, 0, 'control')
    check('zero_taper_relative_L1', abs(sham-u).sum()/u.sum(), 0, .001)
    # Check individual ducts, not only the sum.
    check('individual_source_relative_error', abs(np.bincount(raster.owners, u.flat[raster.ids]) *
                                                 grid.h**2/flow - 1).max(), 0, 1e-11)
    taper = bundles[DESIGNS['taper'][0]]
    tip = Raster(grid, taper).launch(flow, 0, 'march')
    sh.prepare(taper.openings)
    inside = sh.contains_xy(taper.openings, grid.axis[None, :], grid.axis[:, None])
    check('taper_pixels_out_of_place', np.count_nonzero((tip > 0) != inside), 0, 0)
    for c in (-2., 2.):
        trial = wake(u.copy(), grid, 1e5, 100, c, 1., .15)
        check(f'curve_{c:+g}_reflection_error', abs(trial-trial[::-1]).max(), 0, 1e-7)
    return checks


@dataclass(frozen=True)
class Test:
    name: str
    n: int = 480
    loss_k: float = 1.
    plug: float = 0.
    mixing: float = 1.
    step_limit: float = .15
    tip: str = 'march'


TESTS = [Test('main'), Test('no_minor', loss_k=0.), Test('more_minor', loss_k=2.),
         Test('flatter', plug=.5, tip='control'), Test('flat_exit', plug=.5),
         Test('less_spread', mixing=.7),
         Test('more_spread', mixing=1.5), Test('half_step', step_limit=.075),
         Test('frozen_tip', tip='frozen'), Test('coarse', 288), Test('fine', 720)]


def measure(name, test, rate, feed, raster, top, curve):
    g, b = raster.grid, raster.bundle
    q = rate*1e6/60
    flow, head, re = b.split(top, curve, feed, q, test.loss_k)
    u = raster.launch(flow, test.plug, test.tip, test.step_limit)
    wake(u, g, q, top, curve, test.mixing, test.step_limit)

    def rms(mask):
        return 100*np.sqrt(np.mean((u[mask]-1)**2))

    result = dict(test=test.name, design=name, L_min=rate, feed=feed, n=test.n,
                  exit_open_pct=b.open_pct, exit_outer_open_pct=b.rim_pct,
                  loss_mm_water=head, max_duct_Re=re, full_rms_pct=rms(g.inside),
                  inner_rms_pct=rms(g.inside & ~g.edge), outer_rms_pct=rms(g.edge),
                  outer_speed_pct=100*u[g.edge].mean(), centre_speed_pct=100*u[g.radial > 1-2/9].mean(),
                  right_flow_pct=100*u[:, u.shape[1]//2:].sum()/g.n)
    return result, u


def sweep(bundles):
    rows, pictures = [], {}
    for n in dict.fromkeys(test.n for test in TESTS):
        grid = Grid(n)
        rasters = {layout: Raster(grid, bundle) for layout, bundle in bundles.items()}
        for test in [t for t in TESTS if t.n == n]:
            print(f'{test.name}, {n} across', flush=True)
            cases = [(4, 'even'), (6, 'even')]
            if test.name == 'main':
                cases = [(q, f) for q in (4, 6) for f in FEEDS]
            elif test.name in ('coarse', 'fine'):
                cases.append((6, 'side'))
            elif test.name not in ('frozen_tip', 'half_step'):
                cases.append((6, 'centre'))
            for name, (layout, top, curve) in DESIGNS.items():
                # 'flatter' starts 2 mm upstream in every duct. 'flat_exit' is
                # a stronger stress test applied directly at straight-duct exits.
                if test.name == 'flat_exit' and layout.tip_gain:
                    continue
                if test.name == 'frozen_tip' and not layout.tip_gain:
                    continue
                for rate, feed in cases:
                    row, field = measure(name, test, rate, feed, rasters[layout], top, curve)
                    rows.append(row)
                    if test.name == 'main' and rate == 6 and feed == 'even':
                        pictures[name] = field[1:-1, 1:-1].copy()
        del rasters
    return rows, pictures


def save_csv(path, rows, digits):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (format(v, digits) if isinstance(v, (float, np.floating)) else v)
                             for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true', help='quick tests only; write nothing')
    parser.add_argument('--output', type=Path, default=HERE, help='existing output directory')
    args = parser.parse_args()
    bundles = {k: Bundle(k) for k in dict.fromkeys(d[0] for d in DESIGNS.values())}
    checks = verify(bundles)
    if args.check_only:
        return
    rows, pictures = sweep(bundles)
    save_csv(args.output/'straw_study_checks.csv', checks, '.9g')
    save_csv(args.output/'straw_study.csv', rows, '.4f')
    from straw_study_plot import render
    render(args.output/'straw_study.svg', rows, pictures)
    print(f'Wrote {len(rows)} cases and {len(checks)} checks to {args.output}')


if __name__ == '__main__':
    main()
