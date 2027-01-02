"""Re-evaluate shortlisted layouts without interpolating between inlet speeds."""
import argparse
from pathlib import Path

import numpy as np

from duct3d import Duct, MODES, solve
from jet_search import packing, speed
from straw_study import BASE, WIDE, Bundle, FEEDS, Grid, Raster, Test, measure, save_csv

CASES = {
    'current': (BASE, 35), 'short_wide': (WIDE, 33),
    '199a': (packing(2.68), 29), '199b': (packing(2.70), 30),
    '199c': (packing(2.66), 29), '199d': (packing(2.68), 30),
}


def evaluate_ducts(bundles):
    rows, profiles = [], []
    # Axial refinements and far-boundary check preserve the observation station.
    variants = [('main', 20, 9, 20, False), ('coarse', 16, 9, 20, False),
                ('fine', 26, 9, 20, False), ('axial', 20, 10, 20, False),
                ('long', 20, 10, 40, False), ('plug', 20, 9, 20, True)]
    for test, n, level, extent, plug in variants:
        duct = Duct(n)
        print('Solving', test, n, flush=True)
        for name, (layout, length) in CASES.items():
            b = bundles[layout]
            where = (length-3)/layout.width
            for rate in (4, 6):
                for feed in FEEDS if test == 'main' else ('even', 'centre'):
                    u, _ = speed(b, length, rate, feed)
                    re = u*layout.width
                    z, t, w, err, flux = solve(duct, re, level, extent, plug)
                    row = dict(case=name, test=test, L_min=rate, feed=feed, grid=n,
                               count=duct.count, planes=len(z), domain_widths=extent,
                               sample_widths=where, Re=re, mean_mm_s=u, f_Re=duct.f_re,
                               residual=err, flux_error=flux)
                    for j, mode in enumerate(MODES):
                        row[mode+'_trans_pct'] = 100*np.interp(where, z, t[:, j])
                        row[mode+'_axial_pct'] = 100*np.interp(where, z+z[0], w[:, j])
                    rows.append(row)
                    if test == 'main' and feed == 'even':
                        for x in np.linspace(.5, length-3, 65):
                            at = x/layout.width
                            profiles.append(dict(case=name, L_min=rate, straight_mm=x,
                                                 tilt_x=100*np.interp(at, z, t[:, 0]),
                                                 tilt_y=100*np.interp(at, z, t[:, 1]),
                                                 spin=100*np.interp(at, z, t[:, 2])))
    return rows, profiles


def evaluate_wakes(bundles):
    rows = []
    for test in [Test('main'), Test('fine', n=720), Test('coarse', n=288),
                 Test('less_mixing', mixing=.7), Test('more_mixing', mixing=1.5),
                 Test('flatter', plug=.5), Test('less_loss', loss_k=0.),
                 Test('more_loss', loss_k=2.), Test('half_step', step_limit=.075)]:
        print('Blending', test.name, flush=True)
        grid = Grid(test.n)
        for name, (layout, length) in CASES.items():
            raster = Raster(grid, bundles[layout])
            for rate in (4, 6):
                for feed in FEEDS:
                    row, _ = measure(name, test, rate, feed, raster, length+65, 0.)
                    rows.append(row)
    return rows


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('model', choices=['ducts', 'wakes'])
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    bundles = {layout: Bundle(layout, 163 if layout in (BASE, WIDE) else 199)
               for layout in dict.fromkeys(d[0] for d in CASES.values())}
    if args.model == 'ducts':
        rows, profiles = evaluate_ducts(bundles)
        save_csv(args.output/'jet_ducts.csv', rows, '.8g')
        save_csv(args.output/'jet_profiles.csv', profiles, '.6f')
    else:
        rows = evaluate_wakes(bundles)
        save_csv(args.output/'jet_wakes.csv', rows, '.5f')
    print('Saved', len(rows), 'cases')
