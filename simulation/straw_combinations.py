"""Hold a 12 mm mean gap and vary the end face, on both exit patterns.

Run from the repo root: python3 simulation/straw_combinations.py
Keep these follow-up cases separate from the main sensitivity checks.
"""
from pathlib import Path

import numpy as np

from straw_study import BASE, WIDE, FEEDS, Bundle, Grid, Raster, Test, measure, save_csv, wake


def compare():
    grid = Grid(480)
    output = []
    for name, layout in [('standard', BASE), ('wide', WIDE)]:
        raster = Raster(grid, Bundle(layout))
        for curve in (-2, -1, 0, 1, 2):
            print(name, 'relief', curve, flush=True)
            for mix in (0.7, 1.0, 1.5):
                test = Test('paired', mixing=mix)
                for rate in (4, 6):
                    for feed in FEEDS:
                        row, _ = measure(name, test, rate, feed, raster, 98., curve)
                        output.append(dict(relief_mm=curve, mixing=mix, **row))
    return output


def round_reference():
    """Ideal round straws; bracket unknown gap flow. No retaining grid or nozzle."""
    centres = [(x, y) for j in range(-9, 10) for i in range(-8, 9)
               for x, y in [(4*(i + (j % 2)/2), 2*j*np.sqrt(3.))] if np.hypot(x, y) <= 22]
    assert len(centres) == 109
    output = []
    for n in (480, 720):
        g = Grid(n)
        x, y = np.meshgrid(g.axis, g.axis)
        tubes = np.zeros_like(x)
        gaps = g.inside.copy()
        for cx, cy in centres:
            r2 = (x-cx)**2 + (y-cy)**2
            gaps &= r2 >= 1.98**2
            profile = np.maximum(0., 1 - r2/1.68**2)
            tubes += profile / (len(centres)*profile.sum())
        # Prescribe a fraction, not a predicted split or a model of gap friction.
        for gap_flow in (0., .1, .2, .3):
            start = (1-gap_flow)*tubes + gap_flow*gaps/gaps.sum()
            for rate in (4, 6):
                q = rate*1e6/60
                for gap in (10, 12):
                    u = wake(start*q/g.h**2, g, q, 110-gap, 0., 1., .15)
                    output.append(dict(n=n, gap_flow=gap_flow, L_min=rate, gap_mm=gap,
                                       full_rms_pct=100*np.sqrt(np.mean((u[g.inside]-1)**2)),
                                       outer_speed_pct=100*u[g.edge].mean()))
    return output


if __name__ == '__main__':
    save_csv(Path(__file__).with_suffix('.csv'), compare(), '.4f')
    save_csv(Path(__file__).with_name('straw_round.csv'), round_reference(), '.4f')
