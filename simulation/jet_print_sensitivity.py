"""Keep cell positions fixed and vary deposited web width and water viscosity."""
import argparse
from dataclasses import replace
from pathlib import Path

import numpy as np

from jet_finalists import CASES
from jet_search import response_table, speed
from straw_study import Bundle, Grid, Test, Raster, measure, save_csv


def sweep():
    lookup = response_table()
    grid = Grid(384)
    out = []
    for name, (layout, length) in CASES.items():
        print(name, flush=True)
        for delta in (0., .08, .12):
            actual = replace(layout, width=layout.width-delta, web=layout.web+delta,
                             trim=layout.trim-delta/2)
            assert np.allclose(actual.centres(), layout.centres())
            bundle = Bundle(actual, len(layout.centres()))
            raster = Raster(grid, bundle)
            for rate in (4, 6):
                for nu in (.85, 1., 1.2):
                    # Equivalent speed scaling: divide inlet flow by viscosity
                    # ratio so both local Re and transport time match; rescale
                    # head by nu². The base solver uses mm²/s and nu_ref=1.
                    scaled = rate/nu
                    for feed in ('even', 'centre'):
                        row, _ = measure(name, Test('width', n=384), scaled, feed,
                                         raster, length+65, 0.)
                        fastest, _ = speed(bundle, length, scaled, feed)
                        re = fastest * actual.width
                        transfer = lookup(re, (length-3)/actual.width)
                        out.append(dict(case=name, L_min=rate, feed=feed, viscosity=nu,
                                        wall=actual.web, open_pct=row['exit_open_pct'],
                                        spread=row['full_rms_pct'], rim=row['outer_speed_pct'],
                                        loss_mm=row['loss_mm_water']*nu**2, max_full_Re=re,
                                        tilt=100*max(transfer[:2]), spin=100*transfer[2]))
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    save_csv(args.output/'jet_print_sensitivity.csv', sweep(), '.6g')
