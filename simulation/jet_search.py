"""Search flat honeycombs at fixed 152.4 mm overall length; see duct3d.md."""
from pathlib import Path
import argparse

import numpy as np

from duct3d import Duct, MODES, solve
from straw_study import BASE, WIDE, Bundle, FEEDS, Grid, Layout, Raster, Test, measure, polygon, save_csv

HERE = Path(__file__).resolve().parent


def packing(width):
    """Keep complete rings of centres; don't strand tiny holes behind the shell."""
    centres = Layout(width, 23.96, 24.).centres()
    rings = np.round(np.linalg.norm(centres, axis=1), 6)
    for r in np.unique(rings)[::-1]:
        if min(polygon(width, 23.96, x, y).area for x, y in centres[rings == r]) >= 5.0:
            return Layout(width, 23.96, round(r+.005, 3))
    raise ValueError('no qualifying openings')


def designs():
    yield 'current', BASE, [35]
    yield 'short_wide', WIDE, [33]
    for i in range(242, 321, 2):
        yield f'hex{i}', packing(i/100), [29, 30, 31, 32, 33, 34, 35]


def speed(bundle, length, rate, feed):
    flux, head, _ = bundle.split(65.+length, 0., feed, rate*1e6/60, 1.)
    # Straight, unclipped duct only; include the fastest full cell for each bias.
    full = bundle.area > .99999*bundle.area.max()
    return (flux[full]/bundle.area[full]).max(), head


def response_table(n=20, levels=9):
    duct = Duct(n)
    re_axis = np.arange(110., 381., 10.)
    fields = []
    for re in re_axis:
        z, t, w, _, _ = solve(duct, re, levels, 20.)
        fields.append(np.column_stack([t, w]))
    fields = np.array(fields)

    def interpolate(re, distance):
        if not re_axis[0] <= re < re_axis[-1] or not 0 < distance < z[-1]:
            raise ValueError((re, distance))
        k = np.searchsorted(re_axis, re, side='right') - 1
        a = (re-re_axis[k])/10
        # The axial speed is half a step downstream of the transverse speed.
        out = []
        for j in range(fields.shape[-1]):
            pos = z if j < len(MODES) else z+z[0]
            v = fields[k:k+2, :, j]
            out.append(np.interp(distance, pos, (1-a)*v[0]+a*v[1]))
        return np.array(out)
    return interpolate


def scan():
    interp = response_table()
    grid = Grid(288)
    test = Test('search', n=288)
    output = []
    for name, layout, lengths in designs():
        b = Bundle(layout, expected_count=None)
        raster = Raster(grid, b)
        for length in lengths:
            width = layout.width
            row = dict(case=name, width=width, pitch=width+.52, trim=layout.trim,
                       cutoff=layout.cutoff, holes=len(b.xy), smallest_mm2=b.area.min(),
                       length=length, clear=45-length, straight_widths=(length-3)/width,
                       open_pct=b.open_pct, rim_open_pct=b.rim_pct)
            for rate in (4, 6):
                results = []
                for feed in FEEDS:
                    top = 65.+length
                    u, head = speed(b, length, rate, feed)
                    transfer = interp(u*width, (length-3)/width)
                    scores, _ = measure(name, test, rate, feed, raster, top, 0.)
                    results.append([scores['full_rms_pct'], scores['outer_rms_pct'],
                                    scores['outer_speed_pct'], head, u*width,
                                    100*max(transfer[:2]), 100*transfer[2],
                                    100*max(transfer[5:7]), 100*transfer[9]])
                values = np.asarray(results)
                for i, label in enumerate(('spread', 'rim_spread', 'rim_speed', 'water_mm',
                                            're', 'tilt', 'spin', 'tilt_to_axial', 'axial_skew')):
                    row[f'{label}_{rate}'] = values[0, i]
                    row[f'{label}_worst_{rate}'] = (min if i == 2 else max)(values[:, i])
            output.append(row)
        print(name, len(output), flush=True)
    return output


def rank(rows):
    baseline = rows[0]
    # Screen by two different failure modes, on even and biased feeds. Use
    # no fitted weights: minimize the largest whole-bore variation of survivors.
    for r in rows:
        r['eligible'] = int(all(r[key] <= baseline[key] for key in baseline
                                if key.startswith(('tilt_', 'spin_', 'axial_skew_', 'rim_spread_'))))
    return sorted([r for r in rows if r['eligible']], key=lambda r: r['spread_worst_6'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=HERE)
    args = parser.parse_args()
    rows = scan()
    best = rank(rows)
    save_csv(args.output/'jet_search.csv', rows, '.5f')
    print(len(rows), 'tested;', len(best), 'screened in')
    for row in rows[:2]+best[:10]:
        print(row['case'], row['length'], *(round(row[k], 3) for k in
              ('spread_6','spread_worst_6','rim_speed_6','tilt_6','spin_6','tilt_to_axial_6','water_mm_6')))
