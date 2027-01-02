"""Make a single-scale comparison for the selected experimental mesh."""
import argparse
import csv
from html import escape
from pathlib import Path

from jet_finalists import CASES
from straw_study import Bundle, Grid, Raster, Test, measure
from straw_study_plot import speed_png, PALETTE, INK, MUTED, BLUE, GREEN

HERE = Path(__file__).resolve().parent


def plot(pick, dest):
    with (HERE/'jet_ducts.csv').open() as source:
        ducts = {row['case']: row for row in csv.DictReader(source)
                 if row['test'] == 'main' and row['feed'] == 'even' and row['L_min'] == '6'}
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
           'width="1440" height="1070" viewBox="0 0 1440 1070" font-family="Arial, Helvetica, sans-serif">',
           '<title>Speed before the nozzle and spin left in one straight tube</title>',
           '<rect width="1440" height="1070" fill="white"/>',
           '<defs><linearGradient id="speed">']
    svg.extend(f'<stop offset="{v/2.2}" stop-color="{c}"/>' for v, c in PALETTE)
    svg.append('</linearGradient></defs>')

    def text(x, y, label, size, fill=INK, weight=400, anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{fill}" '
                   f'font-weight="{weight}" text-anchor="{anchor}">{escape(label)}</text>')

    def rect(x, y, w, h, color):
        svg.append(f'<rect x="{x}" y="{y}" width="{w:.2f}" height="{h}" fill="{color}"/>')

    rect(0, 0, 1440, 10, GREEN)
    text(55, 61, 'UNIFIED JET   /   MODEL COMPARISON AT 6 L/MIN   /   EVEN FEED', 20, GREEN, 700)
    text(53, 125, 'Shorter channels leave more room for streams to blend', 47, INK, 700)
    text(55, 171, 'Water speed across the entire bore, just before it narrows. All three designs are 152.4 mm long.', 24, MUTED)
    grid = Grid(480)
    cases = [('current', 'Original 163'), ('short_wide', 'Short + wide 163'), (pick, 'Unified 199')]
    titles = [('Speed variation', 'Whole bore · lower is better', 60.),
              ('Water speed near the wall', '100% = average speed', 100.),
              ('Spin left inside a channel', 'Share of incoming spin · lower is better', 24.)]
    for i, (title, sub, _) in enumerate(titles):
        y = 735+94*i
        rect(35, y-39, 1370, 87, '#edf5f7' if i != 1 else 'white')
        text(55, y, title, 23, INK, 700)
        text(55, y+27, sub, 17, MUTED)
    for index, (name, title) in enumerate(cases):
        layout, length = CASES[name]
        bundle = Bundle(layout, 163 if index < 2 else 199)
        row, field = measure(name, Test('main'), 6, 'even', Raster(grid, bundle), 65+length, 0.)
        x = 260 + 460*index
        color = GREEN if index == 2 else BLUE
        text(x, 229, title, 30, color, 700, 'middle')
        text(x, 267, f'{layout.width:.2f} mm holes · {length} mm long · {45-length} mm gap',
             21, MUTED, 400, 'middle')
        svg.append(f'<image x="{x-167}" y="284" width="334" height="334" '
                   f'xlink:href="{speed_png(field[1:-1, 1:-1])}"/>')
        text(535+326*index, 682, title, 21, color, 700, 'middle')
        for i, value in enumerate((row['full_rms_pct'], row['outer_speed_pct'],
                                   float(ducts[name]['spin_trans_pct']))):
            y = 735+94*i
            x0 = 412+326*index
            rect(x0, y-7, 170, 16, '#dce7eb')
            rect(x0, y-7, 170*value/titles[i][2], 16, color)
            text(x0+183, y+9, f'{value:.1f}%', 23, color, 700)
    rect(545, 627, 350, 13, 'url(#speed)')
    text(529, 641, 'Still', 19, MUTED, 400, 'end')
    text(908, 641, '2.2× average speed', 19, MUTED)
    rect(0, 986, 1440, 84, INK)
    text(54, 1021, 'The maps model all openings. The spin test models a weak corkscrew motion inside one full hexagon.', 21, 'white')
    text(54, 1052, 'Neither calculation measures the clear arc. Test the printed jet with a gravity feed.', 20, '#c6dfe7')
    svg.append('</svg>')
    dest.write_text('\n'.join(svg)+'\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('pick', choices=[k for k in CASES if k.startswith('199')])
    parser.add_argument('--output', type=Path, default=HERE/'jet_comparison.svg')
    args = parser.parse_args()
    plot(args.pick, args.output)
