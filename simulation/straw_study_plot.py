"""Self-contained SVG with embedded speed maps from straw_study.py. No image packages."""
import base64
import struct
import zlib
from html import escape

import numpy as np


PALETTE = [(0, '#102f54'), (.48, '#197ca3'), (.82, '#81cdc6'), (1, '#fff6da'),
           (1.32, '#ffca73'), (1.73, '#ef6e35'), (2.2, '#a32d38')]
INK, MUTED, GREEN, BLUE = '#122e45', '#456077', '#00746b', '#2d648c'


def speed_png(field):
    """Write an indexed PNG in memory. Reserve entry zero for the page background."""
    def chunk(key, data):
        return struct.pack('>I', len(data)) + key + data + struct.pack('>I', zlib.crc32(key+data))

    n, m = field.shape
    x, colors = zip(*PALETTE)
    rgb = np.array([list(bytes.fromhex(c[1:])) for c in colors])
    lut = np.column_stack([np.interp(np.linspace(0, x[-1], 255), x, col) for col in rgb.T])
    px = 1 + np.rint(np.clip(field[::-1]/x[-1], 0, 1)*254).astype(np.uint8)
    px[field[::-1] == 0] = 0
    data = np.pad(px, ((0, 0), (1, 0))).tobytes()
    png = (b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>2I5B', m, n, 8, 3, 0, 0, 0)) +
           chunk(b'PLTE', b'\xff\xff\xff' + lut.round().astype(np.uint8).tobytes()) +
           chunk(b'IDAT', zlib.compress(data, 9)) + chunk(b'IEND', b''))
    return 'data:image/png;base64,' + base64.b64encode(png).decode('ascii')


def render(path, rows, pictures):
    data = {r['design']: r for r in rows if r['test'] == 'main' and r['feed'] == 'even'
            and r['L_min'] == 6}
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
           'viewBox="0 0 1280 1130" width="1280" height="1130" role="img" '
           'aria-labelledby="title desc">',
           '<title id="title">Flow after 163 printed straws</title>',
           '<desc id="desc">The short, wide layout makes speed more even across the full bore. '
           'Wider, more widely spaced openings bring more water to the outer two millimetres. '
           'Estimates at six litres per minute, not a test of the water arc.</desc>',
           '<defs><linearGradient id="speed">']
    svg.extend(f'<stop offset="{v/PALETTE[-1][0]:.5f}" stop-color="{c}"/>' for v, c in PALETTE)
    svg.append('</linearGradient></defs><g font-family="Arial,Helvetica,sans-serif">')

    def text(x, y, label, size, color=INK, weight=400, anchor='start'):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'fill="{color}" text-anchor="{anchor}">{escape(label)}</text>')

    def box(x, y, w, h, fill, radius=0):
        svg.append(f'<rect x="{x}" y="{y}" width="{w:.2f}" height="{h}" fill="{fill}" rx="{radius}"/>')

    box(0, 0, 1280, 1130, 'white')
    box(0, 0, 1280, 8, GREEN)
    text(46, 48, '163 PRINTED STRAWS    /    MODEL AT 6 L/MIN    /    EVEN FEED', 18, GREEN, 700)
    text(46, 101, 'Do curved straw ends help the streams blend?', 46, INK, 700)
    text(46, 139, 'Looking down the 48 mm bore just before it narrows. The dotted circle marks the outer 2 mm.', 23, MUTED)
    panels = [('current', 'Current flat cut', '10 mm of blending room'),
              ('dome', 'Curved cut', 'Centre extends 2 mm farther'),
              ('combined', 'Short + wide, flat cut', '12 mm of room and a more open rim')]
    for x, (name, title, label) in zip((226, 640, 1054), panels):
        text(x, 193, title, 28, INK, 700, 'middle')
        text(x, 222, label, 19, MUTED, 400, 'middle')
        svg.append(f'<image x="{x-152}" y="242" width="304" height="304" '
                   f'xlink:href="{speed_png(pictures[name])}"/>')
        for colour, w in [(INK, 3.7), ('white', 1.7)]:
            svg.append(f'<circle cx="{x}" cy="394" r="139.33" fill="none" stroke="{colour}" '
                       f'stroke-width="{w}" stroke-dasharray="4 5"/>')
    box(373, 574, 534, 16, 'url(#speed)', 8)
    text(354, 589, 'Still', 19, MUTED, 400, 'end')
    text(926, 589, '2.2× average', 19, MUTED)
    text(616, 614, 'Average speed', 18, MUTED, 400, 'middle')
    box(46, 638, 1188, 2, '#ddE6e8')
    for x, title, tip in [(46, 'Straw ends', 'All 163 holes retained'), (426, 'Speed spread', 'Whole bore · lower is better'),
                          (741, 'Rim speed', '100% = bore average'), (1047, 'Height lost', 'Straws only')]:
        text(x, 676, title, 25, INK, 700)
        text(x, 704, tip, 18, MUTED)
    labels = [('current', 'Current · 35 mm flat'), ('short', 'Short · 33 mm flat'),
              ('dome', 'Dome · longer at centre'), ('bowl', 'Bowl · longer at rim'),
              ('trim', 'Open outer holes farther'), ('wide', 'Wider holes + wider spacing'),
              ('taper', 'Thin the wall tips'), ('combined', 'Short + wide · 33 mm flat')]
    for i, (name, label) in enumerate(labels):
        y = 744 + 40*i
        row = data[name]
        if i % 2 == 0:
            box(35, y-26, 1210, 39, '#f2f6f7', 4)
        text(46, y, label, 21, INK, 700 if name in ('current', 'combined') else 400)
        for x, key, scale, color, digits in [(426, 'full_rms_pct', 60, GREEN, 1),
                                             (741, 'outer_speed_pct', 100, BLUE, 0)]:
            value = row[key]
            box(x, y-14, 176, 12, '#dce6ea', 6)
            box(x, y-14, 176*value/scale, 12, color, 6)
            text(x+191, y, f'{value:.{digits}f}%', 21, color, 700)
        text(1047, y, f'{row["loss_mm_water"]:.1f} mm of water', 21)
    box(0, 1052, 1280, 78, INK)
    text(46, 1084, 'Short and wide gives the most even speeds here. A curved cut alone changes little.', 23, 'white', 700)
    text(46, 1112, 'Estimates for this feed only. Neither result tells us how far the water will stay clear.', 20, '#c4dce4')
    svg.append('</g></svg>')
    path.write_text('\n'.join(svg) + '\n')
