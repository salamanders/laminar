"""High-resolution vector + raster CFD graphic for the S-curve garden hose jet."""
import base64
import struct
import zlib
from pathlib import Path
import numpy as np
from flow import guide_f
from measure import profile

fine = np.load('fine.npz')
parab = np.load('parab.npz')
nofoam = np.load('nofoam.npz')

colors = np.array([[16, 28, 68], [32, 68, 148], [24, 136, 188], [26, 197, 185],
                   [170, 226, 147], [255, 194, 79], [249, 94, 55]])


def scale(v, vmax=2.2, v0=0.014):
    return np.clip(np.log1p(v / v0) / np.log1p(vmax / v0), 0.0, 1.0)


def rasterize(data, xmin, xmax, vmax=2.2, v0=0.014, factor=16, draw_shells=True):
    rmax = 33.4 if draw_shells else 32.0
    W = int(round((xmax - xmin) * factor)) + 1
    H = int(round(rmax * factor)) + 1
    pos = (data['pos'] * 1000 - [xmin, 0]) * factor
    u = data['U'][:, :2]
    uv = np.zeros((H, W, 2))
    mask = np.zeros((H, W), bool)
    ys, xs = np.mgrid[:H, :W]
    tx = data['pos'][data['tri'], 0] * 1000
    keep = (tx.max(1) >= xmin - 1) & (tx.min(1) <= xmax + 1)
    for a, b, c in data['tri'][keep]:
        x, y = pos[a]
        dx, dy = pos[b] - pos[a]
        ex, ey = pos[c] - pos[a]
        det = dx * ey - dy * ex
        y0 = max(0, int(np.floor(y + min(0, dy, ey))))
        y1 = min(H, int(np.ceil(y + max(0, dy, ey))) + 1)
        x0 = max(0, int(np.floor(x + min(0, dx, ex))))
        x1 = min(W, int(np.ceil(x + max(0, dx, ex))) + 1)
        if x0 >= x1 or y0 >= y1:
            continue
        patch = np.s_[y0:y1, x0:x1]
        X, Y = xs[patch] - x, ys[patch] - y
        s, t = (X * ey - Y * ex) / det, (Y * dx - X * dy) / det
        ok = (s >= -1e-6) & (t >= -1e-6) & (s + t <= 1 + 1e-6)
        uv[patch][ok] = u[a] + s[ok, None] * (u[b] - u[a]) + t[ok, None] * (u[c] - u[a])
        mask[patch][ok] = True

    img = np.zeros((H, W, 4), np.uint8)
    spd = scale(np.linalg.norm(uv, axis=2), vmax=vmax, v0=v0)
    for ch in range(3):
        img[:, :, ch] = np.interp(spd, np.linspace(0, 1, len(colors)), colors[:, ch])
    img[:, :, 3] = np.where(mask, 255, 0)

    if draw_shells:
        x_mm = xmin + xs / factor
        r_mm = ys / factor
        t_h = np.clip((x_mm - (-105.9)) / 36.0, 0.0, 1.0)
        r_exp = np.where(x_mm < -105.9, 9.0, np.where(x_mm < -65.2, 9.0 + 21.0 * guide_f(t_h), 30.0))
        t_n = np.clip((x_mm - 12.0) / 62.0, 0.0, 1.0)
        r_bore = np.where(x_mm > -65.2, 30.0 - 26.0 * t_n**3 * (10 - 15 * t_n + 6 * t_n**2), r_exp)

        # Solid plastic annular distributor inside expansion bore (warm orange-tan)
        inside = (~mask) & (r_mm <= r_bore + 0.08) & (x_mm <= -65.1)
        in_edge = inside & (np.roll(mask, 1, 0) | np.roll(mask, -1, 0) | np.roll(mask, 1, 1) | np.roll(mask, -1, 1))
        img[inside, :4] = [198, 124, 74, 255]
        img[in_edge, :4] = [246, 208, 170, 255]

        # Outer housing wall shell (steel blue)
        shell_t = np.where(x_mm > 70.6, np.maximum(0.65, 3.2 - (x_mm - 70.6) * 0.51), 3.2)
        housing = (~mask) & (r_mm > r_bore + 0.08) & (r_mm <= r_bore + shell_t)
        h_edge = housing & (np.roll(mask, 1, 0) | np.roll(mask, -1, 0) | np.roll(mask, 1, 1) | np.roll(mask, -1, 1))
        img[housing, :4] = [52, 98, 136, 255]
        img[h_edge, :4] = [150, 202, 236, 255]

    full = np.concatenate([img[:0:-1], img])
    def chunk(name, payload):
        return struct.pack('>I', len(payload)) + name + payload + struct.pack('>I', zlib.crc32(name + payload))
    ihdr = struct.pack('>2I5B', full.shape[1], full.shape[0], 8, 6, 0, 0, 0)
    scan = b''.join(b'\x00' + row.tobytes() for row in full)
    return b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', ihdr) + chunk(b'IDAT', zlib.compress(scan, 9)) + chunk(b'IEND', b''), rmax


def streamlines(data, xmin, xmax, alphas=(0.04, 0.085, 0.18, 0.30, 0.50, 0.68, 0.86)):
    xx, rr = data['pos'].T * 1000
    axial = data['U'][:, 0]
    stations = np.unique(xx)
    stations = stations[(stations >= xmin) & (stations <= xmax)]
    curves = [[] for _ in alphas]
    for x in stations:
        m = xx == x
        r, u = rr[m], axial[m]
        dq = np.diff(r) * ((2 * r[:-1] + r[1:]) * u[:-1] + (r[:-1] + 2 * r[1:]) * u[1:])
        cumul = np.r_[0.0, np.cumsum(dq)]
        if cumul[-1] <= 0:
            continue
        for j, alpha in enumerate(alphas):
            q = alpha * cumul[-1]
            hits = np.flatnonzero(cumul >= q)
            if len(hits):
                k = hits[0]
                rad = r[0] if k == 0 else r[k - 1] + (r[k] - r[k - 1]) * (q - cumul[k - 1]) / max(1e-18, cumul[k] - cumul[k - 1])
                curves[j].append((x, rad))
    return curves


# 2400 x 1680 crisp high-DPI canvas (exports both lossless SVG and crisp PNG)
W, H = 2400, 1680
svg = [f'''<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>S-curve garden hose laminar jet — steady axisymmetric CFD</title>
<style>text{{font-family:'Avenir Next',Helvetica,Arial,sans-serif}}</style>
<defs>
  <linearGradient id="spd">''']
for i, (r, g, b) in enumerate(colors):
    svg.append(f'    <stop offset="{i / (len(colors) - 1)}" stop-color="rgb({r},{g},{b})"/>')
svg.append('''  </linearGradient>
</defs>
<rect width="2400" height="1680" fill="#f3f6f8"/>
<rect width="2400" height="940" fill="#09192b"/>''')

navy, gray, white, muted, sky, teal, purple, amber = '#14293a', '#496074', '#edf6fa', '#adc5d8', '#65e3d5', '#008c84', '#7b4bb7', '#d4631e'


def text(x, y, s, size=24, color=navy, weight=500, anchor='start'):
    svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" font-weight="{weight}" font-size="{size}">{s}</text>')


def line(x, y, x2, y2, color, w=1.5, dash=''):
    d = f' stroke-dasharray="{dash}"' if dash else ''
    svg.append(f'<path d="M{x:.1f} {y:.1f} L{x2:.1f} {y2:.1f}" fill="none" stroke="{color}" stroke-width="{w}"{d}/>')


# Header
text(90, 68, 'GARDEN HOSE LAMINAR JET     /     BODY-FITTED AXISYMMETRIC CFD', 24, sky, 650)
text(90, 146, '36 mm S-curve expansion to 8 mm jet', 62, white, 700)
text(2310, 82, '6 L/min  ·  1/6-power turbulent inlet  ·  48,378 triangles', 30, white, 600, 'end')
text(2310, 132, '0.21% reverse flow (0.00% w/ spokes)  ·  Δp 2.39 kPa  ·  0.28% max flux error', 25, muted, 500, 'end')
line(90, 180, 2310, 180, '#243e57', 2.5)

# Top panel: FULL isotropic section from hose inlet (-111.9) to nozzle lip (+75.6) = 187.5 mm
xmin_f, xmax_f = -111.9, 75.6
s_full = 8.75   # 187.5 * 8.75 = 1640.6 px wide, 66.8 * 8.75 = 584.5 px tall
px0 = 382.0
py_mid = 528.0
X = lambda x: px0 + (x - xmin_f) * s_full
Y = lambda y: py_mid - y * s_full

png_full, rmax_f = rasterize(fine, xmin_f, xmax_f, vmax=2.2, v0=0.014, factor=18, draw_shells=True)
uri_full = base64.b64encode(png_full).decode()
fw = (xmax_f - xmin_f) * s_full
fh = (2 * rmax_f) * s_full

# Subtle grid behind full section
for gx in np.arange(px0, px0 + fw + 1, 87.5):
    line(gx, py_mid - fh / 2, gx, py_mid + fh / 2, '#10263c', 1.2)
for gy in np.linspace(py_mid - fh / 2, py_mid + fh / 2, 9):
    line(px0, gy, px0 + fw, gy, '#10263c', 1.2)

svg.append(f'<image x="{px0:.2f}" y="{py_mid - fh / 2:.2f}" width="{fw:.2f}" height="{fh:.2f}" preserveAspectRatio="none" xlink:href="data:image/png;base64,{uri_full}"/>')

for path in streamlines(fine, xmin_f, xmax_f):
    for sign in (1, -1):
        pts = ' '.join(f'{X(x):.1f},{Y(sign * y):.1f}' for x, y in path)
        svg.append(f'<polyline points="{pts}" stroke="white" stroke-width="1.6" opacity="0.56" fill="none"/>')

# Zone dividers and labels
for xz in (-65.2, -46.2, -1.2, 0.0, 12.0):
    line(X(xz), Y(30), X(xz), Y(-30), '#d8ebf7', 1.4, '7,5' if xz < 0 else '')
for xz, lbl in [(-88.5, '36 mm S-curve distributor'), (-55.7, 'Foam'), (-23.7, 'Cocktail straws'), (6.0, 'Settle'), (43.0, 'Quintic nozzle')]:
    text(X(xz), 220, lbl, 24, white, 600, 'middle')
    line(X(xz), 232, X(xz), 252, muted, 1.6)

# Left/right inlet & outlet callouts
text(90, 488, 'INLET (18 mm)', 22, muted, 650)
text(90, 536, '0.39 m/s', 40, white, 700)
text(90, 574, '0.50 m/s core', 23, sky, 500)

text(2310, 488, 'OUTLET (8 mm)', 22, muted, 650, 'end')
text(2310, 536, '1.99 m/s', 40, white, 700, 'end')
text(2310, 574, '40 cm ideal arc (45°)', 23, sky, 500, 'end')

# Colorbar & swatches in dark footer
text(90, 845, 'Water speed  /  m/s  (logarithmic scale)', 23, muted, 500)
svg.append('<rect x="90" y="864" width="760" height="18" fill="url(#spd)"/>')
for v in [0, 0.035, 0.1, 0.4, 1.0, 2.2]:
    vx = 90 + 760 * scale(v, vmax=2.2, v0=0.014)
    line(vx, 882, vx, 892, muted, 1.5)
    text(vx, 920, f'{v:g}', 22, white, 500, 'middle')

svg.append('<rect x="970" y="858" width="28" height="20" rx="4" fill="#c67c4a" stroke="#f6d0aa" stroke-width="1.5"/>')
text(1012, 875, 'Annular distributor (36 mm C2 S-curve)', 23, white, 500)
svg.append('<rect x="1550" y="858" width="28" height="20" rx="4" fill="#346288" stroke="#96caec" stroke-width="1.5"/>')
text(1592, 875, 'Matched outer hull (36.1° max)', 23, white, 500)
text(970, 916, 'Flow split across the three passages: 11.5% / 31.1% / 57.5%  ·  0.21% reverse flow (0.00% with spoke drag).', 22, muted, 500)

# Bottom row: 3 crisp quantitative charts on light canvas (Entering foam | End of straws | Nozzle lip)
y0, ch = 1525, 360
cw = 630
xs_chart = [155, 925, 1695]

# Chart 1: Entering the foam (x = -64.0 mm)
x0 = xs_chart[0]
text(x0 - 65, 1020, '1. Entering the foam', 36, navy, 700)
text(x0 - 65, 1062, 'Axial speed  /  mm/s  (x = −64 mm)', 23, gray, 500)
for j in range(5):
    y = y0 - j * ch / 4
    line(x0, y, x0 + cw, y, '#c7d6de', 1.4)
    text(x0 - 16, y + 7, f'{j * 20}', 21, gray, 500, 'end')
for j in range(6):
    x = x0 + j * cw / 5
    text(x, y0 + 34, f'{j * 20}%', 21, gray, 500, 'middle')
y_ref = y0 - ch * 35.4 / 80.0
line(x0, y_ref, x0 + cw, y_ref, '#7c93a5', 1.8, '7,6')
text(x0 + cw - 8, 1184, 'Dashed: 35.4 mm/s uniform mean', 19, gray, 500, 'end')
for d, col, w, dash, lbl, ly in [
    (parab, purple, 4.2, '9,6', 'Parabolic core (2×): peak 64.5 mm/s', 1112),
    (fine, teal, 5.0, '', 'Turbulent inlet: peak 46.0 mm/s (CV 27.5%)', 1148),
]:
    r, u, _, _ = profile(d, -64.0)
    pts = ' '.join(f'{x0 + cw * rx / r[-1]:.1f},{y0 - ch * max(0, ux * 1000) / 80:.1f}' for rx, ux in zip(r, u))
    da = f' stroke-dasharray="{dash}"' if dash else ''
    svg.append(f'<polyline points="{pts}" stroke="{col}" stroke-width="{w}"{da} fill="none" stroke-linejoin="round"/>')
    text(x0 + cw - 8, ly, lbl, 20, col, 650, 'end')
text(x0 + cw / 2, y0 + 76, 'Radius from center to wall', 22, gray, 500, 'middle')

# Chart 2: At the end of the cocktail straws (x = -1.2 mm)
x1 = xs_chart[1]
text(x1 - 65, 1020, '2. End of the straws', 36, navy, 700)
text(x1 - 65, 1062, 'Axial speed  /  mm/s  (x = −1.2 mm)', 23, gray, 500)
for j in range(6):
    y = y0 - j * ch / 5
    line(x1, y, x1 + cw, y, '#c7d6de', 1.4)
    text(x1 - 16, y + 7, f'{j * 10}', 21, gray, 500, 'end')
for j in range(6):
    x = x1 + j * cw / 5
    text(x, y0 + 34, f'{j * 20}%', 21, gray, 500, 'middle')
for d, col, w, dash, lbl, ly in [
    (nofoam, amber, 4.2, '9,6', 'No foam: 0.70% inner-90% CV', 1112),
    (fine, teal, 5.0, '', 'With 19 mm foam: 0.28% CV', 1148),
]:
    r, u, _, _ = profile(d, -1.2)
    pts = ' '.join(f'{x1 + cw * rx / r[-1]:.1f},{y0 - ch * max(0, ux * 1000) / 50:.1f}' for rx, ux in zip(r, u))
    da = f' stroke-dasharray="{dash}"' if dash else ''
    svg.append(f'<polyline points="{pts}" stroke="{col}" stroke-width="{w}"{da} fill="none" stroke-linejoin="round"/>')
    text(x1 + cw - 8, ly, lbl, 20, col, 650, 'end')
text(x1 + cw / 2, y0 + 76, 'Radius from center to sleeve wall', 22, gray, 500, 'middle')

# Chart 3: At the 8 mm nozzle lip (x = 75.6 mm)
x2 = xs_chart[2]
text(x2 - 65, 1020, '3. At the 8 mm nozzle lip', 36, navy, 700)
text(x2 - 65, 1062, 'Axial speed  /  m/s  (x = 75.6 mm)', 23, gray, 500)
for j in range(6):
    y = y0 - j * ch / 5
    line(x2, y, x2 + cw, y, '#c7d6de', 1.4)
    text(x2 - 16, y + 7, f'{j * 0.5:g}', 21, gray, 500, 'end')
for j in range(6):
    x = x2 + j * cw / 5
    text(x, y0 + 34, f'{j * 20}%', 21, gray, 500, 'middle')
r, u, _, _ = profile(fine, 75.6)
pts = ' '.join(f'{x2 + cw * rx / r[-1]:.1f},{y0 - ch * max(0, ux) / 2.5:.1f}' for rx, ux in zip(r, u))
svg.append(f'<polyline points="{pts}" stroke="{teal}" stroke-width="5.2" fill="none" stroke-linejoin="round"/>')
text(x2 + cw - 8, 1112, 'Mean 1.99 m/s  ·  core 2.11 m/s', 20, teal, 650, 'end')
text(x2 + cw - 8, 1148, '0.08% inner-90% CV  ·  Re ≈ 15,850', 20, gray, 600, 'end')
text(x2 + cw / 2, y0 + 76, 'Radius from center to exit lip', 22, gray, 500, 'middle')

# Clean bottom footer
line(90, 1620, 2310, 1620, '#c7d6de', 1.5)
text(90, 1656, 'Foam and cocktail straws are modeled as porous resistance zones; the four radial spokes, 3D turbulence, and free-jet breakup in air are not resolved.', 22, gray, 500)
text(2310, 1656, 'Water 998.2 kg/m³', 22, navy, 600, 'end')

svg.append('</svg>')
Path('flow.svg').write_text('\n'.join(svg))
print('Wrote simulation/flow.svg')
