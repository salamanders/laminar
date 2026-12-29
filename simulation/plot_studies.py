"""High-resolution 4-panel SVG + PNG diagnostic figure for the extended laminar-jet CFD studies."""
import csv
import subprocess
from pathlib import Path
import numpy as np


def load_csv(path: Path):
    with path.open() as f:
        return list(csv.DictReader(f))


def build_figure(sim_dir: Path):
    bucket = load_csv(sim_dir / 'bucket_head_results.csv')
    swirl = load_csv(sim_dir / 'swirl_bl_results.csv')
    grid_rows = load_csv(sim_dir / 'grid_dns_results.csv')
    hose_rows = load_csv(sim_dir / 'hose3d_results.csv')
    lip_rows = load_csv(sim_dir / 'lip_vof_results.csv')

    grid_np = np.load(sim_dir / 'grid_dns_profiles.npz')
    hose_np = np.load(sim_dir / 'hose3d_profiles.npz')
    lip_np = np.load(sim_dir / 'lip_vof_profiles.npz')

    W, H = 2400, 1720
    navy, dark_bg, card_bg = '#14293a', '#09192b', '#ffffff'
    gray, muted, white = '#496074', '#adc5d8', '#edf6fa'
    sky, teal, amber, purple, coral, green = '#65e3d5', '#008c84', '#d4631e', '#7b4bb7', '#e03e52', '#2b9348'

    svg = [f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>Garden hose laminar jet — Multi-fidelity CFD &amp; Gyroid/Grid/Lip DNS Studies</title>
<style>text{{font-family:'Avenir Next','Segoe UI',Helvetica,Arial,sans-serif}}</style>
<rect width="{W}" height="{H}" fill="#eef3f7"/>
<rect width="{W}" height="215" fill="{dark_bg}"/>''']

    def esc(s):
        return (str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;'))

    def text(x, y, s, size=22, color=navy, weight=500, anchor='start'):
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" '
                   f'font-weight="{weight}" font-size="{size}">{esc(s)}</text>')

    def line(x1, y1, x2, y2, color='#cbd8e1', w=1.5, dash=''):
        d = f' stroke-dasharray="{dash}"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f} L{x2:.1f} {y2:.1f}" fill="none" stroke="{color}" stroke-width="{w}"{d}/>')

    def card(x, y, w, h, title_s, sub_s):
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="16" fill="{card_bg}" stroke="#d3dfe7" stroke-width="2"/>')
        text(x + 36, y + 52, title_s, 31, navy, 700)
        text(x + 36, y + 88, sub_s, 21, gray, 500)

    # Header
    text(72, 66, 'GARDEN HOSE LAMINAR JET   /   EXTENDED 3D, DNS & SHARP-VOF PHYSICS CAMPAIGN', 23, sky, 650)
    text(72, 136, 'Where simulation changes CAD — and where baseline already wins', 54, white, 700)
    text(72, 182, 'OpenFOAM v1912 (pimpleFoam DNS · simpleFoam 3D Gyroid/Hose · interIsoFoam VOF) + 7.2 µm BL-graded Swirl FEM', 23, muted, 500)

    # 2x2 Cards
    # =========================================================================
    # PANEL 1 (Top-Left): Discrete Straw + Wall-Gap + Retaining-Grid Wake DNS
    # =========================================================================
    cx, cy, cw, ch = 60, 250, 1110, 675
    card(cx, cy, cw, ch,
         '1. Straw Wall-Gap & Retaining-Grid Micro-Wake DNS',
         'Time-averaged speed entering contraction (x = settle_h) & 3D crossed-grid unsteadiness')

    px0, py0, pw, ph = cx + 100, cy + 560, 520, 390
    ymax1 = 80.0
    for j in range(5):
        yv = py0 - j * ph / 4
        line(px0, yv, px0 + pw, yv, '#dce6ed', 1.4)
        text(px0 - 14, yv + 7, f'{int(j * ymax1 / 4)}', 19, gray, 500, 'end')
    for j in range(6):
        xv = px0 + j * pw / 5
        text(xv, py0 + 32, f'{j * 20}%', 19, gray, 500, 'middle')
    text(px0 + pw / 2, py0 + 70, 'Radius r / 30 mm entering contraction', 20, gray, 600, 'middle')
    text(px0 - 60, py0 - ph - 16, 'Axial speed (mm/s)', 19, gray, 600)

    y_mean_line = py0 - ph * (35.37 / ymax1)
    line(px0, y_mean_line, px0 + pw, y_mean_line, '#8ea4b5', 1.8, '7,5')

    series_g = [
        ('G0_baseline_49pct_open_wallgap', coral, 4.2, '', 'G0 Baseline (49% grid + 1.8 mm wall gap)'),
        ('G1_wall_gap_blocker_49pct',      amber, 3.8, '8,5', 'G1 + Outer sleeve wall-gap blocker'),
        ('G2_open63pct_grid_plus_blocker', teal,  4.8, '', 'G2 63%-open grid (2.3/0.6 mm) + blocker'),
        ('G3_settle20mm_plus_blocker',     purple, 3.4, '4,4', 'G3 20 mm settle + blocker'),
    ]
    for idx_s, (tag, col, lw, dash, lbl) in enumerate(series_g):
        if f'{tag}_r_set' in grid_np:
            rs = grid_np[f'{tag}_r_set'] / 0.030
            us = np.clip(grid_np[f'{tag}_ux_set'] * 1000.0, 0.0, ymax1 * 1.15)
            pts = ' '.join(f'{px0 + pw * rx:.1f},{py0 - ph * min(1.12, ux / ymax1):.1f}' for rx, ux in zip(rs, us))
            da = f' stroke-dasharray="{dash}"' if dash else ''
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="{lw}"{da} stroke-linejoin="round"/>')

    # Right sub-chart inside Panel 1: 3D Crossed-Grid Fluctuation Decay Tu(x)
    qx0, qy0, qw, qh = cx + 700, cy + 415, 360, 215
    text(qx0, qy0 - qh - 38, '3D Crossed-Grid Unsteadiness Tu(x)', 21, navy, 650)
    svg.append(f'<line x1="{qx0}" y1="{qy0 - qh - 16}" x2="{qx0 + 26}" y2="{qy0 - qh - 16}" stroke="{coral}" stroke-width="4.2"/>')
    text(qx0 + 33, qy0 - qh - 10, '49% open', 16, coral, 700)
    svg.append(f'<line x1="{qx0 + 145}" y1="{qy0 - qh - 16}" x2="{qx0 + 171}" y2="{qy0 - qh - 16}" stroke="{teal}" stroke-width="4.2"/>')
    text(qx0 + 178, qy0 - qh - 10, '63% open (2.3/0.6)', 16, teal, 700)
    tu_max = 6.0
    for j in range(4):
        yv = qy0 - j * qh / 3
        line(qx0, yv, qx0 + qw, yv, '#dce6ed', 1.3)
        text(qx0 - 10, yv + 6, f'{j * 2}%', 18, gray, 500, 'end')
    for xm in (3, 6, 9, 12, 15, 18):
        xv = qx0 + qw * ((xm - 2.0) / 17.0)
        text(xv, qy0 + 28, f'{xm}', 18, gray, 500, 'middle')
    text(qx0 + qw / 2, qy0 + 58, 'Settling distance x (mm)', 19, gray, 600, 'middle')
    x12 = qx0 + qw * ((12.0 - 2.0) / 17.0)
    line(x12, qy0, x12, qy0 - qh, '#7c93a5', 1.6, '5,4')
    text(x12 + 6, qy0 - qh + 18, '12 mm base', 16, gray, 600)

    for tag3, col in [
        ('G0_3D_crossed_49pct', coral),
        ('G2_3D_crossed_63pct', teal),
    ]:
        if f'{tag3}_stations_mm' in grid_np:
            xs = grid_np[f'{tag3}_stations_mm']
            tus = grid_np[f'{tag3}_tu']
            pts = ' '.join(f'{qx0 + qw * ((x - 2.0) / 17.0):.1f},{qy0 - qh * min(1.02, t / tu_max):.1f}'
                           for x, t in zip(xs, tus) if x <= 19.0)
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{col}" stroke-width="4.2" stroke-linejoin="round"/>')

    # Legend box at bottom-right of Panel 1
    ly = cy + 508
    for tag, col, lw, dash, lbl in series_g:
        da = f' stroke-dasharray="{dash}"' if dash else ''
        svg.append(f'<line x1="{qx0 - 25}" y1="{ly - 7}" x2="{qx0 + 8}" y2="{ly - 7}" stroke="{col}" stroke-width="{lw}"{da}/>')
        text(qx0 + 18, ly, lbl, 18, navy, 600)
        ly += 32

    # =========================================================================
    # PANEL 2 (Top-Right): 3D Curved Hose, 4-Spoke & Pore-Resolved Gyroid TPMS
    # =========================================================================
    cx2, cy2 = 1230, 250
    card(cx2, cy2, cw, ch,
         '2. 3D Curved Hose & Pore-Resolved Gyroid TPMS (H0–H4)',
         'Non-uniformity & quadrant skew entering straws (x = −46.6 mm) vs. head loss Δp')

    bx0, by0, bw, bh = cx2 + 95, cy2 + 545, 955, 355
    h_map = {r['case']: r for r in hose_rows}
    h_order = [
        ('H0_straight_4spoke_19mm_foam',       'H0 Straight\n+ 19 mm Foam', '#5c7cfa'),
        ('H1_curved90_4spoke_19mm_foam',       'H1 90° Hose\n+ 19 mm Foam', teal),
        ('H2_curved90_4spoke_nofoam',          'H2 90° Hose\nNo Foam',      amber),
        ('H3_curved90_cone_gyroid_10foam',     'H3 Cone Gyroid\n+ 10 mm Foam', coral),
        ('H4_curved90_postvane_gyroid_10foam', 'H4 Post-Vane\nGyroid + 10 Foam', purple),
    ]
    ymax2 = 24.0  # Zoom to 0..24% so H0/H1/H3/H4 differences are crystal clear; clip H2 off-scale with break badge

    for j in range(5):
        yv = by0 - j * bh / 4
        line(bx0, yv, bx0 + bw, yv, '#dce6ed', 1.4)
        text(bx0 - 12, yv + 6, f'{j * 6}%', 19, gray, 500, 'end')

    slot_w = bw / len(h_order)
    for idx_h, (hk, hlbl, hcol) in enumerate(h_order):
        if hk not in h_map:
            continue
        r_h = h_map[hk]
        xc = bx0 + (idx_h + 0.5) * slot_w
        vals_bar = [
            (float(r_h['straw_in_CV_pct']), teal, 'CV'),
            (float(r_h['straw_in_quad_skew_pct']), amber, 'Skew'),
            (float(r_h['straw_in_crossflow_pct']), purple, 'Cross'),
        ]
        for b_i, (val, bcol, _) in enumerate(vals_bar):
            bar_w = 38
            bx_i = xc - 60 + b_i * 42
            clipped = val > ymax2
            bar_h = bh * (1.0 if clipped else max(0.0, val) / ymax2)
            svg.append(f'<rect x="{bx_i:.1f}" y="{by0 - bar_h:.1f}" width="{bar_w}" height="{bar_h:.1f}" rx="4" fill="{bcol}"/>')
            if clipped:
                # White diagonal scale-break slash across clipped H2 bar
                yb = by0 - bar_h + 22
                line(bx_i - 2, yb + 6, bx_i + bar_w + 2, yb - 6, '#ffffff', 3.4)
                text(bx_i + bar_w / 2, by0 - bar_h - 10, f'{val:.0f}%↑', 15.5, bcol, 700, 'middle')
            else:
                text(bx_i + bar_w / 2, by0 - bar_h - 8, f'{val:.1f}', 16, bcol, 700, 'middle')

        parts_lbl = hlbl.split('\n')
        text(xc, by0 + 28, parts_lbl[0], 18, navy, 700, 'middle')
        text(xc, by0 + 50, parts_lbl[1], 17, gray, 500, 'middle')
        text(xc, by0 + 76, f"Δp {float(r_h['dp_throat_to_lip_Pa']):.0f} Pa", 17, coral if float(r_h['dp_throat_to_lip_Pa']) > 2700 else navy, 650, 'middle')
        text(xc, by0 + 98, f"Stag {float(r_h['stagnant_bubble_risk_pct']):.1f}%", 16, gray, 500, 'middle')

    # Legend for Panel 2 bars
    for li, (lcol, ltxt) in enumerate([
        (teal, 'Straw-inlet Spatial CV (%)'),
        (amber, '90°-Hose Quadrant Skew (%)'),
        (purple, 'Transverse / Helical Cross-flow (%)'),
    ]):
        lx = bx0 + 15 + li * 315
        svg.append(f'<rect x="{lx}" y="{cy2 + 118}" width="22" height="16" rx="3" fill="{lcol}"/>')
        text(lx + 30, cy2 + 132, ltxt, 18, navy, 600)

    # =========================================================================
    # PANEL 3 (Bottom-Left): Sharp-VOF Exit Lip Wetting & Free-Jet Relaxation
    # =========================================================================
    cx3, cy3 = 60, 975
    card(cx3, cy3, cw, ch,
         '3. Sharp-VOF Exit Lip Wetting & Boundary-Layer Relaxation',
         'OpenFOAM interIsoFoam (~28 µm lip mesh): surface speed relaxation u_surf / u_axis & rim creep')

    vx0, vy0, vw, vh = cx3 + 100, cy3 + 560, 530, 390
    for j in range(5):
        yv = vy0 - j * vh / 4
        line(vx0, yv, vx0 + vw, yv, '#dce6ed', 1.4)
        text(vx0 - 12, yv + 6, f'{0.35 + 0.15 * j:.2f}', 19, gray, 500, 'end')
    for xm in (0, 10, 20, 30, 40, 48):
        xv = vx0 + vw * (xm / 48.0)
        text(xv, vy0 + 32, f'{xm}', 19, gray, 500, 'middle')
    text(vx0 + vw / 2, vy0 + 70, 'Distance downstream of nozzle exit lip (mm)', 20, gray, 600, 'middle')
    text(vx0 - 65, vy0 - vh - 16, 'u_surface / u_centerline', 19, gray, 600)

    y80 = vy0 - vh * ((0.80 - 0.35) / 0.60)
    line(vx0, y80, vx0 + vw, y80, '#8ea4b5', 1.8, '6,5')
    text(vx0 + 14, y80 - 10, '80% surface-speed recovery (L80)', 17, gray, 600, 'start')

    vof_series = [
        ('L0_base_land1p6_flat0p65_petg75',   coral,  4.4, '',    'L0 Baseline: 1.6 mm land, 0.65 mm flat (75°)'),
        ('L1_bevel45_land0p4_rim0p22_petg75', teal,   4.6, '',    'L1 45° Bevel: 0.4 mm land, 0.22 mm rim (75°)'),
        ('L2_zeroland_rim0p22_petg75',        purple, 3.8, '8,5', 'L2 Zero-land: 0.0 mm land, 0.22 mm rim (75°)'),
    ]
    for vtag, vcol, vlw, vdash, _ in vof_series:
        if f'{vtag}_x_mm' in lip_np:
            xs = lip_np[f'{vtag}_x_mm']
            urs = np.clip(lip_np[f'{vtag}_u_ratio'], 0.35, 0.96)
            pts = ' '.join(f'{vx0 + vw * (x / 48.0):.1f},{vy0 - vh * ((u - 0.35) / 0.60):.1f}' for x, u in zip(xs, urs) if x <= 48.0)
            da = f' stroke-dasharray="{vdash}"' if vdash else ''
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{vcol}" stroke-width="{vlw}"{da} stroke-linejoin="round"/>')

    # Right summary table inside Panel 3: Meniscus Wetting Creep & Relaxation Summary
    tx0, ty0 = cx3 + 662, cy3 + 185
    text(tx0, ty0, 'Meniscus Rim Creep & Relaxation', 21, navy, 700)
    lip_map = {r['case']: r for r in lip_rows}
    ty = ty0 + 38
    for ltag, lshort, lcol in [
        ('L0_base_land1p6_flat0p65_petg75',   'L0 Flat 0.65 mm (6 L/m, 75°)', coral),
        ('L0_wet_land1p6_flat0p65_scuffed35', 'L0 Flat 0.65 mm (3 L/m, 35° wet)', amber),
        ('L1_bevel45_land0p4_rim0p22_petg75', 'L1 Bevel 0.22 mm (6 L/m, 75°)', teal),
        ('L1_wet_land0p4_rim0p22_scuffed35',  'L1 Bevel 0.22 mm (3 L/m, 35° wet)', green),
        ('L2_zeroland_rim0p22_petg75',        'L2 Zero-land 0.22 (6 L/m, 75°)', purple),
    ]:
        if ltag not in lip_map:
            continue
        rl = lip_map[ltag]
        svg.append(f'<rect x="{tx0}" y="{ty - 20}" width="414" height="72" rx="8" fill="#f5f8fa" stroke="#dde6ed"/>')
        text(tx0 + 14, ty + 4, lshort, 18, lcol, 700)
        l_rec = float(rl.get('relax_L80_mm', rl.get('relax_L95_mm', 0.0)))
        rip = float(rl['surface_ripple_rms_um'])
        text(tx0 + 14, ty + 34,
             f"Creep: {float(rl['wetting_creep_um']):.1f} µm  ·  L80: {l_rec:.1f} mm  ·  Ripple: {rip:.1f} µm",
             16.5, navy, 550)
        ty += 84

    # =========================================================================
    # PANEL 4 (Bottom-Right): Gravity-Bucket Operating Curve & Foam Sensitivity
    # =========================================================================
    cx4, cy4 = 1230, 975
    card(cx4, cy4, cw, ch,
         '4. Gravity-Bucket Operating Curve & Swirl / Land BL Summary',
         'Equilibrium discharge & 45° arc range vs. bucket water height (5/8″ garden hose + nozzle CFD)')

    gx0, gy0, gw, gh = cx4 + 100, cy4 + 560, 530, 390
    qmax4 = 12.0
    for j in range(5):
        yv = gy0 - j * gh / 4
        line(gx0, yv, gx0 + gw, yv, '#dce6ed', 1.4)
        text(gx0 - 12, yv + 6, f'{j * 3}', 19, gray, 500, 'end')
    heads_ticks = [0.25, 0.50, 0.75, 1.00, 1.20]
    for hm in heads_ticks:
        xv = gx0 + gw * ((hm - 0.20) / 1.05)
        text(xv, gy0 + 32, f'{hm:.2f}', 19, gray, 500, 'middle')
    text(gx0 + gw / 2, gy0 + 70, 'Bucket water surface height above nozzle (m)', 20, gray, 600, 'middle')
    text(gx0 - 65, gy0 - gh - 16, 'Flow rate (L/min)', 19, gray, 600)

    # Target 6 L/min dashed line
    y6 = gy0 - gh * (6.0 / qmax4)
    line(gx0, y6, gx0 + gw, y6, '#8ea4b5', 1.6, '6,5')
    text(gx0 + gw - 10, y6 + 22, '6.0 L/min design point (~40 cm arc)', 17, gray, 600, 'end')

    b_series = [
        ('1e-07', '1.5', teal,   4.8, '',    '1.5 m hose · K = 10⁻⁷ m² (20 PPI)'),
        ('1e-08', '1.5', coral,  3.8, '8,5', '1.5 m hose · K = 10⁻⁸ m² (10× tighter)'),
        ('1e-07', '3.0', purple, 4.0, '',    '3.0 m hose · K = 10⁻⁷ m²'),
    ]
    for fk_s, hl_s, bcol, blw, bdash, _ in b_series:
        sub = [r for r in bucket if r['foam_K_m2'] == fk_s and float(r['hose_len_m']) == float(hl_s)]
        sub.sort(key=lambda r: float(r['bucket_head_m']))
        if sub:
            pts = ' '.join(f"{gx0 + gw * ((float(r['bucket_head_m']) - 0.20) / 1.05):.1f},"
                           f"{gy0 - gh * min(1.05, float(r['flow_L_min']) / qmax4):.1f}" for r in sub)
            da = f' stroke-dasharray="{bdash}"' if bdash else ''
            svg.append(f'<polyline points="{pts}" fill="none" stroke="{bcol}" stroke-width="{blw}"{da} stroke-linejoin="round"/>')

    # Right summary callouts inside Panel 4
    sx0, sy0 = cx4 + 665, cy4 + 175
    for _, _, bcol, blw, bdash, blbl in b_series:
        da = f' stroke-dasharray="{bdash}"' if bdash else ''
        svg.append(f'<line x1="{sx0}" y1="{sy0 - 7}" x2="{sx0 + 34}" y2="{sy0 - 7}" stroke="{bcol}" stroke-width="{blw}"{da}/>')
        text(sx0 + 44, sy0, blbl, 18, navy, 600)
        sy0 += 34

    sw_map = {r['case']: r for r in swirl}
    d_base = sw_map.get('baseline_bl_graded', {})
    d_l04 = sw_map.get('land_0p4mm', {})
    d_l00 = sw_map.get('land_0p0mm', {})
    sy0 += 18
    box_items = [
        ('Foam K Insensitivity',
         '10× tighter foam (10⁻⁸ vs 10⁻⁷ m²) shifts flow at 0.4 m head by < 1.5% (6.90 vs 6.99 L/min). Hose length matters 6× more.'),
        ('Swirl Attenuation',
         '4-spoke distributor + foam + 45 mm straws kill S_in = 0.25 swirl to < 0.001% before 7.5× contraction spin-up.'),
        ('Exit Land BL Thinning',
         f"Trimming land_h 1.6 → 0.4 → 0.0 mm thins δ* from {d_base.get('delta_star_um','104.5')} → {d_l04.get('delta_star_um','97.5')} → {d_l00.get('delta_star_um','95.0')} µm."),
    ]
    for btitle, bbody in box_items:
        svg.append(f'<rect x="{sx0}" y="{sy0}" width="410" height="106" rx="10" fill="#f5f8fa" stroke="#dde6ed"/>')
        text(sx0 + 16, sy0 + 28, btitle, 19, teal, 700)
        # Wrap bbody into 2 lines ~48 chars
        words = bbody.split()
        lines_w, cur = [], ''
        for wd in words:
            if len(cur) + len(wd) + 1 > 48:
                lines_w.append(cur)
                cur = wd
            else:
                cur = f'{cur} {wd}'.strip()
        if cur:
            lines_w.append(cur)
        for li_w, lw_s in enumerate(lines_w[:3]):
            text(sx0 + 16, sy0 + 54 + li_w * 22, lw_s, 16.5, navy, 500)
        sy0 += 118

    svg.append('</svg>')
    svg_path = sim_dir / 'studies.svg'
    png_path = sim_dir / 'studies.png'
    svg_path.write_text('\n'.join(svg))
    subprocess.run(['rsvg-convert', '-w', str(W), '-h', str(H), str(svg_path), '-o', str(png_path)], check=True)
    print(f'Wrote {svg_path} and {png_path}', flush=True)


if __name__ == '__main__':
    build_figure(Path(__file__).resolve().parent)
