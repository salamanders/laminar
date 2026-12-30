"""Render plain-English visual comparison for the compactness & size-reduction CFD study.

Reads:
  - simulation/compact_fem_results.csv
  - simulation/compact_dns_results.csv
  - simulation/compact_hose3d_results.csv
  - Solved 3D OpenFOAM fields in /tmp/laminar_cfd/compact/hose3d_compact/*

Outputs:
  - simulation/compact_study.svg
  - simulation/compact_study.png (2400 x 1740)
"""
import base64
import csv
import io
import math
import subprocess
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

from flow import guide_f
from of_io import read_cell_centres, read_internal_vector, list_time_dirs

CFD_COMPACT = Path('/tmp/laminar_cfd/compact/hose3d_compact')


def make_cmap(stops):
    ts = np.array([s[0] for s in stops], dtype=np.float64)
    cols = np.array([
        [int(s[1][1:3], 16), int(s[1][3:5], 16), int(s[1][5:7], 16)]
        for s in stops
    ], dtype=np.float64)
    u = np.linspace(0.0, 1.0, 256)
    lut = np.column_stack([np.interp(u, ts, cols[:, k]) for k in range(3)])
    return np.clip(lut, 0, 255).astype(np.uint8)


CMAP_DIV = make_cmap([
    (0.00, '#10315c'),
    (0.28, '#1f77a8'),
    (0.50, '#5fd1bf'),
    (0.74, '#f7d85e'),
    (1.00, '#e84c3d'),
])


def to_data_uri(rgba: np.ndarray) -> str:
    buf = io.BytesIO()
    Image.fromarray(rgba, mode='RGBA').save(buf, format='PNG', optimize=True)
    return 'data:image/png;base64,' + base64.b64encode(buf.getvalue()).decode('ascii')


def apply_lut(val: np.ndarray, vmin: float, vmax: float, lut: np.ndarray, mask: np.ndarray = None,
              bg_rgb=(9, 25, 43), bg_alpha=0) -> np.ndarray:
    t = np.clip((val - vmin) / max(1e-12, vmax - vmin), 0.0, 1.0)
    idx = np.round(t * 255).astype(np.int32)
    rgb = lut[idx]
    rgba = np.empty((val.shape[0], val.shape[1], 4), dtype=np.uint8)
    rgba[:, :, :3] = rgb
    rgba[:, :, 3] = 255
    if mask is not None:
        rgba[~mask, 0] = bg_rgb[0]
        rgba[~mask, 1] = bg_rgb[1]
        rgba[~mask, 2] = bg_rgb[2]
        rgba[~mask, 3] = bg_alpha
    return rgba


def sample_disk_norm(case_dir: Path, flow_r: float, x0_mm: float, dx_mm=1.8, n_px=240):
    """Sample normalized axial velocity u_x / <u_x> across bore at x = x0_mm."""
    C = read_cell_centres(case_dir)
    valid_snaps = [(tv, td) for tv, td in list_time_dirs(case_dir, t_min=1.0)
                   if (td / 'U').exists()]
    _, t_dir = valid_snaps[-1]
    U = read_internal_vector(t_dir / 'U', len(C))
    xm, ym, zm = C[:, 0] * 1000.0, C[:, 1] * 1000.0, C[:, 2] * 1000.0
    sel = (np.abs(xm - x0_mm) <= dx_mm) & (np.hypot(ym, zm) <= flow_r + 0.3)
    pts = np.column_stack([zm[sel], ym[sel]])
    ux = U[sel, 0]
    rs = np.hypot(ym[sel], zm[sel])
    u_ref = float(np.mean(ux[rs <= 0.88 * flow_r]))
    norm_u = ux / max(1e-9, u_ref)
    tree = cKDTree(pts)

    lim = flow_r * 1.02
    gs = np.linspace(-lim, lim, n_px)
    ZZ, YY = np.meshgrid(gs, gs[::-1])
    qpts = np.column_stack([ZZ.ravel(), YY.ravel()])
    dists, idxs = tree.query(qpts, k=4)
    w = 1.0 / np.maximum(dists, 0.12)**2
    fld = (np.sum(w * norm_u[idxs], axis=1) / np.sum(w, axis=1)).reshape(n_px, n_px)
    disk = np.hypot(ZZ, YY) <= flow_r * 0.96
    rgba = apply_lut(fld, 0.82, 1.18, CMAP_DIV, mask=disk, bg_rgb=(9, 25, 43), bg_alpha=0)
    return to_data_uri(rgba)


def load_csv(path: Path):
    with path.open() as f:
        rows = list(csv.DictReader(f))
    out = {}
    for r in rows:
        d = {}
        for k, v in r.items():
            try:
                d[k] = float(v)
            except ValueError:
                d[k] = v
        out[r['case']] = d
    return out


def build_silhouette_polys(flow_r, expand_h, gyroid_h, foam_h, cut_len, settle_h, nozzle_h,
                           collar_od, slim_shell=False):
    """Return exact 1:1 mm longitudinal half-section coordinates aligned with tip at x=0."""
    land_h = 0.4
    x_noz0 = -(nozzle_h + land_h)
    x_grid1 = x_noz0 - settle_h
    x_grid0 = x_grid1 - 1.2
    x_straw0 = x_grid0 - cut_len
    x_foam0 = x_straw0 - foam_h
    x_gyr0 = x_foam0 - gyroid_h
    bevel_ax = 4.2 if slim_shell else 4.7
    x_exp1 = x_gyr0 - bevel_ax
    x_exp0 = x_exp1 - expand_h
    x_hose0 = x_exp0 - (6.0 + 12.6)

    wall = 3.2 if slim_shell else 4.4
    r_col = 0.5 * collar_od
    r_bar = flow_r + (1.5 if slim_shell else 2.0) + wall

    xs_exp = np.linspace(x_exp0, x_exp1, 24)
    t_e = (xs_exp - x_exp0) / expand_h
    rs_exp = 9.0 + (flow_r - 9.0) * guide_f(t_e)

    xs_noz = np.linspace(x_noz0, -land_h, 28)
    t_n = (xs_noz - x_noz0) / nozzle_h
    s5 = t_n**3 * (10.0 - 15.0 * t_n + 6.0 * t_n**2)
    rs_noz = flow_r - (flow_r - 4.0) * s5

    inner = (
        [(x_hose0, 12.5), (x_hose0 + 12.6, 12.5), (x_hose0 + 12.6, 9.0), (x_exp0, 9.0)]
        + list(zip(xs_exp, rs_exp))
        + [(x_gyr0, flow_r), (x_noz0, flow_r)]
        + list(zip(xs_noz, rs_noz))
        + [(0.0, 4.0)]
    )

    xs_exp_o = np.linspace(x_exp0, x_exp1, 20)
    rs_exp_o = 19.0 + (r_bar - 19.0) * guide_f((xs_exp_o - x_exp0) / expand_h)
    x_col0 = x_grid1 - (17.0 if slim_shell else 23.0)
    x_col1 = x_grid1 + (9.0 if slim_shell else 12.0)
    xs_noz_o = np.linspace(max(x_col1 + (r_col - r_bar), x_noz0), -land_h, 24)
    t_no = np.clip((xs_noz_o - x_noz0) / nozzle_h, 0.0, 1.0)
    s5o = t_no**3 * (10.0 - 15.0 * t_no + 6.0 * t_no**2)
    rs_noz_o = np.maximum(4.25, flow_r - (flow_r - 4.0) * s5o + wall * (1.0 - 0.85 * t_no))

    outer = (
        [(x_hose0, 19.0), (x_exp0, 19.0)]
        + list(zip(xs_exp_o, rs_exp_o))
        + [(x_col0 - (r_col - r_bar), r_bar), (x_col0, r_col), (x_col1, r_col)]
        + list(zip(xs_noz_o, rs_noz_o))
        + [(0.0, 4.25)]
    )
    zones = dict(
        x_hose0=x_hose0, x_exp0=x_exp0, x_gyr0=x_gyr0, x_foam0=x_foam0,
        x_straw0=x_straw0, x_grid0=x_grid0, x_grid1=x_grid1, x_noz0=x_noz0,
        flow_r=flow_r, r_col=r_col
    )
    return inner, outer, zones


def main():
    sim_dir = Path(__file__).resolve().parent
    fem = load_csv(sim_dir / 'compact_fem_results.csv')
    dns = load_csv(sim_dir / 'compact_dns_results.csv')
    h3d = load_csv(sim_dir / 'compact_hose3d_results.csv')

    # Calibrate plastic_cm3 to exact PrusaSlicer 270.6 cm^3 baseline
    vol_cal = 270.6 / h3d['3D_B0_current']['plastic_cm3']
    for row in h3d.values():
        row['cal_cm3'] = round(row['plastic_cm3'] * vol_cal)

    # Sample 4 real 3D post-straw settling slices (x = 0.5 * settle_h)
    u_b0 = sample_disk_norm(CFD_COMPACT / '3D_B0_current', 30.0, 6.0, dx_mm=1.8)
    u_s3 = sample_disk_norm(CFD_COMPACT / '3D_S3_gyroid_straw14', 30.0, 6.0, dx_mm=1.8)
    u_c1 = sample_disk_norm(CFD_COMPACT / '3D_C1_compact_std_r30', 30.0, 4.0, dx_mm=1.8)
    u_w2 = sample_disk_norm(CFD_COMPACT / '3D_W2_narrow20_r24', 24.0, 4.0, dx_mm=1.8)
    cb_div_uri = to_data_uri(apply_lut(np.tile(np.linspace(0, 1, 256)[None, :], (16, 1)), 0, 1, CMAP_DIV))

    W, H = 2400, 1750
    dark_bg, navy, gray, light_bg = '#09192b', '#14293a', '#4d6578', '#eef3f7'
    sky, teal, coral, amber, green, white, muted = '#65e3d5', '#008c84', '#ed553b', '#e68a2e', '#42b883', '#f2f7fa', '#adc5d8'

    svg = [f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>Compactness and size-reduction CFD study for the garden-hose laminar jet</title>
<style>text{{font-family:'Avenir Next','Segoe UI',Helvetica,Arial,sans-serif}}</style>
<rect width="{W}" height="{H}" fill="{light_bg}"/>
<rect width="{W}" height="900" fill="{dark_bg}"/>''']

    def esc(s):
        return str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')

    def txt(x, y, s, size=20, color=white, weight=500, anchor='start'):
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" '
                   f'font-weight="{weight}" font-size="{size}">{esc(s)}</text>')

    def line(x1, y1, x2, y2, color='#5f7a91', w=1.5, dash=''):
        d = f' stroke-dasharray="{dash}"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f} L{x2:.1f} {y2:.1f}" fill="none" stroke="{color}" stroke-width="{w}"{d}/>')

    def rect(x, y, w, h, fill, rx=0, stroke='none', sw=0, opacity=1.0):
        st = f' stroke="{stroke}" stroke-width="{sw}"' if stroke != 'none' else ''
        op = f' fill-opacity="{opacity}"' if opacity < 1.0 else ''
        svg.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}"{op}{st}/>')

    # Header
    txt(60, 52, 'SIZE-REDUCTION STUDY   /   37 FLUID SIMULATIONS ACROSS LENGTH, WIDTH & STRAW CUTS', 20, sky, 700)
    txt(60, 108, 'How much shorter or narrower can we go without hurting the water jet?', 46, white, 700)
    txt(60, 145, 'Tested at 6 L/min under a twisted 90° garden hose (3D OpenFOAM), discrete straw-grid wake solver, and 12 µm wall-skin solver — all ≤ 44.3° support-free', 19.5, muted, 500)

    # =========================================================================
    # TOP LEFT: True-to-Scale Cutaway Silhouettes (4 designs aligned at tip)
    # =========================================================================
    txt(60, 192, '1.  True-to-scale length & width comparison (aligned at 8 mm exit tip →)', 25, white, 700)

    scale_px = 3.55  # pixels per mm horizontally (200 mm = 710 px)
    rs_y = 1.12      # clean radial spacing so all 4 profiles + headers breathe nicely
    tip_px_x = 846.0

    b0, c1, w2, w3 = h3d['3D_B0_current'], h3d['3D_C1_compact_std_r30'], h3d['3D_W2_narrow20_r24'], h3d['3D_W3_narrow30_r21']
    sil_configs = [
        (f"Current Upgraded Baseline  ({b0['total_len_mm']:.0f} × {b0['collar_od_mm']:.0f} mm)",
         f"{b0['cal_cm3']} cm³ plastic  ·  187 straws (45 mm)  ·  66×3 mm O-ring",
         b0, False, '#5ca4db', 306),
        (f"Option A: Shortened Standard-Width  ({c1['total_len_mm']:.0f} × {c1['collar_od_mm']:.0f} mm, −23% length)",
         f"{c1['cal_cm3']} cm³ plastic (−41%)  ·  187 straws (28 mm)  ·  keeps same 66×3 mm O-ring!",
         c1, True, green, 458),
        (f"Option B: 20% Narrower Mini-Jet  ({w2['total_len_mm']:.0f} × {w2['collar_od_mm']:.0f} mm, −29% len, −20% width)",
         f"{w2['cal_cm3']} cm³ plastic (−45%)  ·  only 109 straws (28 mm)  ·  54×3 mm O-ring",
         w2, True, sky, 602),
        (f"Too Aggressive: 30% Narrower + Short  ({w3['total_len_mm']:.0f} × {w3['collar_od_mm']:.0f} mm)",
         f"{w3['cal_cm3']} cm³ plastic  ·  2× faster internal speed triggers 5× grid-wake wobble",
         w3, True, coral, 740),
    ]

    ruler_y = 822
    line(tip_px_x - 200 * scale_px, ruler_y, tip_px_x, ruler_y, '#385570', 2.0)
    for mm_tick in range(0, 201, 25):
        tx_p = tip_px_x - mm_tick * scale_px
        line(tx_p, ruler_y - 6, tx_p, ruler_y + 6, '#5c7d99', 1.8)
        lbl = '0 (exit)' if mm_tick == 0 else f'{mm_tick} mm'
        txt(tx_p, ruler_y + 23, lbl, 14.5, muted, 500, 'middle')

    for title_s, sub_s, row_d, slim_flag, accent_col, yc in sil_configs:
        fr = row_d['flow_r_mm']
        eh = row_d['expand_h_mm']
        gh = row_d['gyroid_h_mm']
        fh = row_d['foam_h_mm']
        cl = row_d['cut_len_mm']
        sh = row_d['settle_h_mm']
        nh = row_d['nozzle_h_mm']
        cod = row_d['collar_od_mm']
        inner, outer, zn = build_silhouette_polys(fr, eh, gh, fh, cl, sh, nh, cod, slim_shell=slim_flag)

        def px_pt(x, r, sgn):
            return tip_px_x + x * scale_px, yc + sgn * r * rs_y

        w_pts = [px_pt(x, r, -1) for x, r in inner] + [px_pt(x, r, +1) for x, r in reversed(inner)]
        svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in w_pts)}" fill="#11324f"/>')

        def zone_box(xa, xb, rad, col, op=0.82):
            x1p = tip_px_x + xa * scale_px
            x2p = tip_px_x + xb * scale_px
            hp = rad * rs_y
            rect(x1p, yc - hp, max(1.0, x2p - x1p), 2 * hp, col, opacity=op)

        d_pts = ([px_pt(zn['x_exp0'], 7.5, -1), px_pt(zn['x_gyr0'], fr * 0.96, -1),
                  px_pt(zn['x_gyr0'], fr * 0.96, +1), px_pt(zn['x_exp0'], 7.5, +1)])
        svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in d_pts)}" fill="#e68a3e" fill-opacity="0.72"/>')
        if gh > 0:
            zone_box(zn['x_gyr0'], zn['x_foam0'], fr * 0.98, '#3eb87f', 0.85)
        zone_box(zn['x_foam0'], zn['x_straw0'], fr * 0.98, '#378ba4', 0.78)
        zone_box(zn['x_straw0'], zn['x_grid0'], fr * 0.96, '#e3c567', 0.82)
        zone_box(zn['x_grid0'], zn['x_grid1'], fr * 0.98, '#f0a500', 0.95)

        for sgn in (-1, +1):
            sh_pts = [px_pt(x, r, sgn) for x, r in outer] + [px_pt(x, r, sgn) for x, r in reversed(inner)]
            svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in sh_pts)}" '
                       f'fill="{accent_col}" fill-opacity="0.34" stroke="{accent_col}" stroke-width="1.8"/>')

        lx_start = tip_px_x + zn['x_hose0'] * scale_px
        line(lx_start, yc + zn['r_col'] * rs_y + 3, lx_start, ruler_y, accent_col, 1.1, '3,4')
        top_edge = yc - zn['r_col'] * rs_y
        txt(62, top_edge - 25, title_s, 17.5, accent_col, 700)
        txt(62, top_edge - 7, sub_s, 14.8, '#d6e5f2', 500)

    # Legend for internal cutaway colors
    for col_l, name_l, dx_l in [
        ('#e68a3e', 'Distributor', 0),
        ('#3eb87f', 'Gyroid puck', 155),
        ('#378ba4', 'Sponge', 315),
        ('#e3c567', 'Straws + grid', 435),
    ]:
        rect(60 + dx_l, 864, 15, 15, col_l, rx=3)
        txt(60 + dx_l + 22, 877, name_l, 15, muted, 600)

    line(896, 180, 896, 878, '#1d3954', 2.0)

    # =========================================================================
    # TOP RIGHT: 4 Solved 3D Cross-Section Slices Entering the Nozzle Cone
    # =========================================================================
    txt(938, 192, '2.  Water evenness leaving the straws into the nozzle cone (90° bent hose)', 25, white, 700)
    txt(938, 224, 'Actual 3D OpenFOAM cross-cuts after the straws — uniform teal = dead-even speed into the nozzle squeeze', 17, muted, 500)

    s3 = h3d['3D_S3_gyroid_straw14']
    disks = [
        ('Current (45 mm straws)', '60 mm bore + Gyroid', u_b0, b0, 276, '#5ca4db', 1084),
        ('Too-short 14 mm straws', '60 mm bore + Gyroid', u_s3, s3, 276, coral, 1446),
        ('Option A (28 mm straws)', '60 mm bore + steep cones', u_c1, c1, 276, green, 1808),
        ('Option B (20% Narrower)', '48 mm bore + 28 mm straws', u_w2, w2, 221, sky, 2170),
    ]
    cy_disk = 452
    for d_title, d_sub, d_uri, d_row, d_px, d_col, cx_d in disks:
        txt(cx_d, 274, d_title, 19, d_col, 700, 'middle')
        txt(cx_d, 298, d_sub, 15.5, muted, 500, 'middle')
        svg.append(f'<image x="{cx_d - d_px/2:.1f}" y="{cy_disk - d_px/2:.1f}" width="{d_px}" height="{d_px}" href="{d_uri}"/>')
        svg.append(f'<circle cx="{cx_d:.1f}" cy="{cy_disk:.1f}" r="{d_px/2 - 2:.1f}" fill="none" stroke="{d_col}" stroke-width="3.0"/>')
        skew_v = d_row['settle_quad_skew_pct']
        cv_v = d_row['settle_CV_pct']
        txt(cx_d, 628, f'Overall unevenness: {cv_v:.1f}%', 17.5, d_col, 700, 'middle')
        txt(cx_d, 654, f'Side-to-side hose tilt: {skew_v:.1f}%', 15.5, white, 500, 'middle')
        txt(cx_d, 680, f"Bucket height: ~30 cm (12\")", 15.5, muted, 500, 'middle')

    cbx, cby, cbw = 1140, 736, 980
    svg.append(f'<image x="{cbx}" y="{cby}" width="{cbw}" height="18" preserveAspectRatio="none" href="{cb_div_uri}"/>')
    rect(cbx, cby, cbw, 18, 'none', stroke='#45627d', sw=1.2)
    txt(cbx, cby + 38, '18% slower than average (blue)', 15.5, '#8ac6ea', 600, 'start')
    txt(cbx + cbw / 2, cby + 38, 'Ideal dead-even water speed across every straw (teal)', 16, sky, 700, 'middle')
    txt(cbx + cbw, cby + 38, '18% faster than average (orange/red)', 15.5, '#ff9884', 600, 'end')
    txt(cbx + cbw / 2, cby + 74, 'Surprise winner: Option B (−20% narrower + 28 mm straws) is EVEN FLATTER (2.8%) than the current big design (5.5%)!', 17.5, sky, 700, 'middle')

    # =========================================================================
    # CARD A (Bottom Left): Straw Length Sweep (45 -> 30 -> 22 -> 14 mm)
    # =========================================================================
    c1x, c1y, c1w, c1h = 44, 932, 742, 780
    rect(c1x, c1y, c1w, c1h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c1x + 28, c1y + 46, '3.  Brainstorm #1: Shorter straws + Gyroid?', 25.5, navy, 700)
    txt(c1x + 28, c1y + 76, '3D hose-bend tilt hitting & leaving the straws as straw length shrinks', 16, gray, 500)

    gx0, gy0, gw, gh_c = c1x + 78, c1y + 128, 618, 354
    ymax_s = 25.0

    def sx_map(cl_mm):
        return gx0 + (47.0 - cl_mm) / 35.0 * gw

    def sy_map(val):
        return gy0 + gh_c - (val / ymax_s) * gh_c

    # Safe plateau shading (45 down to 22 mm)
    rect(gx0, gy0, sx_map(20.5) - gx0, gh_c, '#eef9f3')
    rect(sx_map(20.5), gy0, gx0 + gw - sx_map(20.5), gh_c, '#fff6f4')
    txt(gx0 + 14, gy0 + 26, 'Safe plateau: 45 down to ~24–28 mm', 15, '#176b48', 700)
    txt(gx0 + gw - 12, gy0 + 26, 'Too short (<20 mm)', 14.5, coral, 700, 'end')

    for yv in (0, 5, 10, 15, 20, 25):
        yp = sy_map(yv)
        line(gx0, yp, gx0 + gw, yp, '#dde6ee', 1.3)
        txt(gx0 - 10, yp + 5, f'{yv}%', 14.5, gray, 600, 'end')
    for cl_tick in (45, 30, 22, 14):
        xp = sx_map(cl_tick)
        line(xp, gy0, xp, gy0 + gh_c, '#e5edf3', 1.3)
        txt(xp, gy0 + gh_c + 25, f'{cl_tick} mm', 15.5, navy, 700, 'middle')
    txt(gx0 + gw / 2, gy0 + gh_c + 54, 'Cocktail straw length (shorter to the right →)', 16, navy, 700, 'middle')

    # Curve 1: Post-straw side-to-side hose tilt (With Gyroid)
    post_pts = [
        (45.0, b0['settle_quad_skew_pct']),
        (30.0, h3d['3D_S1_gyroid_straw30']['settle_quad_skew_pct']),
        (22.0, h3d['3D_S2_gyroid_straw22']['settle_quad_skew_pct']),
        (14.0, s3['settle_quad_skew_pct']),
    ]
    svg.append(f'<path d="M {" L ".join(f"{sx_map(c):.1f} {sy_map(v):.1f}" for c,v in post_pts)}" fill="none" stroke="{green}" stroke-width="4.2"/>')
    for c, v in post_pts:
        px, py = sx_map(c), sy_map(v)
        col_p = coral if c < 18 else green
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="7.5" fill="{col_p}" stroke="#ffffff" stroke-width="2.2"/>')
        txt(px, py + 24, f'{v:.1f}%', 15, col_p, 700, 'middle')

    # Curve 2: Pre-straw tilt hitting straw inlets (With Gyroid vs No Gyroid at 22 mm)
    pre_pts = [
        (45.0, b0['straw_in_quad_skew_pct']),
        (30.0, h3d['3D_S1_gyroid_straw30']['straw_in_quad_skew_pct']),
        (22.0, h3d['3D_S2_gyroid_straw22']['straw_in_quad_skew_pct']),
        (14.0, s3['straw_in_quad_skew_pct']),
    ]
    svg.append(f'<path d="M {" L ".join(f"{sx_map(c):.1f} {sy_map(v):.1f}" for c,v in pre_pts)}" fill="none" stroke="#3c7fb1" stroke-width="3.2" stroke-dasharray="6,4"/>')
    for c, v in pre_pts:
        px, py = sx_map(c), sy_map(v)
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="5.5" fill="#3c7fb1" stroke="#ffffff" stroke-width="1.8"/>')
        dx_lbl = -12 if c == 14.0 else 0
        anch_lbl = 'end' if c == 14.0 else 'middle'
        dy_lbl = 5 if c == 14.0 else -13
        txt(px + dx_lbl, py + dy_lbl, f'{v:.1f}%', 14, '#2b618a', 700, anch_lbl)

    # No-Gyroid 22 mm marker (placed cleanly above 22 mm point without touching legend!)
    ng_in = h3d['3D_S4_nogyroid_straw22']['straw_in_quad_skew_pct']
    px_ng, py_ng = sx_map(22.0), sy_map(ng_in)
    line(px_ng, py_ng + 7, px_ng, sy_map(h3d['3D_S2_gyroid_straw22']['straw_in_quad_skew_pct']) - 18, coral, 2.0, '4,3')
    svg.append(f'<circle cx="{px_ng:.1f}" cy="{py_ng:.1f}" r="7.5" fill="{coral}" stroke="#ffffff" stroke-width="2.0"/>')
    txt(px_ng, py_ng - 14, f'No Gyroid: {ng_in:.1f}%', 14.5, coral, 700, 'middle')

    # Legend box tucked cleanly in upper-left away from 22 mm point
    rect(gx0 + 10, gy0 + 38, 294, 62, '#ffffff', rx=8, stroke='#d4e0ea', sw=1.3)
    line(gx0 + 22, gy0 + 56, gx0 + 50, gy0 + 56, '#3c7fb1', 3.2, '5,3')
    txt(gx0 + 60, gy0 + 61, 'Tilt hitting straw inlets (with Gyroid)', 13.8, navy, 600)
    line(gx0 + 22, gy0 + 82, gx0 + 50, gy0 + 82, green, 4.0)
    txt(gx0 + 60, gy0 + 87, 'Tilt leaving straws into nozzle cone', 13.8, '#176b48', 700)

    rect(c1x + 26, c1y + 566, c1w - 52, 188, '#f5f8fa', rx=12, stroke='#d8e3eb', sw=1.5)
    txt(c1x + 44, c1y + 598, 'Why 25–28 mm straws work (and 14 mm fails):', 18.5, navy, 700)
    txt(c1x + 44, c1y + 628, '•  With the Gyroid puck, cutting straws from 45 → 28 mm saves 17 mm', 16, navy, 500)
    txt(c1x + 62, c1y + 652, 'and stays right on the flat plateau (~10% tilt before 56:1 nozzle squeeze).', 16, '#176b48', 700)
    txt(c1x + 44, c1y + 682, '•  At 14 mm, tilt suddenly spikes to 16.8–20.2%: water needs ~20 mm', 16, navy, 500)
    txt(c1x + 62, c1y + 706, 'inside a 3.4 mm straw to settle and create enough back-pressure', 16, gray, 500)
    txt(c1x + 62, c1y + 730, 'to keep the bent hose from dumping down one side.', 16, gray, 500)

    # =========================================================================
    # CARD B (Bottom Middle): Bore Width Reduction (-10%, -20%, -30%)
    # =========================================================================
    c2x, c2y, c2w, c2h = 816, 932, 768, 780
    rect(c2x, c2y, c2w, c2h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c2x + 28, c2y + 46, '4.  Brainstorm #2: Narrower body (−10% to −30%)?', 25.5, navy, 700)
    txt(c2x + 28, c2y + 76, '−20% narrower actually improves 3D hose evenness — until −30% triggers grid wobble!', 15.5, gray, 500)

    bx0, by0, bw_c, bh_c = c2x + 78, c2y + 128, 622, 354
    w_data = [
        ('Full width\n(60 mm bore)', 0.0,  b0['settle_CV_pct'], dns['DNS_B0_r30_set12_noz62']['exit_tu_axial_pct'], fem['FEM_B0_current']['min_tau_noz_Pa']),
        ('−10% width\n(54 mm bore)', 10.0, h3d['3D_W1_narrow10_r27']['settle_CV_pct'], dns['DNS_W1_r27_set9_noz48']['exit_tu_axial_pct'], fem['FEM_W1_r27_10pct']['min_tau_noz_Pa']),
        ('−20% width\n(48 mm bore)', 20.0, w2['settle_CV_pct'], dns['DNS_W2_r24_set8_noz42']['exit_tu_axial_pct'], fem['FEM_W2_r24_20pct']['min_tau_noz_Pa']),
        ('−30% width\n(42 mm bore)', 30.0, w3['settle_CV_pct'], dns['DNS_W3_r21_set7_noz36']['exit_tu_axial_pct'], fem['FEM_W3_r21_30pct']['min_tau_noz_Pa']),
    ]

    def wx_map(pct):
        return bx0 + 48 + (pct / 30.0) * (bw_c - 96)

    ym_w = 10.0
    def wy_map(v):
        return by0 + gh_c - (min(ym_w, v) / ym_w) * gh_c

    rect(bx0, by0, (wx_map(20.0) + wx_map(30.0)) * 0.5 - bx0, bh_c, '#eef8fa')
    rect((wx_map(20.0) + wx_map(30.0)) * 0.5, by0, bx0 + bw_c - (wx_map(20.0) + wx_map(30.0)) * 0.5, bh_c, '#fff6f4')
    txt(bx0 + 14, by0 + 26, 'Sweet spot: −10% to −20% narrower', 15, teal, 700)
    txt(bx0 + bw_c - 12, by0 + 26, 'Wake wobble climbs!', 14.5, coral, 700, 'end')

    for yv in (0, 2, 4, 6, 8, 10):
        yp = wy_map(yv)
        line(bx0, yp, bx0 + bw_c, yp, '#dde6ee', 1.3)
        txt(bx0 - 10, yp + 5, f'{yv}%', 14.5, gray, 600, 'end')

    for lbl_w, pct_w, _, _, _ in w_data:
        xp = wx_map(pct_w)
        line(xp, by0, xp, by0 + bh_c, '#e5edf3', 1.3)
        p0, p1 = lbl_w.split('\n')
        txt(xp, by0 + bh_c + 24, p0, 15, navy, 700, 'middle')
        txt(xp, by0 + bh_c + 44, p1, 13.8, gray, 500, 'middle')
    txt(bx0 + bw_c / 2, by0 + bh_c + 72, 'Inner water chamber width (narrower & shorter to the right →)', 16, navy, 700, 'middle')

    # Curve 1: 3D post-straw unevenness settle_CV_pct
    c_path = ' L '.join(f'{wx_map(p[1]):.1f} {wy_map(p[2]):.1f}' for p in w_data)
    svg.append(f'<path d="M {c_path}" fill="none" stroke="{teal}" stroke-width="4.2"/>')
    for _, pct_w, cv_v, _, _ in w_data:
        px, py = wx_map(pct_w), wy_map(cv_v)
        svg.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="8.0" fill="{teal}" stroke="#ffffff" stroke-width="2.2"/>')
        dx_c = 12 if pct_w == 0.0 else (-8 if pct_w == 30.0 else 0)
        txt(px + dx_c, py - 15, f'{cv_v:.1f}% uneven', 15, teal, 700, 'middle')

    # Curve 2: Post-grid unsteady exit wobble
    wob_pts = [(10.0, w_data[1][3]), (20.0, w_data[2][3]), (30.0, w_data[3][3])]
    w_path = ' L '.join(f'{wx_map(pct):.1f} {wy_map(wob * 42.0):.1f}' for pct, wob in wob_pts)
    svg.append(f'<path d="M {w_path}" fill="none" stroke="{coral}" stroke-width="3.6" stroke-dasharray="7,4"/>')
    for pct, wob in wob_pts:
        px, py = wx_map(pct), wy_map(wob * 42.0)
        svg.append(f'<rect x="{px-6.5:.1f}" y="{py-6.5:.1f}" width="13" height="13" rx="2" fill="{coral}" stroke="#ffffff" stroke-width="1.8"/>')
        dy_w = -15 if pct in (10.0, 30.0) else 24
        txt(px, py + dy_w, f'{wob:.3f}% wobble', 14.5, coral, 700, 'middle')

    # Legend
    rect(bx0 + 12, by0 + 40, 326, 62, '#ffffff', rx=8, stroke='#d4e0ea', sw=1.3)
    line(bx0 + 24, by0 + 58, bx0 + 54, by0 + 58, teal, 4.0)
    txt(bx0 + 64, by0 + 63, '3D bent-hose unevenness after straws', 14, navy, 700)
    line(bx0 + 24, by0 + 84, bx0 + 54, by0 + 84, coral, 3.6, '6,3')
    txt(bx0 + 64, by0 + 89, 'Unsteady grid-wake wobble at exit tip', 14, coral, 700)

    rect(c2x + 26, c2y + 576, c2w - 52, 178, '#f5f8fa', rx=12, stroke='#d8e3eb', sw=1.5)
    txt(c2x + 44, c2y + 608, 'Big discovery — why −20% narrower is the sweet spot:', 18.5, navy, 700)
    txt(c2x + 44, c2y + 636, '•  Less spreading (7.1× vs 11.1× from hose) + 1.56× brisker straw speed', 16, navy, 500)
    txt(c2x + 62, c2y + 660, 'cuts 3D unevenness in HALF (5.5% → 2.8%) with ZERO extra bucket height!', 16, teal, 700)
    txt(c2x + 44, c2y + 688, '•  At −30% narrower (42 mm bore), internal water speed doubles (2.04×):', 16, navy, 500)
    txt(c2x + 62, c2y + 712, 'grid wakes start shedding 5× more unsteady wobble (0.036% → 0.175%)', 16, coral, 600)
    txt(c2x + 62, c2y + 736, 'and the sharper nozzle shoulder begins forming a tiny stall pocket.', 16, gray, 500)

    # =========================================================================
    # CARD C (Bottom Right): Plain-English Scorecard of Every Tested Tweak
    # =========================================================================
    c3x, c3y, c3w, c3h = 1614, 932, 742, 780
    rect(c3x, c3y, c3w, c3h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c3x + 28, c3y + 46, '5.  Every tested size cut, ranked', 25.5, navy, 700)
    txt(c3x + 28, c3y + 76, 'All support-free (≤ 44.3° overhang) and checked across all 3 solvers', 16, gray, 500)

    items = [
        ('BEST', '#0d847c', '20% Narrower Mini-Jet (141 × 70 mm, −45% plastic)',
         'Halves 3D hose unevenness (2.8%), 78 fewer straws to cut, needs 54×3 O-ring.'),
        ('SAFE', green, 'Shorten straws: 45 → 28 mm (−17 mm length)',
         'Gyroid pre-mixing lets 28 mm straws perform cleanly; saves 38% straw cutting.'),
        ('SAFE', green, 'Steepen both cones to 43–44° (−20 mm length)',
         '36→28 mm expansion & 62→50 mm nozzle: zero wall stall, 8% thinner exit skin.'),
        ('SAFE', green, 'Trim Gyroid + sponge bay: 19 → 15 mm (−4 mm)',
         '7.5 mm Gyroid + 7.5 mm sponge lowers tilt (6.8%) with zero bucket penalty.'),
        ('SAFE', green, 'Trim post-grid settling gap: 12 → 8 mm (−4 mm)',
         '63%-open slim grid keeps exit wobble near zero (0.001–0.036%); 5 mm is too tight.'),
        ('FREE', '#2b6cb0', 'Slim outer wall & screw collar: 88 → 82 mm OD',
         '3.2 mm walls + 2.25-turn collar trims ~22% plastic & keeps your 66×3 O-ring.'),
        ('NO', coral, 'Straws < 20 mm  OR  ≥ 30% narrower body',
         '14 mm straws double hose tilt (16.8%); 30% narrower spikes wake wobble 5×.'),
    ]

    iy = c3y + 104
    for badge, bcol, head_s, body_s in items:
        bg_row = '#fff5f3' if badge == 'NO' else ('#eaf7f6' if badge == 'BEST' else '#f6faf8')
        st_row = '#f2c6bc' if badge == 'NO' else ('#a6ded9' if badge == 'BEST' else '#cde6d8')
        rect(c3x + 24, iy, c3w - 48, 84, bg_row, rx=10, stroke=st_row, sw=1.4)
        rect(c3x + 38, iy + 15, 62, 24, bcol, rx=5)
        txt(c3x + 69, iy + 32, badge, 13.5, '#ffffff', 700, 'middle')
        txt(c3x + 112, iy + 33, head_s, 17.2, navy, 700)
        txt(c3x + 40, iy + 63, body_s, 14.8, gray, 550)
        iy += 93

    svg.append('</svg>')
    svg_path = sim_dir / 'compact_study.svg'
    png_path = sim_dir / 'compact_study.png'
    svg_path.write_text('\n'.join(svg))
    subprocess.run(['rsvg-convert', '-w', str(W), '-h', str(H), str(svg_path), '-o', str(png_path)], check=True)
    print(f'Wrote {svg_path} and {png_path}', flush=True)


if __name__ == '__main__':
    main()
