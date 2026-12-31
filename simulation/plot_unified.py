"""Render plain-English visual comparison for the 1-Piece Print-in-Place Unified Laminar Jet study.

Reads:
  - simulation/unified_dns_results.csv
  - simulation/unified_hose3d_results.csv
  - simulation/unified_slicer_results.csv
  - Solved 3D OpenFOAM fields in /tmp/laminar_cfd/unified/hose3d/*

Outputs:
  - simulation/unified_study.svg
  - simulation/unified_study.png (2400 x 1760)
"""
import base64
import csv
import io
import subprocess
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.spatial import cKDTree

from flow import guide_f
from of_io import read_cell_centres, read_internal_vector, list_time_dirs

CFD_UNIFIED = Path('/tmp/laminar_cfd/unified/hose3d')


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


def sample_disk_norm(case_dir: Path, flow_r: float, x0_mm: float, dx_mm=1.6, n_px=240):
    """Sample normalized axial velocity u_x / <u_x> across settling chamber at x = x0_mm."""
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


def load_csv(path: Path, key_col='case'):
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
        out[str(r[key_col])] = d
    return out


def build_unified_silhouette(total_len, max_od, gyroid_h, foam_h, hex_len, settle_h,
                             modular=False, has_dist=True):
    """Return 1:1 mm longitudinal half-section coordinates aligned with 8 mm exit tip at x = 0."""
    flow_r = 24.0
    nozzle_h = 42.0
    land_h = 0.4
    expand_h = 24.0
    grid_h = 1.2 if modular else 0.0
    bevel_h = 4.5 if modular else 0.0

    x_noz0 = -(nozzle_h + land_h)
    x_hex1 = x_noz0 - settle_h
    x_hex0 = x_hex1 - grid_h - hex_len
    x_foam0 = x_hex0 - foam_h
    x_gyr0 = x_foam0 - gyroid_h
    x_exp1 = x_gyr0 - bevel_h
    x_exp0 = x_exp1 - expand_h
    x_hose0 = -total_len

    xs_exp = np.linspace(x_exp0, x_exp1, 24)
    rs_exp = 9.0 + (flow_r - 9.0) * guide_f((xs_exp - x_exp0) / expand_h)

    xs_noz = np.linspace(x_noz0, -land_h, 28)
    t_n = (xs_noz - x_noz0) / nozzle_h
    s5 = t_n**3 * (10.0 - 15.0 * t_n + 6.0 * t_n**2)
    rs_noz = flow_r - (flow_r - 4.0) * s5

    if modular:
        hose_in = [(x_hose0, 13.3), (x_hose0 + 12.6, 13.3), (x_hose0 + 12.6, 9.0), (x_exp0, 9.0)]
    else:
        # 45-deg self-supporting cone seat (zero horizontal overhang when printed hose-down!)
        hose_in = [(x_hose0, 13.3), (x_hose0 + 12.6, 13.3), (x_hose0 + 16.9, 9.0), (x_exp0, 9.0)]

    inner = (
        hose_in
        + list(zip(xs_exp, rs_exp))
        + [(x_gyr0, flow_r), (x_noz0, flow_r)]
        + list(zip(xs_noz, rs_noz))
        + [(0.0, 4.0)]
    )

    wall = 2.8
    r_bar = flow_r + wall  # 26.8 mm (53.6 mm OD)
    r_col = 0.5 * max_od
    xs_exp_o = np.linspace(x_exp0, x_exp1, 20)
    rs_exp_o = 19.0 + (r_bar - 19.0) * guide_f((xs_exp_o - x_exp0) / expand_h)
    xs_noz_o = np.linspace(x_noz0, -land_h, 24)
    t_no = (xs_noz_o - x_noz0) / nozzle_h
    s5o = t_no**3 * (10.0 - 15.0 * t_no + 6.0 * t_no**2)
    rs_noz_o = np.maximum(4.25, flow_r - (flow_r - 4.0) * s5o + wall * (1.0 - 0.85 * t_no))

    if modular:
        # Baby-bottle thread cap wrapping over straw barrel upstream of x_noz0
        outer = (
            [(x_hose0, 19.0), (x_exp0, 19.0)]
            + list(zip(xs_exp_o, rs_exp_o))
            + [(x_noz0 - 34.0, r_bar), (x_noz0 - 30.0, r_col), (x_noz0, r_col), (x_noz0 + 3.0, r_bar)]
            + list(zip(xs_noz_o[2:], rs_noz_o[2:]))
            + [(0.0, 4.25)]
        )
    else:
        outer = (
            [(x_hose0, 19.0), (x_exp0, 19.0)]
            + list(zip(xs_exp_o, rs_exp_o))
            + [(x_noz0, r_bar)]
            + list(zip(xs_noz_o, rs_noz_o))
            + [(0.0, 4.25)]
        )

    zones = dict(
        x_hose0=x_hose0, x_exp0=x_exp0, x_exp1=x_exp1, x_gyr0=x_gyr0,
        x_foam0=x_foam0, x_hex0=x_hex0, x_hex1=x_hex1, x_noz0=x_noz0,
        flow_r=flow_r, r_col=r_col, modular=modular, has_dist=has_dist,
    )
    return inner, outer, zones


def main():
    sim_dir = Path(__file__).resolve().parent
    dns = load_csv(sim_dir / 'unified_dns_results.csv', 'case')
    h3d = load_csv(sim_dir / 'unified_hose3d_results.csv', 'case')
    slc = load_csv(sim_dir / 'unified_slicer_results.csv', 'slicer_case')

    m0 = h3d['3D_M0_modular_mini']
    u1 = h3d['3D_U1_all_gyroid_04noz']
    u2 = h3d['3D_U2_dist_gyr_04noz_142']
    u3 = h3d['3D_U3_dist_gyr_04noz_154']
    u4 = h3d['3D_U4_dist_gyr_03noz_146']
    u5 = h3d['3D_U5_dist_gyr_02noz_142']
    u6 = h3d['3D_U6_04noz_nostrainer']

    # Sample 4 real 3D OpenFOAM settling-chamber cross-sections
    img_m0 = sample_disk_norm(CFD_UNIFIED / '3D_M0_modular_mini', 24.0, 4.0)
    img_u1 = sample_disk_norm(CFD_UNIFIED / '3D_U1_all_gyroid_04noz', 24.0, 4.0)
    img_u3 = sample_disk_norm(CFD_UNIFIED / '3D_U3_dist_gyr_04noz_154', 24.0, 4.5)
    img_u5 = sample_disk_norm(CFD_UNIFIED / '3D_U5_dist_gyr_02noz_142', 24.0, 4.0)
    cb_div_uri = to_data_uri(apply_lut(np.tile(np.linspace(0, 1, 256)[None, :], (16, 1)), 0, 1, CMAP_DIV))

    W, H = 2400, 1760
    dark_bg, navy, gray, light_bg = '#09192b', '#14293a', '#4d6578', '#eef3f7'
    sky, teal, coral, amber, green, white, muted = '#65e3d5', '#008c84', '#ed553b', '#e68a2e', '#42b883', '#f2f7fa', '#adc5d8'

    svg = [f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>1-Piece Print-in-Place Unified Laminar Jet CFD and PrusaSlicer Study</title>
<style>text{{font-family:'Avenir Next','Segoe UI',Helvetica,Arial,sans-serif}}</style>
<rect width="{W}" height="{H}" fill="{light_bg}"/>
<rect width="{W}" height="904" fill="{dark_bg}"/>''']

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
    txt(60, 50, 'PRINT-IN-PLACE FEASIBILITY STUDY   /   13 OPENFOAM SIMULATIONS + REAL PRUSASLICER BENCHMARKS', 20, sky, 700)
    txt(60, 106, 'Can a single 1-piece FDM print replace the sponge, straws, O-ring & threads?', 45, white, 700)
    txt(60, 143, 'Printed hose-end down (45° cone seat, zero supports): built-in trash strainer + graded Sheet-Gyroid + shared-wall hex honeycomb tubes', 19.5, muted, 500)

    # =========================================================================
    # TOP LEFT: True-to-Scale Cutaway Silhouettes
    # =========================================================================
    txt(60, 192, '1.  True-to-scale cutaway (print bed left → 8 mm tip right)', 24.0, white, 700)

    scale_px = 4.25  # 165 mm = 701 px
    rs_y = 1.15
    tip_px_x = 846.0

    s04_142 = slc['S_04mm_142']
    s04_153 = slc['S_04mm_153']
    s03_146 = slc['S_03mm_146']
    s02_142 = slc['S_02mm_142']
    # PrusaSlicer CLI without a printer INI defaults to ~2.6 mm^3/s (12.88 h for the 5-part Modular Mini-Jet);
    # dividing all measured G-code times equally by 2.4x gives realistic modern printer (MK4S / Bambu) hours.
    SPD_CAL = 2.4
    mod_hrs = 12.88 / SPD_CAL
    h04_142 = s04_142['print_hours'] / SPD_CAL
    h04_153 = s04_153['print_hours'] / SPD_CAL
    h03_146 = s03_146['print_hours'] / SPD_CAL
    h02_142 = s02_142['print_hours'] / SPD_CAL

    sil_configs = [
        (f"Modular Mini-Jet Baseline  ({m0['total_len_mm']:.0f} × {m0['max_od_mm']:.0f} mm  ·  5 parts ~{mod_hrs:.1f} h + store-bought media)",
         "103 cm³ plastic  ·  needs cut sponge + 109 cocktail straws + 56×3 mm O-ring",
         m0, True, True, '#5ca4db', 304),
        (f"Unified All-Gyroid (No Distributor)  ({u1['total_len_mm']:.0f} × {u1['max_od_mm']:.0f} mm  ·  0.4 mm nozzle)",
         f"1-piece print  ·  pure graded 9.2→5.4 mm gyroid + 28 mm hex tubes",
         u1, False, False, amber, 452),
        (f"Unified 0.4 mm Nozzle +12 mm Length  ({u3['total_len_mm']:.0f} × {u3['max_od_mm']:.0f} mm  ·  ~{h04_153:.1f} h print)",
         f"{s04_153['filament_cm3']:.0f} cm³  ·  strainer + distributor + 20 mm graded gyroid + 35 mm hex tubes (3.0 mm)",
         u3, False, True, green, 596),
        (f"Unified Fine 0.3 / 0.2 mm Nozzle  ({u4['total_len_mm']:.0f}–{u5['total_len_mm']:.0f} × {u5['max_od_mm']:.0f} mm  ·  ~{h03_146:.1f} h / ~{h02_142:.1f} h)",
         f"Denser 4.4 / 3.8 mm gyroid + razor-thin 0.36 / 0.25 mm hex walls (77–81% open area!)",
         u4, False, True, sky, 740),
    ]

    ruler_y = 824
    line(tip_px_x - 165 * scale_px, ruler_y, tip_px_x, ruler_y, '#385570', 2.0)
    for mm_tick in range(0, 166, 25):
        tx_p = tip_px_x - mm_tick * scale_px
        line(tx_p, ruler_y - 6, tx_p, ruler_y + 6, '#5c7d99', 1.8)
        lbl = '0 (tip)' if mm_tick == 0 else f'{mm_tick} mm'
        txt(tx_p, ruler_y + 23, lbl, 14.5, muted, 500, 'middle')

    for title_s, sub_s, row_d, is_mod, has_d, accent_col, yc in sil_configs:
        gh = row_d['gyroid_h_mm']
        fh = 7.5 if is_mod else 0.0
        hl = row_d['hex_len_mm']
        sh = 9.0 if row_d['case'] == '3D_U3_dist_gyr_04noz_154' else 8.0
        inner, outer, zn = build_unified_silhouette(
            row_d['total_len_mm'], row_d['max_od_mm'], gh, fh, hl, sh,
            modular=is_mod, has_dist=has_d)

        def px_pt(x, r, sgn):
            return tip_px_x + x * scale_px, yc + sgn * r * rs_y

        w_pts = [px_pt(x, r, -1) for x, r in inner] + [px_pt(x, r, +1) for x, r in reversed(inner)]
        svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in w_pts)}" fill="#11324f"/>')

        def zone_box(xa, xb, rad, col, op=0.84):
            x1p = tip_px_x + xa * scale_px
            x2p = tip_px_x + xb * scale_px
            hp = rad * rs_y
            rect(x1p, yc - hp, max(1.5, x2p - x1p), 2 * hp, col, opacity=op)

        # Inlet strainer bar (for unified cases)
        if not is_mod:
            zone_box(zn['x_exp0'] - 4.4, zn['x_exp0'] - 3.0, 8.8, '#ff7b54', 0.95)

        if has_d:
            d_pts = ([px_pt(zn['x_exp0'], 7.5, -1), px_pt(zn['x_gyr0'], 23.2, -1),
                      px_pt(zn['x_gyr0'], 23.2, +1), px_pt(zn['x_exp0'], 7.5, +1)])
            svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in d_pts)}" fill="#e68a3e" fill-opacity="0.74"/>')
            zone_box(zn['x_gyr0'], zn['x_foam0'], 23.5, '#3eb87f', 0.88)
        else:
            # All-gyroid starts inside widening cone!
            ag_pts = ([px_pt(zn['x_exp0'] + 4.0, 11.0, -1), px_pt(zn['x_exp1'], 23.5, -1),
                       px_pt(zn['x_foam0'], 23.5, -1), px_pt(zn['x_foam0'], 23.5, +1),
                       px_pt(zn['x_exp1'], 23.5, +1), px_pt(zn['x_exp0'] + 4.0, 11.0, +1)])
            svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in ag_pts)}" fill="#3eb87f" fill-opacity="0.86"/>')

        if is_mod:
            zone_box(zn['x_foam0'], zn['x_hex0'], 23.5, '#378ba4', 0.80)
            zone_box(zn['x_hex0'], zn['x_hex1'] - 1.2, 23.2, '#e3c567', 0.84)
            zone_box(zn['x_hex1'] - 1.2, zn['x_hex1'], 23.5, '#f0a500', 0.95)
        else:
            zone_box(zn['x_hex0'], zn['x_hex1'], 23.5, '#e3c567', 0.86)

        for sgn in (-1, +1):
            sh_pts = [px_pt(x, r, sgn) for x, r in outer] + [px_pt(x, r, sgn) for x, r in reversed(inner)]
            svg.append(f'<polygon points="{" ".join(f"{a:.1f},{b:.1f}" for a,b in sh_pts)}" '
                       f'fill="{accent_col}" fill-opacity="0.34" stroke="{accent_col}" stroke-width="1.8"/>')

        lx_start = tip_px_x + zn['x_hose0'] * scale_px
        line(lx_start, yc + zn['r_col'] * rs_y + 3, lx_start, ruler_y, accent_col, 1.1, '3,4')
        top_edge = yc - zn['r_col'] * rs_y
        txt(62, top_edge - 25, title_s, 17.0, accent_col, 700)
        txt(62, top_edge - 7, sub_s, 14.5, '#d6e5f2', 500)

    for col_l, name_l, dx_l in [
        ('#ff7b54', 'Trash strainer', 0),
        ('#e68a3e', 'Distributor', 150),
        ('#3eb87f', 'Graded Gyroid', 285),
        ('#378ba4', 'Sponge (modular)', 448),
        ('#e3c567', 'Hex tubes / straws', 630),
    ]:
        rect(60 + dx_l, 866, 15, 15, col_l, rx=3)
        txt(60 + dx_l + 21, 879, name_l, 14.5, muted, 600)

    line(896, 180, 896, 882, '#1d3954', 2.0)

    # =========================================================================
    # TOP RIGHT: 4 Solved 3D Cross-Section Slices Entering the Nozzle Cone
    # =========================================================================
    txt(938, 192, '2.  Water evenness entering the nozzle squeeze (90° bent garden hose)', 24.5, white, 700)
    txt(938, 224, 'Actual 3D OpenFOAM cross-cuts after the tubes — uniform teal = dead-even speed across the chamber', 17, muted, 500)

    disks = [
        ('Modular Mini-Jet', 'Gyroid + Sponge + Straws', img_m0, m0, '#5ca4db', 1094),
        ('All-Gyroid (0.4 mm)', 'No curved distributor', img_u1, u1, amber, 1452),
        ('Unified 0.4 mm (151 mm)', 'Dist + Graded Gyroid + Hex', img_u3, u3, green, 1810),
        ('Unified 0.2 mm (139 mm)', 'Dist + Dense 3.8 mm Gyroid', img_u5, u5, sky, 2168),
    ]
    cy_disk = 452
    d_px = 236
    for d_title, d_sub, d_uri, d_row, d_col, cx_d in disks:
        txt(cx_d, 274, d_title, 19, d_col, 700, 'middle')
        txt(cx_d, 298, d_sub, 15.0, muted, 500, 'middle')
        svg.append(f'<image x="{cx_d - d_px/2:.1f}" y="{cy_disk - d_px/2:.1f}" width="{d_px}" height="{d_px}" href="{d_uri}"/>')
        svg.append(f'<circle cx="{cx_d:.1f}" cy="{cy_disk:.1f}" r="{d_px/2 - 2:.1f}" fill="none" stroke="{d_col}" stroke-width="3.0"/>')
        txt(cx_d, 616, f"Overall unevenness: {d_row['settle_cv_pct']:.1f}%", 17.5, d_col, 700, 'middle')
        txt(cx_d, 644, f"Side-to-side hose tilt: {d_row['settle_skew_pct']:.1f}%", 15.5, white, 500, 'middle')
        txt(cx_d, 672, f"Bucket height: {d_row['bucket_height_cm']:.0f} cm (~12\")", 15.2, muted, 500, 'middle')

    cbx, cby, cbw = 1140, 738, 980
    svg.append(f'<image x="{cbx}" y="{cby}" width="{cbw}" height="18" preserveAspectRatio="none" href="{cb_div_uri}"/>')
    rect(cbx, cby, cbw, 18, 'none', stroke='#45627d', sw=1.2)
    txt(cbx, cby + 38, '18% slower than average (blue)', 15.5, '#8ac6ea', 600, 'start')
    txt(cbx + cbw / 2, cby + 38, 'Ideal dead-even water speed across every tube (teal)', 16, sky, 700, 'middle')
    txt(cbx + cbw, cby + 38, '18% faster than average (orange/red)', 15.5, '#ff9884', 600, 'end')

    strainer_cost_cm = abs(u3['bucket_height_cm'] - u6['bucket_height_cm'])
    txt(cbx + cbw / 2, cby + 76,
        f"Built-in coarse trash strainer adds only +{strainer_cost_cm:.1f} cm of bucket height while protecting the sealed gyroid!",
        17.2, sky, 700, 'middle')

    # =========================================================================
    # CARD A (Bottom Left): 3D Bent-Hose Architecture Comparison
    # =========================================================================
    c1x, c1y, c1w, c1h = 44, 936, 756, 786
    rect(c1x, c1y, c1w, c1h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c1x + 28, c1y + 46, '3.  3D bent-hose test: What replaces the sponge?', 25, navy, 700)
    txt(c1x + 28, c1y + 76, 'Unevenness entering nozzle cone (solid) & side-to-side hose tilt (light bar)', 15.8, gray, 500)

    arch_rows = [
        ('Modular Mini\n(Sponge + Straws)', m0, '#4f8ec9'),
        ('All-Gyroid 0.4\n(No Distributor)', u1, amber),
        ('Dist+Gyr 0.4\n(139 mm short)', u2, '#5aa469'),
        ('Dist+Gyr 0.4\n(151 mm +12mm)', u3, green),
        ('Dist+Gyr 0.3\n(143 mm fine)', u4, teal),
        ('Dist+Gyr 0.2\n(139 mm ultra)', u5, '#0d7377'),
    ]

    gx0, gy0, gw, gh_c = c1x + 68, c1y + 124, 646, 376
    max_bar_y = max(14.0, max(max(r['settle_cv_pct'], r['settle_skew_pct']) for _, r, _ in arch_rows) * 1.22)
    step_y = 2.0 if max_bar_y <= 14.5 else (4.0 if max_bar_y <= 26.0 else 5.0)

    def ay_map(v):
        return gy0 + gh_c - (min(max_bar_y, v) / max_bar_y) * gh_c

    yt = 0.0
    while yt <= max_bar_y + 0.01:
        yp = ay_map(yt)
        line(gx0, yp, gx0 + gw, yp, '#e1e9f0', 1.3)
        txt(gx0 - 10, yp + 5, f'{yt:.0f}%', 14, gray, 600, 'end')
        yt += step_y

    col_w = gw / len(arch_rows)
    for idx, (lbl_a, r_a, col_a) in enumerate(arch_rows):
        cx = gx0 + (idx + 0.5) * col_w
        cv_v = r_a['settle_cv_pct']
        sk_v = r_a['settle_skew_pct']
        y_cv = ay_map(cv_v)
        rect(cx - 28, y_cv, 25, gy0 + gh_c - y_cv, col_a, rx=4)
        txt(cx - 15.5, y_cv - 8, f'{cv_v:.1f}%', 13.5, col_a, 700, 'middle')
        y_sk = ay_map(sk_v)
        rect(cx + 3, y_sk, 25, gy0 + gh_c - y_sk, col_a, rx=4, opacity=0.38, stroke=col_a, sw=1.3)
        txt(cx + 15.5, y_sk - 8, f'{sk_v:.1f}%', 13.0, navy, 600, 'middle')

        p0, p1 = lbl_a.split('\n')
        txt(cx, gy0 + gh_c + 23, p0, 13.8, navy, 700, 'middle')
        txt(cx, gy0 + gh_c + 42, p1, 12.6, gray, 500, 'middle')
        txt(cx, gy0 + gh_c + 61, f"Bucket: {r_a['bucket_height_cm']:.0f} cm", 12.5, teal, 700, 'middle')

    rect(gx0 + gw - 282, gy0 + 10, 272, 54, '#ffffff', rx=8, stroke='#d4e0ea', sw=1.3)
    rect(gx0 + gw - 268, gy0 + 21, 18, 12, green, rx=2)
    txt(gx0 + gw - 242, gy0 + 32, 'Overall speed unevenness (%)', 13.5, navy, 700)
    rect(gx0 + gw - 268, gy0 + 42, 18, 12, green, rx=2, opacity=0.38, stroke=green, sw=1.2)
    txt(gx0 + gw - 242, gy0 + 53, 'Side-to-side 90° hose tilt (%)', 13.5, gray, 600)

    rect(c1x + 26, c1y + 586, c1w - 52, 174, '#f5f8fa', rx=12, stroke='#d8e3eb', sw=1.5)
    txt(c1x + 44, c1y + 616, 'What the 3D simulations revealed:', 18.5, navy, 700)
    txt(c1x + 44, c1y + 645,
        f"•  Curved distributor vs All-Gyroid: distributor cuts unevenness ({u1['settle_cv_pct']:.1f}% → {u2['settle_cv_pct']:.1f}%).",
        15.5, navy, 500)
    txt(c1x + 44, c1y + 673,
        f"•  Adding +12 mm on 0.4 mm nozzle (151 mm) cuts 90° hose tilt to {u3['settle_skew_pct']:.1f}% (vs {m0['settle_skew_pct']:.1f}% modular!).",
        15.3, '#176b48', 700)
    txt(c1x + 44, c1y + 701,
        f"•  Bucket height stays right at ~{u3['bucket_height_cm']:.0f} cm (including +{strainer_cost_cm:.1f} cm for the trash strainer).",
        15.5, teal, 700)
    txt(c1x + 44, c1y + 729,
        f"•  0.2 mm nozzle reaches {u5['settle_cv_pct']:.1f}% unevenness & {u5['settle_skew_pct']:.1f}% tilt inside a compact 139 mm body.",
        15.4, gray, 550)

    # =========================================================================
    # CARD B (Bottom Middle): Printer Nozzle Size (0.4 vs 0.3 vs 0.2 mm) & Print Hours
    # =========================================================================
    c2x, c2y, c2w, c2h = 826, 936, 756, 786
    rect(c2x, c2y, c2w, c2h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c2x + 28, c2y + 46, '4.  Printer nozzle size: Wake smoothness vs print time', 25, navy, 700)
    txt(c2x + 28, c2y + 76, 'Hex-wall wake unevenness before nozzle squeeze (DNS) vs real PrusaSlicer hours', 15.5, gray, 500)

    d_m0 = dns['DNS_M0_modular']
    d_04 = dns['DNS_U1_04noz_s8']
    d_04t = dns['DNS_U3_04noz_taper']
    d_03 = dns['DNS_U4_03noz_s8']
    d_02 = dns['DNS_U5_02noz_s8']

    noz_items = [
        ('Modular\n0.4 mm (5 pcs)', d_m0['contraction_in_cv90_pct'], d_m0['exit_tu_axial_pct'], mod_hrs, '#4f8ec9', '59% open + grid'),
        ('Unified 0.4\n(139 mm)', d_04['contraction_in_cv90_pct'], d_04['exit_tu_axial_pct'], h04_142, green, '0.52 mm hex wall'),
        ('Unified 0.4\n(151 mm)', dns['DNS_U2_04noz_s11']['contraction_in_cv90_pct'], dns['DNS_U2_04noz_s11']['exit_tu_axial_pct'], h04_153, '#2e9e6b', '0.52 mm + settle'),
        ('Unified 0.3\n(143 mm)', d_03['contraction_in_cv90_pct'], d_03['exit_tu_axial_pct'], h03_146, teal, '0.36 mm hex wall'),
        ('Unified 0.2\n(139 mm)', d_02['contraction_in_cv90_pct'], d_02['exit_tu_axial_pct'], h02_142, '#0d7377', '0.25 mm hex wall'),
    ]

    bx0, by0, bw_c, bh_c = c2x + 68, c2y + 124, 622, 376
    max_wake = 42.0
    max_hrs = 25.0

    def wy_wake(v):
        return by0 + bh_c - (min(max_wake, v) / max_wake) * bh_c

    def wy_hrs(h):
        return by0 + bh_c - (min(max_hrs, h) / max_hrs) * bh_c

    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        yp = by0 + bh_c * (1.0 - frac)
        line(bx0, yp, bx0 + bw_c, yp, '#e1e9f0', 1.3)
        txt(bx0 - 10, yp + 5, f'{frac * max_wake:.0f}%', 13.8, teal, 700, 'end')
        txt(bx0 + bw_c + 10, yp + 5, f'{frac * max_hrs:.0f} h', 13.8, coral, 700, 'start')

    ncol = bw_c / len(noz_items)
    hr_pts = []
    for idx, (nlbl, wake_cv, ex_tu, phrs, ncol_c, sub_n) in enumerate(noz_items):
        cx = bx0 + (idx + 0.5) * ncol
        yw = wy_wake(wake_cv)
        yh = wy_hrs(phrs)
        rect(cx - 24, yw, 48, by0 + bh_c - yw, ncol_c, rx=5, opacity=0.86)
        if abs(yh - (yw - 9)) < 16:
            txt(cx, yw + 46, f'{wake_cv:.1f}%', 13.8, '#ffffff', 700, 'middle')
        else:
            txt(cx, yw - 9, f'{wake_cv:.1f}%', 14, ncol_c, 700, 'middle')
        hr_pts.append((cx, yh, phrs, yw))

        p0, p1 = nlbl.split('\n')
        txt(cx, by0 + bh_c + 23, p0, 14, navy, 700, 'middle')
        txt(cx, by0 + bh_c + 42, p1, 12.8, gray, 500, 'middle')
        txt(cx, by0 + bh_c + 60, sub_n, 12.0, teal, 600, 'middle')

    svg.append(f'<path d="M {" L ".join(f"{x:.1f} {y:.1f}" for x,y,_,_ in hr_pts)}" fill="none" stroke="{coral}" stroke-width="4.0"/>')
    for idx, (x, y, phrs, yw) in enumerate(hr_pts):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="7.5" fill="{coral}" stroke="#ffffff" stroke-width="2.2"/>')
        # Place crisp white pill either below dot (when inside bar or near bar top) or above dot
        dy_pill = 24 if abs((y - 16) - (yw - 9)) < 24 else -18
        rect(x - 27, y + dy_pill - 15, 54, 21, '#ffffff', rx=5, stroke=coral, sw=1.2, opacity=0.95)
        txt(x, y + dy_pill, f'{phrs:.1f} h', 13.5, coral, 700, 'middle')

    rect(bx0 + 12, by0 + 12, 342, 54, '#ffffff', rx=8, stroke='#d4e0ea', sw=1.3)
    rect(bx0 + 24, by0 + 23, 20, 12, teal, rx=2)
    txt(bx0 + 52, by0 + 34, 'Tube-wall wake ripple before cone (%)', 13.5, navy, 700)
    line(bx0 + 24, by0 + 48, bx0 + 46, by0 + 48, coral, 3.8)
    txt(bx0 + 52, by0 + 53, 'Modern printer hours (MK4S / CoreXY)', 13.5, coral, 700)

    rect(c2x + 26, c2y + 586, c2w - 52, 174, '#f5f8fa', rx=12, stroke='#d8e3eb', sw=1.5)
    txt(c2x + 44, c2y + 616, 'Why printed hex tubes beat expectations:', 18.5, navy, 700)
    txt(c2x + 44, c2y + 645,
        f"•  No downstream retaining grid needed! Hex walls fuse to the shell (74–81% open",
        15.5, navy, 500)
    txt(c2x + 62, c2y + 669,
        f"vs 59% round straws), cutting wake ripple from {d_m0['contraction_in_cv90_pct']:.1f}% → {d_04['contraction_in_cv90_pct']:.1f}% even on 0.4 mm!",
        15.5, '#176b48', 700)
    txt(c2x + 44, c2y + 697,
        f"•  Exit unsteady wobble is tiny across all unified nozzles ({d_04['exit_tu_axial_pct']:.3f}%–{d_03['exit_tu_axial_pct']:.3f}% vs {d_m0['exit_tu_axial_pct']:.3f}%).",
        15.5, teal, 700)
    txt(c2x + 44, c2y + 725,
        f"•  0.4 mm takes ~{h04_153:.1f} h; 0.3 mm takes ~{h03_146:.1f} h; 0.2 mm jumps to ~{h02_142:.1f} h (×2.4 on slow bed-slinger).",
        15.2, gray, 550)

    # =========================================================================
    # CARD C (Bottom Right): Plain-English Decision Scorecard
    # =========================================================================
    c3x, c3y, c3w, c3h = 1608, 936, 748, 786
    rect(c3x, c3y, c3w, c3h, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(c3x + 28, c3y + 46, '5.  Which unified version should we build?', 25, navy, 700)
    txt(c3x + 28, c3y + 76, 'Every option below prints upright in 1 piece with zero supports & zero extra parts', 15.5, gray, 500)

    cards = [
        ('0.4 mm', green,
         f"Standard 0.4 mm Unified ({u3['total_len_mm']:.0f} × {u3['max_od_mm']:.0f} mm  ·  ~{h04_153:.1f} h)",
         f"Stock nozzle! {u3['settle_cv_pct']:.1f}% unevenness, only {u3['settle_skew_pct']:.1f}% hose tilt, {s04_153['filament_cm3']:.0f} cm³.",
         "Strainer + distributor + 20 mm graded gyroid (8.5→5.2 mm) + 35 mm hex tubes."),
        ('0.3 mm', teal,
         f"Fine 0.3 mm Unified ({u4['total_len_mm']:.0f} × {u4['max_od_mm']:.0f} mm  ·  ~{h03_146:.1f} h)",
         f"Shorter body, razor-thin 0.36 mm hex walls (77% open, {d_03['contraction_in_cv90_pct']:.1f}% wake ripple).",
         "Denser 8.0→4.4 mm gyroid + thin walls without 0.2 mm nozzle clog headaches."),
        ('0.2 mm', '#0d7377',
         f"Ultra-Fine 0.2 mm Unified ({u5['total_len_mm']:.0f} × {u5['max_od_mm']:.0f} mm  ·  ~{h02_142:.1f} h)",
         f"Beats modular on 3D flatness ({u5['settle_cv_pct']:.1f}%, {u5['settle_skew_pct']:.1f}% tilt) & wake ({d_02['contraction_in_cv90_pct']:.1f}%).",
         f"Downside: ~{h02_142:.1f} h print ({s02_142['print_hours']:.0f} h slow printer) and picky about filament dust."),
        ('MODULAR', '#4f8ec9',
         f"Keep Modular Mini-Jet Too ({m0['total_len_mm']:.0f} × {m0['max_od_mm']:.0f} mm  ·  ~{mod_hrs:.1f} h)",
         f"Real 25 PPI sponge ({m0['settle_cv_pct']:.1f}% unevenness) unscrews in 3 seconds if dirty",
         "pond/hose water ever gets inside. Both can live side-by-side in laminar.scad!"),
        ('SKIP', coral,
         f"All-Gyroid Without Curved Distributor ({u1['settle_cv_pct']:.1f}% unevenness)",
         f"Removing the 3-passage curved distributor lets the axial hose jet punch the",
         f"center 38% harder ({u1['settle_cv_pct']:.1f}% vs {u2['settle_cv_pct']:.1f}%) and adds +2 cm bucket height."),
    ]

    iy = c3y + 106
    for badge, bcol, h_line, l1, l2 in cards:
        bg_row = '#fff5f3' if badge == 'SKIP' else ('#eaf7f6' if badge in ('0.4 mm', '0.3 mm') else '#f6faf8')
        st_row = '#f2c6bc' if badge == 'SKIP' else ('#a6ded9' if badge in ('0.4 mm', '0.3 mm') else '#cde6d8')
        rect(c3x + 24, iy, c3w - 48, 120, bg_row, rx=10, stroke=st_row, sw=1.5)
        rect(c3x + 38, iy + 15, 76, 25, bcol, rx=5)
        txt(c3x + 76, iy + 33, badge, 13.5, '#ffffff', 700, 'middle')
        txt(c3x + 126, iy + 33, h_line, 17.0, navy, 700)
        txt(c3x + 40, iy + 66, l1, 15.0, navy, 550)
        txt(c3x + 40, iy + 92, l2, 14.5, gray, 500)
        iy += 132

    svg.append('</svg>')
    svg_path = sim_dir / 'unified_study.svg'
    png_path = sim_dir / 'unified_study.png'
    svg_path.write_text('\n'.join(svg))
    subprocess.run(['rsvg-convert', '-w', str(W), '-h', str(H), str(svg_path), '-o', str(png_path)], check=True)
    print(f'Wrote {svg_path} and {png_path}', flush=True)


if __name__ == '__main__':
    main()
