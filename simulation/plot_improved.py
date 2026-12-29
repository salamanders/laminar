"""Render real before-vs-after CFD flow comparison for the 3 CAD upgrades.

Reads solved OpenFOAM fields directly from /tmp/laminar_cfd/{hose3d,grid_dns,lip_vof}:
  1. Bent 90-deg hose: H1 (19 mm sponge) vs H4 (9.5 mm Sheet-Gyroid puck + 9.5 mm sponge)
  2. Straw sleeve grid: G0 (49% open + outer gap) vs G2 (63% open + 1.8 mm solid border)
  3. Exit lip wetting: L0_wet (0.65 mm flat rim) vs L1_wet (0.22 mm 45-deg bevel)

Outputs simulation/improved_flow.svg and simulation/improved_flow.png (2400 x 1680).
"""
import base64
import io
import math
import subprocess
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.interpolate import LinearNDInterpolator
from scipy.spatial import cKDTree

from of_io import read_cell_centres, read_internal_scalar, read_internal_vector

CFD_ROOT = Path('/tmp/laminar_cfd')


def make_cmap(stops):
    """Build 256-entry RGB LUT (uint8) from [(t, '#rrggbb'), ...]."""
    ts = np.array([s[0] for s in stops], dtype=np.float64)
    cols = np.array([
        [int(s[1][1:3], 16), int(s[1][3:5], 16), int(s[1][5:7], 16)]
        for s in stops
    ], dtype=np.float64)
    u = np.linspace(0.0, 1.0, 256)
    lut = np.column_stack([np.interp(u, ts, cols[:, k]) for k in range(3)])
    return np.clip(lut, 0, 255).astype(np.uint8)


# Sequential flow-speed colormap matching simulation/flow.png
CMAP_FLOW = make_cmap([
    (0.00, '#071423'),
    (0.18, '#0c2c4a'),
    (0.38, '#0f5c78'),
    (0.56, '#1fa59a'),
    (0.74, '#7be0ae'),
    (0.88, '#f6d55c'),
    (1.00, '#ed553b'),
])

# Diverging colormap centered at 35.4 mm/s ideal uniform flow for straw-inlet disks
CMAP_DIV = make_cmap([
    (0.00, '#10315c'),
    (0.28, '#1f77a8'),
    (0.50, '#5fd1bf'),
    (0.74, '#f7d85e'),
    (1.00, '#e84c3d'),
])

# Crisp water colormap for VOF tip close-up
CMAP_WATER = make_cmap([
    (0.00, '#eef4f8'),
    (0.50, '#6dbce3'),
    (1.00, '#0d6ca8'),
])


def to_data_uri(rgba: np.ndarray) -> str:
    buf = io.BytesIO()
    Image.fromarray(rgba, mode='RGBA').save(buf, format='PNG', optimize=True)
    return 'data:image/png;base64,' + base64.b64encode(buf.getvalue()).decode('ascii')


def apply_lut(val: np.ndarray, vmin: float, vmax: float, lut: np.ndarray, mask: np.ndarray = None,
              bg_rgb=(11, 27, 45), bg_alpha=255) -> np.ndarray:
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


def duct_r_mm(x_mm: np.ndarray) -> np.ndarray:
    """Exact inner bore radius (mm) matching laminar.scad / of_hose3d.py."""
    from flow import guide_f
    x_z0, L_exp = -69.9, 36.0
    x_neck = x_z0 - L_exp  # -105.9
    t_v = np.clip((x_mm - x_neck) / L_exp, 0.0, 1.0)
    r = np.where(x_mm < x_neck, 9.0, np.where(x_mm < -65.2, 9.0 + 21.0 * guide_f(t_v), 30.0))
    t_n = np.clip((x_mm - 12.0) / 62.0, 0.0, 1.0)
    s5 = t_n**3 * (10.0 - 15.0 * t_n + 6.0 * t_n**2)
    r = np.where(x_mm > -65.2, 30.0 - 26.0 * s5, r)
    return r


def sample_hose_meridian(case_dir: Path, x_lim=(-116.0, -34.0), y_lim=(-31.5, 31.5), nx=420, ny=260,
                         gyroid_solid=False):
    C = read_cell_centres(case_dir)
    U = read_internal_vector(case_dir / '200' / 'U', len(C))
    xm, ym, zm = C[:, 0] * 1000.0, C[:, 1] * 1000.0, C[:, 2] * 1000.0
    umag = np.linalg.norm(U, axis=1) * 1000.0  # mm/s

    sel = (np.abs(zm) <= 2.4) & (xm >= x_lim[0] - 4.0) & (xm <= x_lim[1] + 4.0) & (np.abs(ym) <= 32.0)
    pts = np.column_stack([xm[sel], ym[sel]])
    vals = umag[sel]
    tree = cKDTree(pts)

    xs = np.linspace(x_lim[0], x_lim[1], nx)
    ys = np.linspace(y_lim[1], y_lim[0], ny)  # top-to-bottom image rows
    XX, YY = np.meshgrid(xs, ys)
    qpts = np.column_stack([XX.ravel(), YY.ravel()])

    # Inverse-distance blend of k=3 nearest cells for clean CFD shading without blurring sharp gyroid walls
    dists, idxs = tree.query(qpts, k=4)
    w = 1.0 / np.maximum(dists, 0.15)**2
    spd = (np.sum(w * vals[idxs], axis=1) / np.sum(w, axis=1)).reshape(ny, nx)
    d0 = dists[:, 0].reshape(ny, nx)

    rb = duct_r_mm(XX)
    inside = np.abs(YY) <= rb - 0.15

    # Log-scale mapping matching flow.png feel (0.005 .. 0.45 m/s)
    lval = np.log10(np.clip(spd, 5.0, 480.0))
    vmin, vmax = math.log10(8.0), math.log10(420.0)
    rgba = apply_lut(lval, vmin, vmax, CMAP_FLOW, mask=inside, bg_rgb=(9, 25, 43), bg_alpha=0)

    if gyroid_solid:
        # Highlight exact solid Sheet-Gyroid wall cross-section on z=0 plane inside x in [-64.8, -55.5]
        k = 2.0 * math.pi / 11.0
        g = np.abs(np.sin(k * XX) * np.cos(k * YY) + np.sin(k * YY) * np.cos(0.0) + np.sin(0.0) * np.cos(k * XX))
        in_g = inside & (XX >= -64.8) & (XX <= -55.5) & (g <= 0.36)
        rgba[in_g, :3] = [66, 184, 131]  # crisp solid green plastic wall
        rgba[in_g, 3] = 255
        # Also tint thin solid gap where snappyHexMesh carved out plastic (>1.15 mm from nearest cell)
        hole = inside & (XX >= -64.8) & (XX <= -55.5) & (d0 > 0.95)
        rgba[hole, :3] = [66, 184, 131]
        rgba[hole, 3] = 255

    # Highlight annular distributor hub & vanes (exact z=0 section from laminar.scad)
    from flow import guide_f, guide_df
    x_foam_in = -65.2
    z = x_foam_in - XX
    x_neck = -105.9
    x_land = x_neck - 0.8
    z_neck, z_land = x_foam_in - x_neck, x_foam_in - x_land
    t_v = np.clip((z_neck - z) / 36.0, 0.0, 1.0)
    f, df = guide_f(t_v), guide_df(t_v)
    s_hub = np.clip((z - z_land) / 1.5, 0.0, 1.0)
    r_hub = np.where(z > z_land, np.sqrt(np.maximum(0.0, 0.20**2 + (0.80**2 - 0.20**2) * (1.0 - s_hub**2))),
                     0.80 + (3.60 - 0.80) * f)
    obs = inside & (XX >= -68.2) & (XX <= x_foam_in) & False
    hub_mask = inside & (z >= 0.0) & (z <= z_land + 1.5) & (np.abs(YY) <= r_hub)
    obs = obs | hub_mask
    s_vane = np.clip((z - z_land) / 1.1, 0.0, 1.0)
    w_cap = np.sqrt(np.maximum(0.0, 0.28**2 + (0.95**2 - 0.28**2) * (1.0 - s_vane**2)))
    for ri, ro in ((3.15, 10.70), (6.10, 19.75)):
        rc = ri + (ro - ri) * f
        slope = (ro - ri) * df / 36.0
        w_body = (0.95 + (1.10 - 0.95) * f) * np.sqrt(1.0 + slope**2)
        hw = 0.5 * np.where(z > z_land, w_cap, w_body)
        vm = inside & (z >= 0.0) & (z <= z_land + 1.1) & (np.abs(np.abs(YY) - rc) <= hw)
        obs = obs | vm

    rgba[obs, :3] = [218, 114, 48]  # orange annular distributor
    rgba[obs, 3] = 255
    return to_data_uri(rgba)


def sample_hose_disk(case_dir: Path, x_slice_mm: float, half_w_mm=1.2, mode='div', n_px=260,
                     draw_gyroid_wall=False):
    C = read_cell_centres(case_dir)
    U = read_internal_vector(case_dir / '200' / 'U', len(C))
    xm, ym, zm = C[:, 0] * 1000.0, C[:, 1] * 1000.0, C[:, 2] * 1000.0
    sel = (np.abs(xm - x_slice_mm) <= half_w_mm) & (np.hypot(ym, zm) <= 30.2)
    pts = np.column_stack([zm[sel], ym[sel]])
    vals = (np.linalg.norm(U[sel], axis=1) if mode == 'mag' else U[sel, 0]) * 1000.0
    tree = cKDTree(pts)

    gs = np.linspace(-30.5, 30.5, n_px)
    ZZ, YY = np.meshgrid(gs, gs[::-1])  # +Y up (outside of bend / top)
    qpts = np.column_stack([ZZ.ravel(), YY.ravel()])
    dists, idxs = tree.query(qpts, k=4)
    w = 1.0 / np.maximum(dists, 0.12)**2
    fld = (np.sum(w * vals[idxs], axis=1) / np.sum(w, axis=1)).reshape(n_px, n_px)
    disk = np.hypot(ZZ, YY) <= 29.8

    if mode == 'mag':
        lval = np.log10(np.clip(fld, 12.0, 260.0))
        rgba = apply_lut(lval, math.log10(15.0), math.log10(230.0), CMAP_FLOW,
                         mask=disk, bg_rgb=(9, 25, 43), bg_alpha=0)
        if draw_gyroid_wall:
            # Draw exact analytic Sheet-Gyroid wall intersection at x = x_slice_mm!
            k = 2.0 * math.pi / 11.0
            g = np.abs(np.sin(k * x_slice_mm) * np.cos(k * YY) +
                       np.sin(k * YY) * np.cos(k * ZZ) +
                       np.sin(k * ZZ) * np.cos(k * x_slice_mm))
            wall = disk & (g <= 0.36)
            rgba[wall, :3] = [66, 184, 131]
            rgba[wall, 3] = 255
    else:
        rgba = apply_lut(fld, 27.0, 43.8, CMAP_DIV, mask=disk, bg_rgb=(9, 25, 43), bg_alpha=0)
    return to_data_uri(rgba)


def sample_grid_dns(case_dir: Path, grid_open=2.0, grid_web=0.85, wall_blocker=False,
                    x_lim=(-8.0, 12.0), nx=420, ny=260):
    C = read_cell_centres(case_dir)
    U = read_internal_vector(case_dir / '0.6' / 'U', len(C))
    xm, rm = C[:, 0] * 1000.0, np.hypot(C[:, 1], C[:, 2]) * 1000.0
    ux = U[:, 0] * 1000.0  # mm/s

    sel = (xm >= x_lim[0] - 2.0) & (xm <= x_lim[1] + 2.0) & (rm <= 30.2)
    pts = np.column_stack([xm[sel], rm[sel]])
    vals = ux[sel]
    interp = LinearNDInterpolator(pts, vals, fill_value=0.0)

    xs = np.linspace(x_lim[0], x_lim[1], nx)
    ys = np.linspace(30.0, -30.0, ny)  # mirrored full pipe height (-30 .. +30 mm)
    XX, YY = np.meshgrid(xs, ys)
    RR = np.abs(YY)
    fld = interp(XX, RR)
    fld = np.nan_to_num(fld, nan=0.0)

    # Mask exact straw walls & retaining grid bars from of_grid_dns.py
    straw_walls = []
    rc = 1.68
    while rc + 0.6 <= 28.3:
        straw_walls.append((rc, rc + 0.6))
        rc += 3.96
    pitch = grid_open + grid_web
    hw = 0.5 * grid_web
    grid_bars = []
    k = 0
    r_max_grid = 28.2 if wall_blocker else 29.7
    while True:
        rg = (k + 0.5) * pitch
        if rg + hw >= r_max_grid - 0.25:
            break
        if rg - hw > 0.25:
            grid_bars.append((rg - hw, rg + hw))
        k += 1

    solid = np.zeros_like(XX, dtype=bool)
    in_s = (XX >= -22.0) & (XX <= -1.2)
    for r0, r1 in straw_walls:
        solid |= in_s & (RR >= r0) & (RR <= r1)
    in_g = (XX >= -1.05) & (XX <= 0.0)
    for r0, r1 in grid_bars:
        solid |= in_g & (RR >= r0) & (RR <= r1)
    if wall_blocker:
        solid |= (XX >= -1.2) & (XX <= 0.0) & (RR >= 28.2)

    rgba = apply_lut(fld, 0.0, 74.0, CMAP_FLOW, mask=~solid, bg_rgb=(22, 36, 52), bg_alpha=255)
    # Tint blocker rim bright teal so the new wall-gap ring stands out immediately
    if wall_blocker:
        rim = (XX >= -1.2) & (XX <= 0.0) & (RR >= 28.2)
        rgba[rim, :3] = [42, 196, 168]
        rgba[rim, 3] = 255
    return to_data_uri(rgba)


def sample_lip_vof(case_dir: Path, lip_flat_mm: float, x_lim=(-0.45, 1.55), r_lim=(3.55, 4.78),
                   nx=360, ny=220):
    C = read_cell_centres(case_dir)
    a = read_internal_scalar(case_dir / '0.05' / 'alpha.water', len(C))
    xm, rm = C[:, 0] * 1000.0, np.hypot(C[:, 1], C[:, 2]) * 1000.0

    sel = (xm >= 0.0) & (xm <= x_lim[1] + 0.3) & (rm >= r_lim[0] - 0.15) & (rm <= r_lim[1] + 0.15)
    pts = np.column_stack([xm[sel], rm[sel]])
    vals = a[sel]
    interp = LinearNDInterpolator(pts, vals, fill_value=0.0)
    tree = cKDTree(pts)

    xs = np.linspace(x_lim[0], x_lim[1], nx)
    rs = np.linspace(r_lim[1], r_lim[0], ny)  # top=outer air (4.78 mm), bottom=inside water (3.55 mm)
    XX, RR = np.meshgrid(xs, rs)
    af = interp(XX, RR)
    # Seamless fill up to exact exit wall face x = 0 from first cell column (x_col0 ~ 0.12 mm)
    x_col0 = float(np.min(xm))
    near_edge = (XX >= 0.0) & (XX <= x_col0 + 0.02)
    if np.any(near_edge):
        _, idx_e = tree.query(np.column_stack([XX[near_edge], RR[near_edge]]))
        af[near_edge] = vals[idx_e]
    af = np.clip(np.nan_to_num(af, nan=0.0), 0.0, 1.0)

    # Smooth visual shading for water (blue) vs air (pale slate) + exact solid plastic nozzle geometry
    rgba = apply_lut(af, 0.0, 1.0, CMAP_WATER)

    # Solid plastic nozzle wall on left (x < 0):
    # - bore inside r < 4.00 mm is water
    # - solid wall starts at r = 4.00 mm up to outer bevel slope (45-deg for new 0.22 mm, 27-deg for old 0.65 mm)
    bevel_deg = 27.0 if lip_flat_mm > 0.4 else 45.0
    r_outer_wall = 4.00 + lip_flat_mm + np.maximum(0.0, -XX) * math.tan(math.radians(bevel_deg))
    in_plastic = (XX <= 0.0) & (RR >= 4.00) & (RR <= r_outer_wall)
    in_bore_water = (XX <= 0.0) & (RR < 4.00)
    in_back_air = (XX <= 0.0) & (RR > r_outer_wall)

    rgba[in_bore_water, :3] = [13, 108, 168]
    rgba[in_back_air, :3] = [238, 244, 248]
    rgba[in_plastic, :3] = [84, 108, 128]
    if lip_flat_mm < 0.4:
        rgba[in_plastic, :3] = [18, 138, 130]  # highlight new beveled tip in teal

    # Draw crisp dark-blue free-surface contour line right along alpha = 0.5 in x >= 0
    is_surf = (XX >= 0.0) & (np.abs(af - 0.5) < 0.14)
    rgba[is_surf, :3] = [8, 46, 82]

    # Exact sub-cell interpolated wet contact foot r_wet_mm at alpha = 0.25 on first axial column
    col0 = np.abs(xm - x_col0) < 0.03
    rs0, a0 = rm[col0], a[col0]
    ord0 = np.argsort(rs0)
    rs0, a0 = rs0[ord0], a0[ord0]
    wet = np.flatnonzero(a0 >= 0.25)
    if len(wet):
        kl = wet[-1]
        if kl + 1 < len(rs0) and a0[kl] > a0[kl + 1]:
            frac = (a0[kl] - 0.25) / (a0[kl] - a0[kl + 1])
            r_wet = float(rs0[kl] + frac * (rs0[kl + 1] - rs0[kl]))
        else:
            r_wet = float(rs0[kl])
    else:
        r_wet = 4.0
    return to_data_uri(rgba), r_wet


def main():
    print('Sampling real OpenFOAM fields...', flush=True)
    uri_h1_side = sample_hose_meridian(CFD_ROOT / 'hose3d' / 'H1_curved90_4spoke_19mm_foam', gyroid_solid=False)
    uri_h4_side = sample_hose_meridian(CFD_ROOT / 'hose3d' / 'H4_curved90_postvane_gyroid_10foam', gyroid_solid=True)
    uri_h4_gyr  = sample_hose_disk(CFD_ROOT / 'hose3d' / 'H4_curved90_postvane_gyroid_10foam', -60.0, 0.45, mode='mag', draw_gyroid_wall=True)
    uri_h1_disk = sample_hose_disk(CFD_ROOT / 'hose3d' / 'H1_curved90_4spoke_19mm_foam', -46.6, 1.4, mode='div')
    uri_h4_disk = sample_hose_disk(CFD_ROOT / 'hose3d' / 'H4_curved90_postvane_gyroid_10foam', -46.6, 1.4, mode='div')

    uri_g0 = sample_grid_dns(CFD_ROOT / 'grid_dns' / 'G0_baseline_49pct_open_wallgap', grid_open=2.0, grid_web=0.85, wall_blocker=False)
    uri_g2 = sample_grid_dns(CFD_ROOT / 'grid_dns' / 'G2_open63pct_grid_plus_blocker', grid_open=2.3, grid_web=0.60, wall_blocker=True)

    uri_l0, rwet0 = sample_lip_vof(CFD_ROOT / 'lip_vof' / 'L0_wet_land1p6_flat0p65_scuffed35', lip_flat_mm=0.65)
    uri_l1, rwet1 = sample_lip_vof(CFD_ROOT / 'lip_vof' / 'L1_wet_land0p4_rim0p22_scuffed35', lip_flat_mm=0.22)
    print(f'Lip contact r_wet: old={rwet0:.3f} mm, new={rwet1:.3f} mm', flush=True)

    # Colorbar data URIs
    cb_flow_uri = to_data_uri(apply_lut(np.tile(np.linspace(0, 1, 256)[None, :], (16, 1)), 0, 1, CMAP_FLOW))
    cb_div_uri  = to_data_uri(apply_lut(np.tile(np.linspace(0, 1, 256)[None, :], (16, 1)), 0, 1, CMAP_DIV))

    W, H = 2400, 1680
    dark_bg, navy, gray, light_bg = '#09192b', '#14293a', '#4d6578', '#eef3f7'
    sky, teal, coral, amber, green, white, muted = '#65e3d5', '#008c84', '#ed553b', '#f4a261', '#42b883', '#f2f7fa', '#adc5d8'

    svg = [f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
<title>Before and after flow comparison with gyroid puck, upgraded straw grid, and beveled nozzle tip</title>
<style>text{{font-family:'Avenir Next','Segoe UI',Helvetica,Arial,sans-serif}}</style>
<rect width="{W}" height="{H}" fill="{light_bg}"/>
<rect width="{W}" height="890" fill="{dark_bg}"/>''']

    def esc(s):
        return str(s).replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')

    def txt(x, y, s, size=22, color=white, weight=500, anchor='start'):
        svg.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" fill="{color}" '
                   f'font-weight="{weight}" font-size="{size}">{esc(s)}</text>')

    def line(x1, y1, x2, y2, color='#5f7a91', w=1.5, dash=''):
        d = f' stroke-dasharray="{dash}"' if dash else ''
        svg.append(f'<path d="M{x1:.1f} {y1:.1f} L{x2:.1f} {y2:.1f}" fill="none" stroke="{color}" stroke-width="{w}"{d}/>')

    def rect(x, y, w, h, fill, rx=0, stroke='none', sw=0):
        st = f' stroke="{stroke}" stroke-width="{sw}"' if stroke != 'none' else ''
        svg.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" fill="{fill}"{st}/>')

    # Header
    txt(64, 56, 'BEFORE & AFTER   /   REAL CFD FLOW SNAPSHOTS OF YOUR 3 NEW CAD UPGRADES', 21, sky, 700)
    txt(64, 114, 'How the Gyroid puck, new sleeve grid & beveled tip improve the water', 48, white, 700)
    txt(64, 152, 'Plotted straight from the solved 3D bent-hose, straw-grid & water-in-air nozzle simulations (6 L/min; wet-tip stress test: 3 L/min)', 21, muted, 500)

    # =========================================================================
    # SECTION 1 (Top Dark Showcase): Bent 90-deg Hose + Gyroid Puck (H1 vs H4)
    # =========================================================================
    txt(64, 208, '1.  Bent 90° garden hose: sponge only (OLD) vs. 9.5 mm Gyroid puck + thin sponge (NEW)', 28, white, 700)

    # Left side-cutaways: x = -116..-34 mm (82 mm span), y = -31.5..+31.5 mm (63 mm span)
    sx, sw_px, sh_px = 64, 710, 250
    sy_old, sy_new = 258, 558

    def x_to_px(xmm):
        return sx + (xmm - (-116.0)) / 82.0 * sw_px

    # Labels above each cutaway
    rect(sx, sy_old - 30, 88, 24, coral, rx=5)
    txt(sx + 44, sy_old - 12, 'OLD (H1)', 15, '#ffffff', 700, 'middle')
    txt(sx + 100, sy_old - 12, '19 mm sponge only  ·  curved hose dumps more water down top half', 18, muted, 500)

    rect(sx, sy_new - 30, 88, 24, green, rx=5)
    txt(sx + 44, sy_new - 12, 'NEW (H4)', 15, '#072217', 700, 'middle')
    txt(sx + 100, sy_new - 12, '9.5 mm Gyroid puck + 9.5 mm sponge  ·  shuttles water sideways', 18, sky, 600)

    # Embedded flow cutaway images
    svg.append(f'<image x="{sx}" y="{sy_old}" width="{sw_px}" height="{sh_px}" preserveAspectRatio="none" href="{uri_h1_side}"/>')
    svg.append(f'<image x="{sx}" y="{sy_new}" width="{sw_px}" height="{sh_px}" preserveAspectRatio="none" href="{uri_h4_side}"/>')

    # Zone boundary lines (x = -65.2 foam/gyroid start, -55.5 gyroid end, -46.2 straw start)
    for y0 in (sy_old, sy_new):
        for xm_b in (-65.2, -46.2):
            px_b = x_to_px(xm_b)
            line(px_b, y0, px_b, y0 + sh_px, '#dce8f0', 1.6, '5,4')
    line(x_to_px(-55.5), sy_new, x_to_px(-55.5), sy_new + sh_px, '#72e3a8', 2.0, '5,4')

    # Zone headers under cutaways
    txt(x_to_px(-90), sy_new + sh_px + 22, 'Orange distributor', 16, '#f4a261', 600, 'middle')
    txt(x_to_px(-60.3), sy_new + sh_px + 22, 'Gyroid', 16, green, 700, 'middle')
    txt(x_to_px(-50.8), sy_new + sh_px + 22, 'Foam', 16, '#65e3d5', 600, 'middle')
    txt(x_to_px(-39.5), sy_new + sh_px + 22, 'Straws →', 16, white, 600, 'middle')

    # Side-cutaway colorbar placed cleanly at bottom below zone labels
    rect(sx, 846, 220, 12, '#071423', rx=3)
    svg.append(f'<image x="{sx}" y="846" width="220" height="12" preserveAspectRatio="none" href="{cb_flow_uri}"/>')
    txt(sx + 232, 857, 'Side-cutaway water speed: 8 → 420 mm/s (log scale)', 15.5, muted, 500)

    # Vertical dashed divider separating cutaways from 3 cross-section circles
    line(820, 226, 820, 860, '#1d3954', 2.0)

    # Right triptych: 3 end-on circular slices!
    d_sz = 340
    # 1) Inside Gyroid puck (H4 at x = -60 mm)
    gx1, gy1 = 875, 290
    txt(gx1 + d_sz / 2, gy1 - 38, 'Inside new Gyroid puck', 21, green, 700, 'middle')
    txt(gx1 + d_sz / 2, gy1 - 14, 'Actual cross-cut (x = −60 mm)', 16.5, muted, 500, 'middle')
    svg.append(f'<image x="{gx1}" y="{gy1}" width="{d_sz}" height="{d_sz}" href="{uri_h4_gyr}"/>')
    svg.append(f'<circle cx="{gx1 + d_sz/2}" cy="{gy1 + d_sz/2}" r="{d_sz/2 - 2}" fill="none" stroke="{green}" stroke-width="3.2"/>')
    txt(gx1 + d_sz / 2, gy1 + d_sz + 28, 'Green = solid plastic walls', 16.5, green, 600, 'middle')
    txt(gx1 + d_sz / 2, gy1 + d_sz + 52, 'Twisting tunnels mix flow sideways', 16, muted, 500, 'middle')
    txt(gx1 + d_sz / 2, gy1 + d_sz + 76, 'Zero extra bucket height (+0.6 mm)', 16, sky, 600, 'middle')

    # 2) OLD entering straws (H1 at x = -46.6 mm)
    dx1, dy1 = 1345, 290
    txt(dx1 + d_sz / 2, dy1 - 38, 'OLD: entering straws (H1)', 21, coral, 700, 'middle')
    txt(dx1 + d_sz / 2, dy1 - 14, '19 mm sponge only  ·  14.3% lopsided', 16.5, muted, 500, 'middle')
    svg.append(f'<image x="{dx1}" y="{dy1}" width="{d_sz}" height="{d_sz}" href="{uri_h1_disk}"/>')
    svg.append(f'<circle cx="{dx1 + d_sz/2}" cy="{dy1 + d_sz/2}" r="{d_sz/2 - 2}" fill="none" stroke="{coral}" stroke-width="3.2"/>')
    txt(dx1 + d_sz / 2, dy1 + d_sz + 28, 'Noticeable orange/blue tilt', 16.5, '#ff9884', 600, 'middle')
    txt(dx1 + d_sz / 2, dy1 + d_sz + 52, 'from the 90° garden-hose bend', 16, muted, 500, 'middle')

    # Arrow between H1 and H4 disks
    txt(1735, dy1 + d_sz / 2 + 8, '→', 44, sky, 700, 'middle')

    # 3) NEW entering straws (H4 at x = -46.6 mm)
    dx2, dy2 = 1790, 290
    txt(dx2 + d_sz / 2, dy2 - 38, 'NEW: entering straws (H4)', 21, sky, 700, 'middle')
    txt(dx2 + d_sz / 2, dy2 - 14, 'Gyroid + 9.5 mm sponge  ·  8.4% lopsided', 16.5, muted, 500, 'middle')
    svg.append(f'<image x="{dx2}" y="{dy2}" width="{d_sz}" height="{d_sz}" href="{uri_h4_disk}"/>')
    svg.append(f'<circle cx="{dx2 + d_sz/2}" cy="{dy2 + d_sz/2}" r="{d_sz/2 - 2}" fill="none" stroke="{sky}" stroke-width="3.2"/>')
    txt(dx2 + d_sz / 2, dy2 + d_sz + 28, '41% flatter side-to-side', 16.5, sky, 600, 'middle')
    txt(dx2 + d_sz / 2, dy2 + d_sz + 52, 'tiny ripples fade inside the 45 mm straws', 16, muted, 500, 'middle')

    # Shared colorbar beneath the two straw-inlet disks
    cbx, cby, cbw = 1390, 742, 690
    svg.append(f'<image x="{cbx}" y="{cby}" width="{cbw}" height="18" preserveAspectRatio="none" href="{cb_div_uri}"/>')
    rect(cbx, cby, cbw, 18, 'none', rx=0, stroke='#45627d', sw=1.2)
    txt(cbx, cby + 40, '27 mm/s (slow)', 16, '#8ac6ea', 600, 'start')
    txt(cbx + cbw / 2, cby + 40, '35.4 mm/s (ideal uniform)', 16, sky, 700, 'middle')
    txt(cbx + cbw, cby + 40, '44 mm/s (fast)', 16, '#ff9884', 600, 'end')
    txt(cbx + cbw / 2, cby + 68, 'End-on water speed right where the cocktail straws begin (x = −46.6 mm)', 16.5, muted, 500, 'middle')

    # =========================================================================
    # SECTION 2 (Bottom-Left Card): Upgraded Straw Sleeve Grid (G0 vs G2)
    # =========================================================================
    cx2, cy2, cw2, ch2 = 48, 922, 1138, 720
    rect(cx2, cy2, cw2, ch2, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(cx2 + 34, cy2 + 48, '2.  New straw sleeve grid (sleeve.stl)', 29, navy, 700)
    txt(cx2 + 34, cy2 + 80, 'Actual side-cutaway flow leaving the straws into the settling space (x = −8 to +12 mm, mirrored full height)', 18.5, gray, 500)

    gx_img, gw_img, gh_img = cx2 + 36, 760, 232
    gy_old, gy_new = cy2 + 132, cy2 + 422

    rect(gx_img, gy_old - 28, 92, 22, coral, rx=4)
    txt(gx_img + 46, gy_old - 12, 'OLD (G0)', 14.5, '#ffffff', 700, 'middle')
    txt(gx_img + 104, gy_old - 12, '49% open grid  ·  no outer border ring', 17.5, navy, 600)

    rect(gx_img, gy_new - 28, 92, 22, teal, rx=4)
    txt(gx_img + 46, gy_new - 12, 'NEW (G2)', 14.5, '#ffffff', 700, 'middle')
    txt(gx_img + 104, gy_new - 12, '63% open slim grid (2.3 / 0.60 mm)  +  1.8 mm solid border', 17.5, navy, 600)

    svg.append(f'<image x="{gx_img}" y="{gy_old}" width="{gw_img}" height="{gh_img}" preserveAspectRatio="none" href="{uri_g0}"/>')
    svg.append(f'<image x="{gx_img}" y="{gy_new}" width="{gw_img}" height="{gh_img}" preserveAspectRatio="none" href="{uri_g2}"/>')
    rect(gx_img, gy_old, gw_img, gh_img, 'none', stroke='#b8c7d4', sw=1.5)
    rect(gx_img, gy_new, gw_img, gh_img, 'none', stroke='#b8c7d4', sw=1.5)

    # Highlight the outer-edge shortcut right along r = 27..30 mm in G0 (exact top & bottom 12 px!)
    x_grid_px = gx_img + (0.0 - (-8.0)) / 20.0 * gw_img
    line(x_grid_px, gy_old, x_grid_px, gy_old + gh_img, '#ffffff', 1.4, '4,4')
    line(x_grid_px, gy_new, x_grid_px, gy_new + gh_img, '#ffffff', 1.4, '4,4')
    svg.append(f'<rect x="{x_grid_px + 2:.1f}" y="{gy_old + 1:.1f}" width="215" height="12" fill="none" stroke="#ffdf6e" stroke-width="2.5" stroke-dasharray="6,3"/>')
    svg.append(f'<rect x="{x_grid_px + 2:.1f}" y="{gy_old + gh_img - 13:.1f}" width="215" height="12" fill="none" stroke="#ffdf6e" stroke-width="2.5" stroke-dasharray="6,3"/>')

    # Right callout column in Card 2
    kx2 = gx_img + gw_img + 26
    rect(kx2, gy_old, 280, 232, '#fff5f3', rx=10, stroke='#f3c8be', sw=1.5)
    txt(kx2 + 16, gy_old + 32, 'Outer-edge leak', 19, coral, 700)
    for li_t, s_t in enumerate([
        'Round straws leave gaps',
        'against the round wall.',
        'Water shoots through',
        '2.05× faster than the',
        'straws (red stripes',
        'inside yellow boxes).',
    ]):
        txt(kx2 + 16, gy_old + 64 + li_t * 25, s_t, 16.5, navy, 500)

    rect(kx2, gy_new, 280, 232, '#eefaf8', rx=10, stroke='#b4e3db', sw=1.5)
    txt(kx2 + 16, gy_new + 32, 'Leak blocked!', 19, teal, 700)
    for li_t, s_t in enumerate([
        'Teal 1.8 mm solid ring',
        'seals off the outer gap',
        '(0.15× instead of 2.05×).',
        'Slimmer 0.60 mm ribs',
        'cut wake wobble in half',
        '(3.67% → 1.75%).',
    ]):
        txt(kx2 + 16, gy_new + 64 + li_t * 25, s_t, 16.5, navy, 500)

    # Colorbar at bottom of Card 2
    svg.append(f'<image x="{gx_img}" y="{cy2 + 675}" width="260" height="14" preserveAspectRatio="none" href="{cb_flow_uri}"/>')
    txt(gx_img + 272, cy2 + 687, 'Axial water speed: 0 → 74 mm/s (straws on left, settling space on right)', 15.5, gray, 550)

    # =========================================================================
    # SECTION 3 (Bottom-Right Card): New 45-deg Beveled Nozzle Tip (L0 vs L1)
    # =========================================================================
    cx3, cy3, cw3, ch3 = 1214, 922, 1138, 720
    rect(cx3, cy3, cw3, ch3, '#ffffff', rx=16, stroke='#d2dde6', sw=2)
    txt(cx3 + 34, cy3 + 48, '3.  New 45°-beveled nozzle tip (nozzle.stl)', 29, navy, 700)
    txt(cx3 + 34, cy3 + 80, 'Zoomed-in water-in-air exit corner during low-flow wet-plastic stress test (3 L/min, 35° wetting)', 18.5, gray, 500)

    lx_img_w, lx_img_h = 515, 325
    lx1, lx2, ly_img = cx3 + 36, cx3 + 586, cy3 + 148

    # Old lip panel
    rect(lx1, ly_img - 30, 102, 23, coral, rx=4)
    txt(lx1 + 51, ly_img - 13, 'OLD (L0_wet)', 14.5, '#ffffff', 700, 'middle')
    txt(lx1 + 114, ly_img - 13, '0.65 mm wide flat shelf', 17.5, navy, 600)
    svg.append(f'<image x="{lx1}" y="{ly_img}" width="{lx_img_w}" height="{lx_img_h}" preserveAspectRatio="none" href="{uri_l0}"/>')
    rect(lx1, ly_img, lx_img_w, lx_img_h, 'none', stroke='#b8c7d4', sw=1.8)

    # New lip panel
    rect(lx2, ly_img - 30, 102, 23, teal, rx=4)
    txt(lx2 + 51, ly_img - 13, 'NEW (L1_wet)', 14.5, '#ffffff', 700, 'middle')
    txt(lx2 + 114, ly_img - 13, '0.22–0.25 mm 45° bevel', 17.5, navy, 600)
    svg.append(f'<image x="{lx2}" y="{ly_img}" width="{lx_img_w}" height="{lx_img_h}" preserveAspectRatio="none" href="{uri_l1}"/>')
    rect(lx2, ly_img, lx_img_w, lx_img_h, 'none', stroke='#b8c7d4', sw=1.8)

    # Helper to convert (x_mm, r_mm) to SVG coords inside lip zoom box (x: -0.45..1.55, r: 3.55..4.78)
    def lip_pt(bx, xmm, rmm):
        return (bx + (xmm - (-0.45)) / 2.00 * lx_img_w,
                ly_img + (4.78 - rmm) / 1.23 * lx_img_h)

    # Annotate bore corner r = 4.00 mm dashed line & contact creep arrow with crisp pill label
    for bx, rwet, creep_lbl, col_m in [
        (lx1, rwet0, '0.47 mm sideways creep', coral),
        (lx2, rwet1, '0.28 mm creep (−40%)', teal),
    ]:
        px0, py_bore = lip_pt(bx, 0.0, 4.00)
        px_end, _ = lip_pt(bx, 1.55, 4.00)
        line(bx, py_bore, px_end, py_bore, '#1b354d', 1.4, '5,4')
        _, py_wet = lip_pt(bx, 0.0, rwet)
        # Bracket right on the exit face showing sideways clinging height
        ax = px0 + 16
        line(ax, py_bore, ax, py_wet, col_m, 3.8)
        line(ax - 7, py_wet, ax + 7, py_wet, col_m, 3.2)
        line(ax - 7, py_bore, ax + 7, py_bore, col_m, 3.2)
        # White pill badge tucked neatly into the ambient air above the meniscus curve
        pill_x = bx + 168
        pill_y = py_wet - 58
        rect(pill_x, pill_y, 212, 30, '#ffffff', rx=6, stroke=col_m, sw=1.8)
        txt(pill_x + 106, pill_y + 21, creep_lbl, 15.5, col_m, 700, 'middle')
        line(pill_x, pill_y + 22, ax + 6, py_wet + 2, col_m, 1.8, '4,3')
        # Water / Air labels
        txt(bx + 485, ly_img + 128, 'Ambient air', 17, '#587185', 600, 'end')
        txt(bx + 260, ly_img + lx_img_h - 28, 'Water jet (moving right →)', 17, '#ffffff', 700)
        txt(bx + 12, ly_img + 150, 'Plastic', 15, '#ffffff', 700)

    # Bottom takeaway strip in Card 3
    rect(cx3 + 36, cy3 + 506, 1065, 174, '#f5f8fa', rx=12, stroke='#d8e3eb', sw=1.5)
    txt(cx3 + 58, cy3 + 542, 'Why this matters in real outdoor use:', 20, navy, 700)
    txt(cx3 + 58, cy3 + 576, '•  Less “teapot dribbling”: cutting the wide flat shelf down to a crisp 0.25 mm 45° bevel limits', 18, navy, 500)
    txt(cx3 + 78, cy3 + 602, 'how far water can cling sideways if the tip gets wet or scuffed (0.47 → 0.28 mm, −40%).', 18, gray, 500)
    txt(cx3 + 58, cy3 + 634, '•  Faster smoothing in air: trimming the straight inner throat from 1.6 → 0.4 mm lets the slow', 18, navy, 500)
    txt(cx3 + 78, cy3 + 660, 'outer water skin speed up to match the core 5.6 mm sooner at normal 6 L/min flow.', 18, gray, 500)

    svg.append('</svg>')
    sim_dir = Path(__file__).resolve().parent
    svg_path = sim_dir / 'improved_flow.svg'
    png_path = sim_dir / 'improved_flow.png'
    svg_path.write_text('\n'.join(svg))
    subprocess.run(['rsvg-convert', '-w', str(W), '-h', str(H), str(svg_path), '-o', str(png_path)], check=True)
    print(f'Wrote {svg_path} and {png_path}', flush=True)


if __name__ == '__main__':
    main()
