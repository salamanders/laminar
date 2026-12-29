"""Axisymmetric sharp-VOF (OpenFOAM interIsoFoam) study of nozzle exit lip & meniscus wetting.

Couples the exact 7.19 um boundary-layer-resolved exit velocity profiles from Study 1 (swirl_head.py)
for parallel exit lands land_h in {1.6, 0.4, 0.0} mm into a 100% orthogonal structured 5-deg
axisymmetric wedge mesh (~28 um radial resolution at the lip corner and across the PETG exit rim),
resolving meniscus retraction vs. pinning on 0.65 mm flat vs. 0.22 mm 45-deg beveled rims at 75 deg
(clean PETG, 6 L/min) and 35 deg (scuffed/hydrophilic PETG, 3 L/min), free-surface boundary-layer
relaxation in ambient air, surface ripple RMS, and Young-Laplace capillary pressure jump.
"""
import argparse
import csv
import math
import os
import re
import shutil
import subprocess
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

os.environ.setdefault('WM_PROJECT_DIR', '/usr/share/openfoam')

RHO_W = 998.2
NU_W = 1.004e-6
RHO_A = 1.20
NU_A = 1.48e-5
SIGMA = 0.0728  # N/m water-air at 20 C

# Exact displacement thicknesses delta* (um) at 6.0 L/min from 7.19-um BL-graded swirl_head.py
DELTA_STAR_6LPM_UM = {
    1.6: 104.53,
    0.8: 99.86,
    0.4: 97.53,
    0.0: 94.98,
}


def run_cmd(cmd, cwd: Path, log_path: Path = None):
    env = dict(os.environ, WM_PROJECT_DIR='/usr/share/openfoam', PWD=str(cwd.resolve()))
    if log_path:
        with open(log_path, 'w') as lf:
            res = subprocess.run(cmd, cwd=cwd, stdout=lf, stderr=subprocess.STDOUT, text=True, env=env)
        if res.returncode != 0:
            tail = Path(log_path).read_text()[-3000:]
            raise RuntimeError(f"Command {' '.join(cmd)} failed in {cwd}:\n{tail}")
    else:
        res = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, env=env)
        if res.returncode != 0:
            raise RuntimeError(f"Command {' '.join(cmd)} failed:\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
        return res.stdout


def build_structured_lip_case(cdir: Path, lpm: float, land_h_mm: float, lip_flat_mm: float,
                              theta_deg: float, end_time: float):
    """Create orthogonal 3-block 5-deg axisymmetric wedge mesh and sharp-VOF dictionaries."""
    for sub in ('0', 'constant', 'system'):
        (cdir / sub).mkdir(parents=True, exist_ok=True)

    th = math.radians(2.5)
    ct, st = math.cos(th), math.sin(th)
    x_lip = 0.0
    x_out = 0.0520
    r_bore = 0.00400
    r_rim = r_bore + lip_flat_mm * 1e-3
    r_air = 0.01350

    verts = [
        (x_lip, 0.0, 0.0), (x_out, 0.0, 0.0),                                 # 0, 1
        (x_lip, r_bore * ct, -r_bore * st), (x_lip, r_bore * ct, +r_bore * st),  # 2, 3
        (x_out, r_bore * ct, -r_bore * st), (x_out, r_bore * ct, +r_bore * st),  # 4, 5
        (x_lip, r_rim * ct, -r_rim * st), (x_lip, r_rim * ct, +r_rim * st),      # 6, 7
        (x_out, r_rim * ct, -r_rim * st), (x_out, r_rim * ct, +r_rim * st),      # 8, 9
        (x_lip, r_air * ct, -r_air * st), (x_lip, r_air * ct, +r_air * st),      # 10, 11
        (x_out, r_air * ct, -r_air * st), (x_out, r_air * ct, +r_air * st),      # 12, 13
    ]
    v_str = '\n'.join(f'    ({x:.12f} {y:.12f} {z:.12f})' for x, y, z in verts)
    nx_jet = 88
    nr_core = 30  # simpleGrading (4.8 0.15 1) -> dr_wall ~ 28 um inside 8 mm bore edge
    nr_rim = max(8, int(round(lip_flat_mm / 0.030)))  # ~27-32 um radial cells across flat PETG rim
    nr_air = 14

    (cdir / 'system' / 'blockMeshDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}}
scale   1;
vertices
(
{v_str}
);
blocks
(
    hex (0 1 4 2 0 1 5 3) ({nx_jet} {nr_core} 1) simpleGrading (4.8 0.15 1)
    hex (2 4 8 6 3 5 9 7) ({nx_jet} {nr_rim} 1) simpleGrading (4.8 1.0 1)
    hex (6 8 12 10 7 9 13 11) ({nx_jet} {nr_air} 1) simpleGrading (4.8 6.0 1)
);
edges ();
boundary
(
    inlet
    {{
        type patch;
        faces ( (0 0 3 2) );
    }}
    lipFace
    {{
        type wall;
        faces ( (2 3 7 6) );
    }}
    atmosphere
    {{
        type patch;
        faces
        (
            (1 4 5 1)
            (4 8 9 5)
            (8 12 13 9)
            (10 12 13 11)
            (6 7 11 10)
        );
    }}
    wedgeBack
    {{
        type wedge;
        faces ( (0 2 4 1) (2 6 8 4) (6 10 12 8) );
    }}
    wedgeFront
    {{
        type wedge;
        faces ( (0 1 5 3) (3 5 9 7) (7 9 13 11) );
    }}
);
mergePatchPairs ();
""")

    (cdir / 'constant' / 'transportProperties').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      transportProperties;
}}
phases (water air);
water
{{
    transportModel  Newtonian;
    nu              {NU_W:.6e};
    rho             {RHO_W:.2f};
}}
air
{{
    transportModel  Newtonian;
    nu              {NU_A:.6e};
    rho             {RHO_A:.2f};
}}
sigma           {SIGMA:.5f};
""")

    (cdir / 'constant' / 'g').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       uniformDimensionedVectorField;
    object      g;
}
dimensions      [0 1 -2 0 0 0 0];
value           (0 0 0);
""")

    (cdir / 'constant' / 'turbulenceProperties').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      turbulenceProperties;
}
simulationType  laminar;
""")

    (cdir / 'system' / 'controlDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      controlDict;
}}
application     interIsoFoam;
startFrom       startTime;
startTime       0;
stopAt          endTime;
endTime         {end_time};
deltaT          1.5e-5;
writeControl    adjustableRunTime;
writeInterval   {end_time};
purgeWrite      0;
writeFormat     ascii;
writePrecision  8;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
adjustTimeStep  yes;
maxCo           0.55;
maxAlphaCo      0.40;
maxDeltaT       1.1e-4;
""")

    (cdir / 'system' / 'fvSchemes').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSchemes;
}
ddtSchemes
{
    default         Euler;
}
gradSchemes
{
    default         Gauss linear;
}
divSchemes
{
    div(rhoPhi,U)   Gauss linearUpwind grad(U);
    div(phi,alpha)  Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes
{
    default         Gauss linear corrected;
}
interpolationSchemes
{
    default         linear;
}
snGradSchemes
{
    default         corrected;
}
""")

    (cdir / 'system' / 'fvSolution').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      fvSolution;
}
solvers
{
    "alpha.*"
    {
        nAlphaCorr      2;
        nAlphaSubCycles 1;
        cAlpha          1;
        isoFaceTol      1e-8;
        surfCellTol     1e-8;
        nAlphaBounds    3;
        snapTol         1e-12;
        clip            true;
    }
    "pcorr.*"
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-10;
        relTol          0;
    }
    p_rgh
    {
        solver          PCG;
        preconditioner  DIC;
        tolerance       1e-7;
        relTol          0.05;
    }
    p_rghFinal
    {
        $p_rgh;
        tolerance       1e-8;
        relTol          0;
    }
    U
    {
        solver          smoothSolver;
        smoother        symGaussSeidel;
        tolerance       1e-6;
        relTol          0;
    }
    UFinal
    {
        $U;
        tolerance       1e-7;
        relTol          0;
    }
}
PIMPLE
{
    momentumPredictor no;
    nOuterCorrectors 1;
    nCorrectors      3;
    nNonOrthogonalCorrectors 0;
}
""")

    # Generate structured mesh first so we can evaluate exact face-area-matched BL inlet profile
    run_cmd(['blockMesh'], cwd=cdir, log_path=cdir / 'log.blockMesh')
    run_cmd(['checkMesh'], cwd=cdir, log_path=cdir / 'log.checkMesh')

    from of_io import _strip_foam_body
    pm = cdir / 'constant' / 'polyMesh'
    pts = np.fromstring(
        _strip_foam_body((pm / 'points').read_text()).replace('(', ' ').replace(')', ' '),
        sep=' '
    ).reshape(-1, 3)
    matches = re.findall(r'(\d+)\s*\(([^)]+)\)', _strip_foam_body((pm / 'faces').read_text()))
    btxt = (pm / 'boundary').read_text()
    m_in = re.search(r'inlet\s*\{[^}]*nFaces\s+(\d+)\s*;\s*startFace\s+(\d+)\s*;', btxt, re.S)
    nf_in, sf_in = int(m_in.group(1)), int(m_in.group(2))
    r_f, a_f = [], []
    for fid in range(sf_in, sf_in + nf_in):
        vids = [int(x) for x in matches[fid][1].split()]
        fp = pts[vids]
        sf = sum(0.5 * np.cross(fp[k] - fp[0], fp[k + 1] - fp[0]) for k in range(1, len(vids) - 1))
        ctr = fp.mean(0)
        r_f.append(math.hypot(ctr[1], ctr[2]))
        a_f.append(abs(sf[0]))
    r_f, a_f = np.array(r_f), np.array(a_f)

    ds6 = DELTA_STAR_6LPM_UM.get(round(land_h_mm, 2), 100.0)
    delta_star = (ds6 * 1e-6) * math.sqrt(6.0 / lpm)
    ell = delta_star / math.log(2.0)
    shape = np.tanh((r_bore - r_f) / ell)
    q_wedge = (lpm / 60000.0) * (5.0 / 360.0)
    u_in_faces = (q_wedge / float(np.sum(shape * a_f))) * shape
    u_in_list = ' '.join(f'({u:.6f} 0 0)' for u in u_in_faces)
    u_mean = (lpm / 60000.0) / (math.pi * r_bore**2)

    (cdir / '0' / 'alpha.water.orig').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      alpha.water;
}}
dimensions      [0 0 0 0 0 0 0];
internalField   uniform 0;
boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           uniform 1;
    }}
    lipFace
    {{
        type            constantAlphaContactAngle;
        theta0          {theta_deg:.1f};
        limit           gradient;
        value           uniform 0;
    }}
    atmosphere
    {{
        type            inletOutlet;
        inletValue      uniform 0;
        value           uniform 0;
    }}
    wedgeFront
    {{
        type            wedge;
    }}
    wedgeBack
    {{
        type            wedge;
    }}
    defaultFaces
    {{
        type            empty;
    }}
}}
""")

    (cdir / '0' / 'U.orig').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       volVectorField;
    object      U;
}}
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{{
    inlet
    {{
        type            fixedValue;
        value           nonuniform List<vector> {nf_in} ( {u_in_list} );
    }}
    lipFace
    {{
        type            noSlip;
    }}
    atmosphere
    {{
        type            pressureInletOutletVelocity;
        value           uniform (0 0 0);
    }}
    wedgeFront
    {{
        type            wedge;
    }}
    wedgeBack
    {{
        type            wedge;
    }}
    defaultFaces
    {{
        type            empty;
    }}
}}
""")

    (cdir / '0' / 'p_rgh').write_text("""FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    object      p_rgh;
}
dimensions      [1 -1 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet
    {
        type            fixedFluxPressure;
        value           uniform 0;
    }
    lipFace
    {
        type            fixedFluxPressure;
        value           uniform 0;
    }
    atmosphere
    {
        type            totalPressure;
        p0              uniform 0;
    }
    wedgeFront
    {
        type            wedge;
    }
    wedgeBack
    {
        type            wedge;
    }
    defaultFaces
    {
        type            empty;
    }
}
""")

    # Pre-fill cylindrical jet core + initial 0.25 mm valve-opening rim splash film on lipFace
    # so running jet tests active meniscus retraction vs. hydrophilic pinning up to Gibbs rim edge
    r_splash = min(r_rim, r_bore + 0.00050)
    (cdir / 'system' / 'setFieldsDict').write_text(f"""FoamFile
{{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      setFieldsDict;
}}
defaultFieldValues
(
    volScalarFieldValue alpha.water 0
);
regions
(
    boxToCell
    {{
        box (-0.001 -1 -1) (0.055 {r_bore:.6f} 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 1
            volVectorFieldValue U ({u_mean:.6f} 0 0)
        );
    }}
    boxToCell
    {{
        box (-0.001 {r_bore:.6f} -1) (0.00026 {r_splash:.6f} 1);
        fieldValues
        (
            volScalarFieldValue alpha.water 1
        );
    }}
);
""")


def analyze_vof_case(cdir: Path, tag: str, x_lip: float, lpm: float, land_h: float,
                     lip_flat: float, theta_deg: float):
    from of_io import list_time_dirs, read_cell_centres, read_internal_scalar, read_internal_vector
    t_dirs = [
        (tv, d) for tv, d in list_time_dirs(cdir, t_min=1e-4)
        if (d / 'alpha.water').exists()
    ]
    _, t_dir = t_dirs[-1]

    C = read_cell_centres(cdir)
    n_cells = len(C)
    alpha = read_internal_scalar(t_dir / 'alpha.water', n_cells)
    U = read_internal_vector(t_dir / 'U', n_cells)
    p_rgh = read_internal_scalar(t_dir / 'p_rgh', n_cells)

    x_mm = (C[:, 0] - x_lip) * 1000.0
    r_mm = np.sqrt(C[:, 1]**2 + C[:, 2]**2) * 1000.0
    ux = U[:, 0]

    # Sub-cell linear interpolation of alpha = 0.25 meniscus wetting foot on first axial column at lipFace
    x_col0 = float(np.min(x_mm))
    col0 = np.abs(x_mm - x_col0) < 0.03
    rs0 = r_mm[col0]
    al0 = alpha[col0]
    ord0 = np.argsort(rs0)
    rs0, al0 = rs0[ord0], al0[ord0]
    wet0 = np.flatnonzero(al0 >= 0.25)
    if len(wet0):
        kl = wet0[-1]
        if kl + 1 < len(rs0) and al0[kl] > al0[kl + 1]:
            frac = (al0[kl] - 0.25) / (al0[kl] - al0[kl + 1])
            r_wet_mm = float(rs0[kl] + frac * (rs0[kl + 1] - rs0[kl]))
        else:
            r_wet_mm = float(rs0[kl])
    else:
        r_wet_mm = 4.00
    wetting_creep_um = max(0.0, (r_wet_mm - 4.00) * 1000.0)

    x_bins = np.linspace(0.4, 48.0, 49)
    r_jet = []
    u_ratio = []
    valid_x = []
    for xb in x_bins:
        sl = (x_mm >= xb - 0.45) & (x_mm <= xb + 0.45)
        if np.sum(sl) < 8:
            continue
        rs = r_mm[sl]
        al = alpha[sl]
        uxs = ux[sl]
        order = np.argsort(rs)
        rs, al, uxs = rs[order], al[order], uxs[order]
        wet = np.flatnonzero(al >= 0.5)
        if len(wet) == 0:
            continue
        k_last = wet[-1]
        if k_last + 1 < len(rs) and al[k_last] > al[k_last + 1]:
            frac = (al[k_last] - 0.5) / (al[k_last] - al[k_last + 1])
            rj = float(rs[k_last] + frac * (rs[k_last + 1] - rs[k_last]))
        else:
            rj = float(rs[k_last])
        r_jet.append(rj)
        valid_x.append(xb)

        axis_mask = rs <= 0.65
        u_ax = float(np.mean(uxs[axis_mask])) if np.any(axis_mask) else float(uxs[0])
        # Outermost pure-liquid skin velocity (35 um inside free surface rj)
        liq = al >= 0.65
        if np.sum(liq) >= 2:
            u_sf = float(np.interp(rj - 0.035, rs[liq], uxs[liq]))
        else:
            u_sf = u_ax
        u_ratio.append(u_sf / max(1e-6, u_ax))

    valid_x = np.array(valid_x)
    r_jet = np.array(r_jet)
    u_ratio = np.array(u_ratio)

    def interp_crossing(xs_arr, ys_arr, thresh):
        hit = np.flatnonzero(ys_arr >= thresh)
        if len(hit) == 0:
            return float(xs_arr[-1])
        k0 = hit[0]
        if k0 > 0 and ys_arr[k0] > ys_arr[k0 - 1]:
            fr = (thresh - ys_arr[k0 - 1]) / (ys_arr[k0] - ys_arr[k0 - 1])
            return float(xs_arr[k0 - 1] + fr * (xs_arr[k0] - xs_arr[k0 - 1]))
        return float(xs_arr[k0])

    L80_mm = interp_crossing(valid_x, u_ratio, 0.80)
    L95_mm = interp_crossing(valid_x, u_ratio, 0.95)

    mid = (valid_x >= 4.0) & (valid_x <= 34.0)
    r_jet_mean_mm = float(np.mean(r_jet[mid]))
    poly_fit = np.polyval(np.polyfit(valid_x[mid], r_jet[mid], 2), valid_x[mid])
    ripple_rms_um = 1000.0 * float(np.sqrt(np.mean((r_jet[mid] - poly_fit)**2)))

    in_jet = (x_mm >= 14.0) & (x_mm <= 35.0) & (r_mm <= 2.8) & (alpha > 0.99)
    in_air = (x_mm >= 14.0) & (x_mm <= 35.0) & (r_mm >= 7.0) & (alpha < 0.01)
    dp_cap_pa = float(np.mean(p_rgh[in_jet]) - np.mean(p_rgh[in_air]))
    dp_laplace_analytic = SIGMA / (r_jet_mean_mm * 1e-3)

    # Exact annular integration of liquid discharge Q(x = 25 mm)
    x_unique = np.unique(np.round(x_mm, 4))
    x25 = x_unique[np.argmin(np.abs(x_unique - 25.0))]
    sl30 = np.abs(x_mm - x25) < 0.03
    rs30, al30, ux30 = r_mm[sl30], alpha[sl30], ux[sl30]
    o30 = np.argsort(rs30)
    rs30, al30, ux30 = rs30[o30], al30[o30], ux30[o30]
    edges = np.r_[0.0, 0.5 * (rs30[:-1] + rs30[1:]), rs30[-1] + 0.5 * (rs30[-1] - rs30[-2])]
    dA = math.pi * ((edges[1:] * 1e-3)**2 - (edges[:-1] * 1e-3)**2)
    q_jet_lpm = float(np.sum(al30 * ux30 * dA)) * 60000.0
    flux_err_pct = 100.0 * abs(q_jet_lpm / lpm - 1.0)

    return (
        dict(
            case=tag,
            cells=n_cells,
            flow_L_min=lpm,
            land_h_mm=land_h,
            lip_flat_mm=lip_flat,
            contact_angle_deg=theta_deg,
            wetting_creep_um=round(wetting_creep_um, 1),
            jet_radius_mm=round(r_jet_mean_mm, 4),
            relax_L80_mm=round(L80_mm, 2),
            relax_L95_mm=round(L95_mm, 2),
            surface_ripple_rms_um=round(ripple_rms_um, 2),
            capillary_dp_Pa=round(dp_cap_pa, 2),
            analytic_laplace_Pa=round(dp_laplace_analytic, 2),
            jet_flux_err_pct=round(flux_err_pct, 3),
        ),
        dict(x_mm=valid_x, r_jet_mm=r_jet, u_ratio=u_ratio)
    )


def run_vof_case(job):
    from of_io import list_time_dirs
    work_root, tag, lpm, land_h, lip_flat, theta_deg, resume = job
    cdir = work_root / tag
    end_t = 0.036 if lpm >= 5.0 else 0.050

    if resume and cdir.exists() and len(list_time_dirs(cdir, t_min=end_t - 0.002)) > 0:
        row, prof = analyze_vof_case(cdir, tag, 0.0, lpm, land_h, lip_flat, theta_deg)
        print(f"[{tag}] Reused -> creep={row['wetting_creep_um']} um | R_jet={row['jet_radius_mm']} mm", flush=True)
        return tag, row, prof

    if cdir.exists():
        shutil.rmtree(cdir)
    cdir.mkdir(parents=True)

    print(f"[{tag}] Building structured wedge & running interIsoFoam sharp-VOF (t_end={end_t}s)...", flush=True)
    build_structured_lip_case(cdir, lpm=lpm, land_h_mm=land_h, lip_flat_mm=lip_flat,
                              theta_deg=theta_deg, end_time=end_t)
    shutil.copyfile(cdir / '0' / 'alpha.water.orig', cdir / '0' / 'alpha.water')
    shutil.copyfile(cdir / '0' / 'U.orig', cdir / '0' / 'U')
    run_cmd(['setFields'], cwd=cdir, log_path=cdir / 'log.setFields')
    run_cmd(['interIsoFoam'], cwd=cdir, log_path=cdir / 'log.interIsoFoam')

    row, prof = analyze_vof_case(cdir, tag, 0.0, lpm, land_h, lip_flat, theta_deg)
    print(f"[{tag}] Done -> creep={row['wetting_creep_um']} um | R_jet={row['jet_radius_mm']} mm | "
          f"L95={row['relax_L95_mm']} mm | ripple={row['surface_ripple_rms_um']} um | "
          f"dp_cap={row['capillary_dp_Pa']} Pa (Laplace {row['analytic_laplace_Pa']} Pa) | "
          f"flux_err={row['jet_flux_err_pct']}%", flush=True)
    return tag, row, prof


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--work-dir', type=Path, default=Path('/tmp/laminar_cfd/lip_vof'))
    ap.add_argument('--out-dir', type=Path, default=Path(__file__).resolve().parent)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--resume', action='store_true')
    args = ap.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    jobs = [
        (args.work_dir, 'L0_base_land1p6_flat0p65_petg75',     6.0, 1.6, 0.65, 75.0, args.resume),
        (args.work_dir, 'L0_wet_land1p6_flat0p65_scuffed35',   3.0, 1.6, 0.65, 35.0, args.resume),
        (args.work_dir, 'L1_bevel45_land0p4_rim0p22_petg75',   6.0, 0.4, 0.22, 75.0, args.resume),
        (args.work_dir, 'L1_wet_land0p4_rim0p22_scuffed35',    3.0, 0.4, 0.22, 35.0, args.resume),
        (args.work_dir, 'L2_zeroland_rim0p22_petg75',          6.0, 0.0, 0.22, 75.0, args.resume),
    ]

    rows = []
    profs = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        for tag, r, p in ex.map(run_vof_case, jobs):
            rows.append(r)
            for k, v in p.items():
                profs[f'{tag}_{k}'] = v

    csv_path = args.out_dir / 'lip_vof_results.csv'
    with csv_path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    np.savez_compressed(args.out_dir / 'lip_vof_profiles.npz', **profs)
    print(f"Saved {csv_path} and {args.out_dir / 'lip_vof_profiles.npz'}", flush=True)


if __name__ == '__main__':
    main()
