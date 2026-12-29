"""Zero-dependency NumPy reader for OpenFOAM ASCII polyMesh cell centres and internal fields."""
import re
from pathlib import Path
import numpy as np


def _strip_foam_body(text: str) -> str:
    j = text.find('FoamFile')
    if j != -1:
        text = text[text.find('}', j) + 1:]
    i0 = text.find('(')
    i1 = text.rfind(')')
    if i0 == -1 or i1 == -1 or i1 <= i0:
        raise RuntimeError('Malformed OpenFOAM list file')
    return text[i0 + 1:i1]


def read_cell_centres(case_dir: Path) -> np.ndarray:
    """Compute cell centres (N_cells, 3) directly from constant/polyMesh/{points,faces,owner,neighbour}."""
    pm = case_dir / 'constant' / 'polyMesh'
    pts_body = _strip_foam_body((pm / 'points').read_text()).replace('(', ' ').replace(')', ' ')
    pts = np.fromstring(pts_body, sep=' ', dtype=np.float64).reshape(-1, 3)

    own = np.fromstring(_strip_foam_body((pm / 'owner').read_text()), sep=' ', dtype=np.int32)
    nei = np.fromstring(_strip_foam_body((pm / 'neighbour').read_text()), sep=' ', dtype=np.int32)

    f_txt = _strip_foam_body((pm / 'faces').read_text())
    # Fast vectorized token parse for k(v0 v1 ... vk-1) including multi-line >10-vertex faces
    matches = re.findall(r'(\d+)\s*\(([^)]+)\)', f_txt)
    lens = np.fromiter((int(k) for k, _ in matches), dtype=np.int32, count=len(matches))
    joined = ' '.join(body for _, body in matches)
    flat_v = np.fromstring(joined, sep=' ', dtype=np.int32)
    seg_id = np.repeat(np.arange(len(matches), dtype=np.int32), lens)
    fc = np.zeros((len(matches), 3), dtype=np.float64)
    np.add.at(fc, seg_id, pts[flat_v])
    fc /= lens[:, None]

    n_cells = int(max(own.max(), nei.max() if len(nei) else 0)) + 1
    cc = np.zeros((n_cells, 3), dtype=np.float64)
    cnt = np.zeros(n_cells, dtype=np.float64)
    np.add.at(cc, own, fc)
    np.add.at(cnt, own, 1.0)
    if len(nei):
        np.add.at(cc, nei, fc[:len(nei)])
        np.add.at(cnt, nei, 1.0)
    cc /= np.maximum(1.0, cnt[:, None])
    return cc


def read_internal_scalar(field_file: Path, n_cells: int) -> np.ndarray:
    txt = field_file.read_text()
    m_uni = re.search(r'internalField\s+uniform\s+([-+0-9.eE]+)\s*;', txt)
    if m_uni:
        return np.full(n_cells, float(m_uni.group(1)), dtype=np.float64)
    m = re.search(r'internalField\s+nonuniform\s+List<scalar>\s*\d+\s*\((.*?)\)\s*;', txt, flags=re.S)
    if not m:
        raise RuntimeError(f'Could not parse scalar internalField in {field_file}')
    arr = np.fromstring(m.group(1), sep=' ', dtype=np.float64)
    assert len(arr) == n_cells, f'Expected {n_cells} scalars in {field_file}, got {len(arr)}'
    return arr


def read_internal_vector(field_file: Path, n_cells: int) -> np.ndarray:
    txt = field_file.read_text()
    m_uni = re.search(r'internalField\s+uniform\s+\(([-+0-9.eE]+)\s+([-+0-9.eE]+)\s+([-+0-9.eE]+)\)\s*;', txt)
    if m_uni:
        v = np.array([float(m_uni.group(1)), float(m_uni.group(2)), float(m_uni.group(3))], dtype=np.float64)
        return np.tile(v, (n_cells, 1))
    m = re.search(r'internalField\s+nonuniform\s+List<vector>\s*\d+\s*\((.*?)\)\s*;', txt, flags=re.S)
    if not m:
        raise RuntimeError(f'Could not parse vector internalField in {field_file}')
    cleaned = m.group(1).replace('(', ' ').replace(')', ' ')
    arr = np.fromstring(cleaned, sep=' ', dtype=np.float64).reshape(-1, 3)
    assert len(arr) == n_cells, f'Expected {n_cells} vectors in {field_file}, got {len(arr)}'
    return arr


def list_time_dirs(case_dir: Path, t_min: float = 1e-6):
    out = []
    for d in case_dir.iterdir():
        if d.is_dir():
            try:
                tv = float(d.name)
                if tv >= t_min:
                    out.append((tv, d))
            except ValueError:
                pass
    out.sort(key=lambda x: x[0])
    return out
