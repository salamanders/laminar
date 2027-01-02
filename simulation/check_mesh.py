"""Mesh checks complementary to PrusaSlicer --info; run with Blender 4.5:

    blender -b --factory-startup --python-exit-code 1 -P simulation/check_mesh.py -- prints/*.stl

Read the as-exported coordinates, without importing through a repair tool.
Screen non-neighbouring triangles with Blender's BVH, then confirm hits with
an integer separating-axis test. This is a screen, not a proof: the broad phase
uses single precision and contacts within a shared vertex fan are excluded.
"""
from pathlib import Path
import sys

from mathutils.bvhtree import BVHTree
import numpy as np


def triangles(path):
    with path.open('rb') as src:
        head = src.read(84)
        n = int.from_bytes(head[80:84], 'little')
        if 84 + n * 50 == path.stat().st_size:
            dtype = [('normal', '<3f4'), ('points', '<f4', (3, 3)), ('attributes', '<u2')]
            return np.fromfile(src, dtype=dtype)['points']
        src.seek(0)
        points = [line.split()[1:] for line in src if line.lstrip().startswith(b'vertex ')]
    return np.asarray(points, dtype=np.float32).reshape(-1, 3, 3)


def cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])


def edges(tri):
    return [tuple(p-q for p, q in zip(tri[i], tri[i-1])) for i in range(3)]


def intersects(pair):
    # Binary float denominators are powers of two. Scaling both triangles by
    # the largest denominator preserves positions exactly in Python integers.
    scale = max(float(x).as_integer_ratio()[1] for x in pair.flat)
    a, b = [[[int(float(x)*scale) for x in p] for p in tri] for tri in pair]
    ea, eb = edges(a), edges(b)
    normal = cross(ea[0], ea[1])
    axes = [normal, cross(eb[0], eb[1])]
    axes.extend(cross(u, v) for u in ea for v in eb)
    axes.extend(cross(normal, e) for e in ea + eb)  # also test coplanar triangles
    for direction in axes:
        pa, pb = [[sum(x*y for x, y in zip(p, direction)) for p in t] for t in (a, b)]
        if max(pa) < min(pb) or max(pb) < min(pa):
            return False
    return True


def check(path):
    raw = triangles(path)
    if not len(raw) or not np.isfinite(raw).all():
        raise ValueError(f'{path}: empty or invalid coordinates')
    points, idx = np.unique(raw.reshape(-1, 3), axis=0, return_inverse=True)
    faces = idx.astype(np.int64).reshape(-1, 3)
    t = raw.astype(float)
    normals = np.cross(t[:, 1]-t[:, 0], t[:, 2]-t[:, 0])
    if np.any((normals == 0).all(axis=1)) or np.sum(t[:, 0]*normals) <= 0:
        raise ValueError(f'{path}: zero-area face or nonpositive signed volume')

    # Each directed half-edge must have one reverse. Following previous-edge
    # then reverse should visit exactly one closed fan around each vertex.
    a, b = faces.ravel(), np.roll(faces, -1, axis=1).ravel()
    forward, backward = a*len(points)+b, b*len(points)+a
    order = np.argsort(forward)
    keys = forward[order]
    if (np.diff(keys) == 0).any() or not np.array_equal(keys, np.sort(backward)):
        raise ValueError(f'{path}: repeated or unpaired directed edge')
    opposite = order[np.searchsorted(keys, backward)]
    around = np.roll(opposite.reshape(-1, 3), 1, axis=1).ravel()
    seen = np.zeros(len(a), bool)
    active = order[np.flatnonzero(np.diff(a[order], prepend=-1))]
    while active.size:
        seen[active] = True
        active = around[active]
        active = active[~seen[active]]
    if not seen.all():
        raise ValueError(f'{path}: disconnected triangle fans at a vertex')

    tree = BVHTree.FromPolygons(points.tolist(), faces.tolist(), all_triangles=True)
    pairs = np.asarray(tree.overlap(tree), dtype=int).reshape(-1, 2)
    pairs = pairs[pairs[:, 0] < pairs[:, 1]]
    hits = []
    for offset in range(0, len(pairs), 50000):
        group = pairs[offset:offset+50000]
        shared = (faces[group[:, 0], :, None] == faces[group[:, 1], None, :]).any(axis=(1, 2))
        for pair in group[~shared]:
            if intersects(raw[pair]):
                hits.append(pair.tolist())
    if hits:
        raise ValueError(f'{path}: {len(hits)} non-neighbour contacts; first face pairs: {hits[:3]}')
    print(f'{path}: {len(faces)} triangles, closed fans, no non-neighbour hits')


if __name__ == '__main__':
    filenames = sys.argv[sys.argv.index('--') + 1:]
    if not filenames:
        raise ValueError('Supply at least one STL after --')
    for filename in filenames:
        check(Path(filename))
