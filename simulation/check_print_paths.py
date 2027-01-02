#!/usr/bin/env python3
"""Check a single upright jet in plain-text PrusaSlicer G-code (NumPy, Shapely 2).

    python3 simulation/check_print_paths.py --whole slice16.gcode slice20.gcode

Use slicer's ;Z: (top of layer, not mesh section height) and modal ;WIDTH:.
One path is uninterrupted XY extrusion. An island is a connected group on a
completed layer with no route through touching beads down to the seed layer.
Seed each checked band with the preceding layer assumed attached; continue
across band boundaries while islands are still live. Infill can carry and
receive support. Count paths missing the layer below separately from islands:
they can attach sideways. Also flag those with no earlier lateral neighbor.
A path can still start over air and land later. This cannot prove adhesion.

Max gap = largest of the new islands' shortest edge-to-edge distances to
plastic below. Peak area = maximum total disconnected footprint on one layer.
After a merge each start tracks the combined footprint; don't sum their peaks.
"""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import shapely as sh


def region(z):
    if 17 <= z <= 32:
        return 'vanes'
    if 44 <= z < 50:
        return 'lower'
    if 50 <= z <= 69:
        return 'upper/arch'
    return None


def layers(source, fallback):
    """Stream linear moves; track state even in skipped regions and on wipes."""
    x = y = e = 0.
    relative_xy = relative_e = False
    width = fallback
    role = b''
    z = None
    segments = []
    path = -1
    drawing = False
    for number, raw in enumerate(source, 1):
        if raw.startswith(b';Z:'):
            if z is not None:
                yield z, segments
            height = float(raw[3:])
            if z is not None and height <= z:
                raise ValueError(f'non-increasing layer height at line {number}')
            z, segments, path, drawing = height, [], -1, False
        elif raw.startswith(b';WIDTH:'):
            width = float(raw[7:])
            if not 0 < width < float('inf'):
                raise ValueError(f'invalid width at line {number}')
        elif raw.startswith(b';TYPE:'):
            role = raw[6:].strip().lower()
        elif raw.startswith((b'G', b'M82', b'M83')):
            cmd, *args = raw.partition(b';')[0].split()
            if cmd in (b'M82', b'M83'):
                relative_e = cmd == b'M83'
                continue
            if cmd in (b'G90', b'G91'):
                relative_xy = relative_e = cmd == b'G91'
                continue
            if cmd in (b'G2', b'G3', b'G02', b'G03', b'G20'):
                raise ValueError(f'need linear moves in mm, line {number}')
            if cmd not in (b'G0', b'G1', b'G00', b'G01', b'G92'):
                continue
            reset = cmd == b'G92'
            nx, ny, ne = x, y, e
            for arg in args:
                axis = arg[:1]
                if axis == b'X':
                    nx = float(arg[1:]) + (x if relative_xy and not reset else 0)
                elif axis == b'Y':
                    ny = float(arg[1:]) + (y if relative_xy and not reset else 0)
                elif axis == b'E':
                    ne = float(arg[1:]) + (e if relative_e and not reset else 0)
            if (nx != x or ny != y) and not reset:
                if ne > e and z is not None and role not in (b'custom', b'skirt/brim'):
                    if not drawing:
                        path += 1
                    drawing = True
                    segments.append((x, y, nx, ny, width, path, number, b'infill' not in role))
                else:
                    drawing = False
            elif ne < e and not reset:
                drawing = False
            x, y, e = nx, ny, ne

    if z is None:
        raise ValueError('no ;Z: layers; use plain-text PrusaSlicer G-code')
    yield z, segments


class Layer:
    def __init__(self, z, segments):
        if not segments:
            raise ValueError(f'no model extrusion at Z={z:g}')
        self.z = z
        a = np.asarray(segments)
        self.xy = a[:, :4].reshape(-1, 2, 2)
        self.lines = sh.linestrings(self.xy)
        self.r = a[:, 4] / 2
        self.path = a[:, 5].astype(int)
        self.number = a[:, 6].astype(int)
        self.first = np.flatnonzero(np.diff(self.path, prepend=-1))
        self.wall = np.logical_or.reduceat(a[:, 7].astype(bool), self.first)
        self.tree = sh.STRtree(self.lines)
        self.max_r = self.r.max()
        self.lo = self.xy.min(axis=1)
        self.hi = self.xy.max(axis=1)
        # path -> IDs of all disconnected starts still feeding this path
        self.floating = {}

    def contacts(self, indices, other):
        """Yield pairs of touching path IDs. Exact round buffers without meshing.

        Query in chunks, using a conservative box then the actual sum of
        radii. This avoids polygon unions on the many short gyroid moves.
        """
        for start in range(0, len(indices), 1024):
            ids = indices[start:start + 1024]
            reach = self.r[ids, None] + other.max_r + 1e-9
            lo, hi = self.lo[ids] - reach, self.hi[ids] + reach
            i, j = other.tree.query(sh.box(*lo.T, *hi.T))
            i = ids[i]
            touch = sh.distance(self.lines[i], other.lines[j]) <= self.r[i] + other.r[j] + 1e-9
            yield self.path[i[touch]], other.path[j[touch]]

    def gap(self, ids, below):
        """Minimum edge gap and nearest point on the plastic below."""
        # A nearest centreline gives an upper bound, not necessarily the
        # nearest plastic. Include wider beads within reach of that bound.
        k = ids[0]
        m = below.tree.nearest(self.lines[k])
        bound = self.lines[k].distance(below.lines[m]) - self.r[k] - below.r[m]
        reach = bound + self.r[ids, None] + below.max_r + 1e-9
        lo, hi = self.lo[ids] - reach, self.hi[ids] + reach
        i, j = below.tree.query(sh.box(*lo.T, *hi.T))
        i = ids[i]
        gaps = sh.distance(self.lines[i], below.lines[j]) - self.r[i] - below.r[j]
        best = np.argmin(gaps)
        j = j[best]
        connector = sh.shortest_line(below.lines[j], self.lines[i[best]])
        return gaps[best], connector.interpolate(below.r[j]).coords[0]

    def unsupported(self, below):
        """Find paths with no anchored contact below, then group laterally."""
        rooted = np.ones(len(below.first), dtype=bool)
        rooted[list(below.floating)] = False
        direct = np.zeros(len(self.first), dtype=bool)
        # Most paths have a hit at their first move. Only scan the rest
        # where needed; a path may bridge a void and attach at its far end.
        for i, j in self.contacts(self.first, below):
            direct[i[rooted[j]]] = True
        for i, j in self.contacts(np.flatnonzero(~direct[self.path]), below):
            direct[i[rooted[j]]] = True

        # Reverse check floating parents even for paths with an anchored hit:
        # this distinguishes a join from an island just ceasing to be printed.
        parents = defaultdict(set)
        for i, j in below.contacts(np.flatnonzero(~rooted[below.path]), self):
            for child, parent in set(zip(j, i)):
                parents[child].update(below.floating[parent])
        missing = ~direct & self.wall
        missing[list(parents)] = False

        neighbors = defaultdict(set)
        for i, j in self.contacts(np.flatnonzero(~direct[self.path]), self):
            for p, q in set(zip(i, j)):
                neighbors[p].add(q)
        # Paths are numbered in deposit order. A path missing the layer below
        # cannot use a later path as support when it is first laid down.
        self.late = [p for p in np.flatnonzero(missing) if not any(q < p for q in neighbors[p])]
        pending = set(np.flatnonzero(~direct))
        groups = []
        while pending:
            todo = [pending.pop()]
            group = set()
            anchored = False
            while todo:
                p = todo.pop()
                group.add(p)
                for q in neighbors[p]:
                    if direct[q]:
                        anchored = True
                    elif q in pending:
                        pending.remove(q)
                        todo.append(q)
            if not anchored:
                origins = set().union(*(parents[p] for p in group))
                groups.append((group, origins))
        return missing.sum(), groups, set().union(*parents.values())


@dataclass
class Start:
    band: str
    z: float
    line: int
    center: tuple
    gap: float
    nearest: tuple
    wall: bool
    layers: int = 0
    peak: float = 0.
    end: str = 'still open'


@dataclass
class Stats:
    layers: int = 0
    missing: int = 0
    late: int = 0
    inherited: int = 0
    peak: float = 0.
    peak_z: float = 0.


def check_layer(cur, below, band, stats, starts):
    missing, groups, touched = cur.unsupported(below)
    stats.layers += 1
    stats.missing += missing
    stats.late += len(cur.late)
    areas = defaultdict(float)
    total = 0.
    for group, origins in groups:
        paths = sorted(group)
        ids = np.flatnonzero(np.isin(cur.path, paths))
        # Only floating components need polygonal area estimates. Union
        # round beads so overlaps and tiny turns aren't double-counted.
        shape = sh.union_all(sh.buffer(cur.lines[ids], cur.r[ids], quad_segs=12))
        total += shape.area
        if origins:
            stats.inherited += 1
        else:
            origins.add(len(starts))
            gap, nearest = cur.gap(ids, below)
            starts.append(Start(band, cur.z, cur.number[ids[0]], shape.centroid.coords[0],
                                gap, nearest, cur.wall[paths].any()))
        for path in paths:
            cur.floating[path] = origins
        for origin in origins:
            areas[origin] += shape.area
    if total > stats.peak:
        stats.peak, stats.peak_z = total, cur.z
    for origin, area in areas.items():
        start = starts[origin]
        start.layers += 1
        start.peak = max(start.peak, area)
    for origin in set().union(*below.floating.values()) - areas.keys():
        how = 'joins' if origin in touched else 'vanishes'
        starts[origin].end = f'{how} Z={cur.z:g}'


def analyze(source, fallback, whole=False):
    stats = defaultdict(Stats)
    starts = []
    below = previous = None
    # Delay by one layer so the last two can be checked without a second
    # pass over the file. Keep the lower and upper gyroid history continuous.
    it = layers(source, fallback)
    current = next(it)
    for following in it:
        band = region(current[0]) or ('other' if whole else None)
        if band or (below and below.floating):
            band = band or 'continuation'
            if below is None and previous:
                below = Layer(*previous)
            layer = Layer(*current)
            if below:
                check_layer(layer, below, band, stats[band], starts)
            below = layer
        else:
            below = None
        previous, current = current, following
    if not previous:
        raise ValueError('need at least two layers')
    lip = Layer(*current)
    check_layer(lip, below or Layer(*previous), 'last', stats['last'], starts)
    return stats, starts, lip


def report(stats, starts, lip, show_all):
    center = (lip.lo.min(axis=0) + lip.hi.max(axis=0)) / 2
    print(f'Last Z={lip.z:g}: {len(lip.first)} path(s), width '
          f'{2*lip.r.min():.3f}–{2*lip.r.max():.3f} mm; XY reference (last layer box) '
          f'{center[0]:.3f},{center[1]:.3f}')
    print('Band          layers  no-below*  late   new  inherited  persistent  longest  max gap(mm)  peak(mm²) @ Z')
    details = []
    for band, s in stats.items():
        found = [a for a in starts if a.band == band]
        widest = max(found, key=lambda a: a.gap, default=None)
        found.sort(key=lambda a: (a.layers, a.peak, a.gap), reverse=True)
        longest = found[0].layers if found else 0
        persistent = sum(a.layers > 1 for a in found)
        at = f' @ {s.peak_z:g}' if s.peak else ''
        print(f'{band:13} {s.layers:6} {s.missing:10} {s.late:5} {len(found):5} {s.inherited:10} '
              f'{persistent:11} {longest:8} {widest.gap if widest else 0:12.3f} {s.peak:10.3f}{at}')
        details.extend(found if show_all else found[:5])
        if widest and widest not in details:
            details.append(widest)
    print('* Non-infill paths missing all beads below (can attach sideways). New = isolated groups;')
    print('  late = no-below paths that also touch no earlier path in the same layer;')
    print('  inherited = repeated groups summed over layers; persistent = starts lasting >1 layer.')
    if len(details) < len(starts):
        print('Showing five longest per band plus largest initial gap. Use --all for every start.')
    if details:
        print('XY = start centroid on bed; offset and nearest plastic below relative to XY reference (mm).')
    for a in sorted(details, key=lambda a: a.line):
        x, y = a.center
        dx, dy = a.center - center
        bx, by = a.nearest - center
        print(f'  {a.band} Z={a.z:g} L{a.line} XY={x:.3f},{y:.3f} offset={dx:+.3f},{dy:+.3f} '
              f'below={bx:+.3f},{by:+.3f} gap={a.gap:.3f} mm peak={a.peak:.3f} mm² '
              f'{a.layers} layer(s); {a.end}'
              + ('' if a.wall else ' [infill only at start]'))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('files', type=Path, nargs='+')
    parser.add_argument('--whole', action='store_true', help='track every layer from the bed, not just risk bands')
    parser.add_argument('--all', action='store_true', help='show coordinates for all new islands')
    parser.add_argument('--width', type=float, default=0.45, help='fallback bead width before ;WIDTH: (mm)')
    args = parser.parse_args()
    if not 0 < args.width < float('inf'):
        parser.error('expected a positive finite width')
    for filename in args.files:
        print(f'\n{filename}')
        try:
            with filename.open('rb') as source:
                report(*analyze(source, args.width, args.whole), show_all=args.all)
        except (ValueError, OSError) as exc:
            parser.error(f'{filename}: {exc}')


if __name__ == '__main__':
    main()
