import csv
from pathlib import Path
import sys
import numpy as np

TOL = 2.5e-7
DEGREE = 9


def need(ok, why):
    if not ok:
        raise ValueError(why)


def partition(a, start, stop, n_masks):
    z, i = a['depth'], a['index']
    valid, divided = a['valid'], a['split']
    lo, hi = a['lower'], a['upper']
    n = len(z)
    need(n and 0 <= start < stop <= 16, 'Frequency range')
    need(all(np.issubdtype(x.dtype, np.integer) and x.shape == (n,)
             for x in (z, i, valid, divided)), 'Key types')
    need(np.all((z >= 0) & (z <= 22)), 'Depth')
    need(np.all((valid == 0) | (valid == 1)) and
         np.all((divided == 0) | (divided == 1)), 'Cell state')
    need(lo.shape == hi.shape == (n, n_masks) and np.isfinite(lo).all()
         and np.isfinite(hi).all() and np.all(hi >= lo) and np.all(lo >= 0), 'Finite ordered limits')
    live = valid.astype(bool)
    cut = divided.astype(bool)
    need(np.all(live | cut), 'Unresolved leaf')
    need(np.all(lo[~live] == 0) and np.all(hi[~live] == 0), 'Unavailable cell data')
    level = int(max(z))
    scale = 1 << (level - z)
    left, right = i * scale, (i + 1) * scale
    need(np.all((left >= (start << level)) & (right <= (stop << level))), 'Sector')
    leaves = sorted(zip(left[~cut].tolist(), right[~cut].tolist()))
    need(leaves and leaves[0][0] == (start << level) and leaves[-1][1] == (stop << level)
         and all(x[1] == y[0] for x, y in zip(leaves, leaves[1:])), 'Incomplete terminal cover')
    pos = {(int(b), int(k)): j for j, (b, k) in enumerate(zip(z, i))}
    need(len(pos) == n and n == 2 * len(leaves) - (stop - start), 'Binary tree size')
    phase = np.where(live, np.where(z < 9, 256, np.where(z < 13, 512, 1024)), 0)
    need(np.array_equal(a['phase_count'], phase), 'Inconsistent angular mesh')
    calls = a['interpolations']
    need(np.issubdtype(calls.dtype, np.integer) and calls.shape == (n,)
         and np.all((calls >= 0) & (calls <= (2 * DEGREE + 1) * n_masks))
         and np.all(calls[~live] == 0), 'Invalid count of interpolations')
    for key in ('gamma', 'schur', 'center_error', 'upper_error'):
        x = a[key]
        need(x.shape == (n,) and np.isfinite(x).all() and np.all(x >= 0)
             and np.all(x[~live] == 0), 'Cell diagnostic ' + key)
    need(np.all(a['gamma'][live] < .95) and np.all(a['schur'][live] > 0), 'Inverse criterion')


    for b in range(level + 1):
        row = z == b
        best = lo[z <= b].max(axis=0)
        split = ~live[row] | np.any(hi[row] > best * (1 + TOL), axis=1)
        need(np.array_equal(split, cut[row]), 'Subdivision decision')



    lower = lo.copy()
    upper = hi.copy()
    cross, supported = 0, 0
    for b, k in sorted(pos, reverse=True):
        j = pos[b, k]
        if b:
            par = pos.get((b - 1, k // 2))
            need(par is not None and cut[par], 'Disconnected cell')
        if cut[j]:
            u, v = pos.get((b + 1, 2 * k)), pos.get((b + 1, 2 * k + 1))
            need(None not in (u, v), 'Missing child')
            below = np.maximum(lower[u], lower[v])
            cap = np.maximum(upper[u], upper[v])
            if live[j]:
                need(np.all(below <= hi[j]) and np.all(lo[j] <= cap), 'Incompatible parent and child')
                supported += int(np.sum(lo[j] > below))
                cross += n_masks
            lower[j] = np.maximum(lo[j], below)
            upper[j] = cap
    roots = [pos[0, k] for k in range(start, stop)]
    lb, ub = lower[roots].max(axis=0), upper[roots].max(axis=0)
    need(np.all((lb > 0) & (lb <= ub)) and np.max(ub / lb - 1) <= TOL + 1.e-13, 'Unclosed maximum')
    leaf_lb = lo[~cut].max(axis=0)
    need(np.all(leaf_lb > 0), 'Nonpositive terminal witness')
    witnesses = np.sum(lb > leaf_lb)
    return dict(total=n, split=int(sum(cut)), leaves=len(leaves), invalid=int(sum(~live)), max_level=level,
                angles=int(phase.max()), phase_calls=int(calls.sum()), masks=n_masks, bilateral=cross,
                local_parent=supported, governing_parent=int(witnesses),
                leaf_only_over=int(np.sum(ub / leaf_lb - 1 > TOL + 1.e-13)),
                leaf_width_ppm=float(max(ub / leaf_lb - 1) * 1.e6),
                max_width_ppm=float(max(ub / lb - 1) * 1.e6))


def inspect(folder):
    specs = [('spectral', 'strain' + str(t), area, a, b, 154)
             for t in (100, 500) for area, a, b in (('', 0, 16), ('left', 0, 8), ('right', 8, 16))]
    specs += [('common_orders', f'grid_{n}_{t}', '', 0, 16, 92)
              for n in (384, 576, 768) for t in (100, 500)]
    rows = []
    for kind, group, area, a, b, size in specs:
        p = Path(folder) / kind / group / area
        with (p / 'checks.csv').open(encoding='utf-8-sig', newline='') as f:
            ref = list(csv.DictReader(f))
        need(len(ref) == (4 if area else 36) and len({r['id'] for r in ref}) == len(ref),
             'Tree count or repeated index')
        need({x.stem for x in (p / 'trees').glob('*.npz')} == {r['id'] for r in ref}, 'Tree identifiers')
        for r in ref:
            with np.load(p / 'trees' / (r['id'] + '.npz'), allow_pickle=False) as record:
                info = partition(dict(record), a, b, size)
            need(all(int(r[k]) == info[k] for k in
                     ('total', 'split', 'leaves', 'invalid', 'max_level', 'angles', 'phase_calls')),
                 'Partition diagnostics')
            need(float(r['max_width_ppm']) == info['max_width_ppm'], 'Independent maximum interval')
            rows.append(dict(study=kind, mesh=group, region=area or 'whole', case=r['id'], **info))
    print('Checked', len(rows), 'trees,', sum(r['masks'] for r in rows), 'output peaks and',
          sum(r['bilateral'] for r in rows), 'parent and descendant pairs', flush=True)
    print('Ancestor lower bounds are active for', sum(r['governing_parent'] for r in rows),
          'peak calculations. Omitting them would exceed the tolerance for',
          sum(r['leaf_only_over'] for r in rows), 'calculations.', flush=True)
    return rows


if __name__ == '__main__':
    inspect(Path(sys.argv[1]).resolve(strict=True))

