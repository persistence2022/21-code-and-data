
from pathlib import Path
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR
from math import dist, hypot, isclose
import csv

DATA = Path(__file__).resolve().parents[1] / 'numerical'
GEOMETRY = DATA / 'anchor_results' / 'locked' / 'refined'
OPT = DATA / 'peak_results' / 'n576_H8_load0'


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, strict=True))


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def one(rows, **keys):
    r, = [row for row in rows if all(row[k] == str(v) for k, v in keys.items())]
    return r


def bounds():

    summary = one(table(OPT.parent / 'summary.csv'), n_el=576, H=8, micro=0)
    single = table(OPT / 'denominators.csv')
    boxes = table(OPT / 'optimum.csv')
    paths = ['P', 'Q']
    for i, name in enumerate(paths):
        raw = one(single, path=i)
        ref = one(boxes, owner=i)
        for k, col in zip(['low', 'high'], ['lower', 'upper']):
            require(float(raw[k]) == float(ref[col]), name + ' optimum')
    require(float(one(single, path=0)['low']) > float(one(single, path=1)['high']),
            'The larger optimum must be that of P')
    weights = table(OPT / 'weights.csv')
    output = []
    for j, key in [(0, 'individual'), (1, 'absolute')]:
        record = one(weights, share=float(j))
        candidates = [z for z in boxes if z['owner'] == '2' and
                      all(abs(float(z[k]) - float(record[k])) < 1e-10 for k in ('k_kNm', 'd_kNsm'))]
        best, = candidates
        upper = []
        for i, name in enumerate(paths):
            den = one(single, path=0 if j else i)
            for k in ('low', 'high'):
                require(isclose(float(den[k]), float(record[name + '_' + k]), rel_tol=1e-13),
                        name + ' normalization')
            upper.append(float(record[name + '_gain_high']) / float(den['low']))
        require(max(upper) <= float(best['upper']) + 2e-13, 'Feasible witness')
        low, high = [(float(best[k]) - 1) * 100 for k in ('lower', 'upper')]
        for v, k in [(low, 'low'), (high, 'high')]:
            require(abs(v - float(summary[key + '_' + k + '_pct'])) < 2e-12, key)
        target = (Decimal(record['allowed']) - 1) * 100
        require(target == Decimal('0.1') and low <= high, 'Tolerance')
        require((low > float(target) if not j else high < float(target)), 'Decision')
        require(record['classification'] == ('excluded' if not j else 'feasible'), key)
        paired = one(table(DATA.parent / 'operating' / 'results' / 'targets.csv'),
                     external=0, objective='common' if j else 'relative')
        lo = (Decimal(paired['lower']) - 1) * 100
        hi = (Decimal(paired['upper']) - 1) * 100
        require(float(lo) <= high and float(hi) >= low, 'Shared tuning intervals')
        require(int(paired['leaves']) > 0 and float(paired['area']) == 260000., 'Command domain')
        require((lo > target if not j else hi < target) and lo <= hi, 'Full band bounds')
        low, high = float(lo), float(hi)
        bound = hi if j else lo
        shown = bound.quantize(Decimal('0.0001'), rounding=ROUND_CEILING if j else ROUND_FLOOR)
        require((float(shown) >= high if j else float(shown) <= low), 'Outward rounding')
        output.append(dict(low=low, high=high, value=float(bound),
                           text=('≤' if j else '≥') + str(shown) + '%', target=float(target)))
    return output


def read_inputs():
    geometry = table(GEOMETRY / 'geometry.csv')
    routes = [sorted([s for s in geometry if int(s['profile']) == i],
                     key=lambda s: int(s['node'])) for i in (0, 1)]
    require(all(len(u) == 8 for u in routes), 'Two ends and six guides')
    for j in range(8):
        p, q = (r[j] for r in routes)
        require(p['x_m'] == q['x_m'] and int(p['node']) == int(q['node']) == j,
                'Ordered guides')
        require((p['e_m'] != q['e_m']) == (2 <= j <= 5), 'Four reflected guides')
        if j in (0, 7):
            require(all(p[c] == q[c] for c in ['fx', 'fy', 'M_m']), 'End actions')
    points = [[(float(r['x_m']), float(r['e_m'])) for r in records] for records in routes]
    ab = dist(*[[e for x, e in r] for r in points]) / 2
    require(abs(ab - 1.2) < 1e-12, 'Half separation in metres')
    require(points[0][0][0] == 0 and points[0][-1][0] == 61.5, 'Span')
    lengths = [[hypot(x2 - x1, e2 - e1) for (x1, e1), (x2, e2) in zip(r, r[1:])]
               for r in points]
    require(max(abs(b - a) for a, b in zip(*lengths)) < 1e-12, 'Seven matched lengths')
    readings = table(GEOMETRY / 'static.csv')
    p, q = [one(readings, profile=i) for i in (0, 1)]
    require(max(abs(float(p[k]) / float(q[k]) - 1)
                for k in ['beta', 'exact_aa', 'exact_ta']) < 1e-12,
            'Modal projection and integrated compliances')
    branch = table(DATA / 'continuum_results/refined/branch.csv')
    require(len(branch) == 128 and abs(float(branch[-1]['upper_m']) - ab) < 1e-12 and
            all(float(k['moment_low']) > 0 for k in branch), 'Positive moment difference')
    require(all(abs(float(l['upper_m']) - float(r['lower_m'])) < 1e-12
                for l, r in zip(branch, branch[1:])), 'Continuation intervals')
    rows = table(GEOMETRY / 'profiles.csv')
    curve = [(float(r['x_m']), float(r['difference_nmN'])) for r in rows]
    require(all(abs(float(r['plus_nmN']) - float(r['minus_nmN']) - y) < 1e-9
                for r, (x, y) in zip(rows, curve)), 'Deflection difference')
    require(all(u[0] < v[0] for u, v in zip(curve, curve[1:])), 'Spanwise order')
    station = next(r for r in table(GEOMETRY / 'station.csv') if float(r['eps_pct']) == 0)
    require(abs(max(y for x, y in curve) - float(station['min_gap_nmN'])) < 1e-4,
            'Interior maximum')
    require(curve[0][0] == 0 and curve[-1][0] == 61.5 and abs(curve[-1][1]) < 1e-6,
            'Root and tip')
    chord = [(float(z['radius_m']), float(z['chord_m'])) for z in table(DATA / 'input/chord5.csv')]
    return dict(paths=points, curve=curve, chord=chord, comparison=bounds(), amplitude=ab)


if __name__ == '__main__':
    print(read_inputs()['comparison'])

