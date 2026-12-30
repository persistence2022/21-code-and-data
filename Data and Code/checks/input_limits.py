import argparse
import csv
import io
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = Path('switch_review/path_channels.csv')
OUTPUT = 'allowance'
PROBES = ('3.60', '3.9322', '3.9323', '3.94', '3.9473', '3.9474')


def check(ok, reason):
    if not ok:
        raise ValueError(str(reason))


def display(value, high=False):

    scale = 10**18
    a = value.numerator * scale
    b = value.denominator
    n = -((-a)//b) if high else a//b
    return ('-' if n < 0 else '') + f'{abs(n)//scale}.{abs(n)%scale:018d}'


def pair(name, bounds):
    a, b = bounds
    check(a <= b, (name, bounds))
    return {name+'_lo': display(a), name+'_hi': display(b, True)}


def endpoints(row, name):
    vals = tuple(Q(row[name+'_'+side]) for side in ('lo', 'hi'))
    check(0 < vals[0] <= vals[1], (name, vals))
    return vals


def label(bounds, r):
    lo, hi = bounds
    if r < lo:
        return 'force'
    if r > hi:
        return 'travel'
    if r == lo == hi:
        return 'both'
    return 'open'


def level(f, u, r):
    check(min(f, u, r) > 0, 'Positive force, stroke and allowance ratio required')
    return r / max(f, r*u)


def mode(keep):
    return {(True, True): 'all', (False, True): 'lower',
            (True, False): 'upper', (False, False): 'none'}[keep]


def decision(keep, interval, r):

    a, b = interval
    check(0 < a <= b and r > 0, 'Invalid ratio enclosure')
    kind = mode(keep)
    if kind == 'all' or kind == 'lower' and r >= b or kind == 'upper' and r <= a:
        return 'same'
    if kind == 'none' or kind == 'lower' and r < a or kind == 'upper' and r > b:
        return 'higher'
    return 'open'


def analyze(row):
    facts = {}
    for method in ('band', 'freq', 'tip'):
        f, u = (endpoints(row, method+'_'+q) for q in ('force','travel'))
        switch = f[0]/u[1], f[1]/u[0]
        src = endpoints(row, method+'_ratio')
        check(0 <= switch[0]-src[0] < Q('1e-18') and
              0 <= src[1]-switch[1] < Q('1e-18'), 'Inconsistent switch ratio')
        owners = tuple(row[method+'_'+q+'_path'] for q in ('force','travel'))
        if method == 'band':
            check(owners == ('P.U3', 'Q.C1'), 'Check the governing band channels')
            keep = (True, True)
        else:
            selected = tuple('PQ'[k]+'.'+v for k, v in enumerate(row['pattern'].split('/')))
            check(len(selected)==2 and set(owners) <= set(selected), 'Invalid retained channel')


            keep = tuple(method == 'freq' and x == y for x, y in
                         zip(owners, facts['band']['owners'], strict=True))
            for i, small in enumerate((f, u)):
                full = facts['band']['gains'][i]
                check(small == full if keep[i] else small[1] < full[0],
                      (row['case'], row['command'], method, 'Unresolved peak relation', i))
        facts[method] = dict(gains=(f, u), owners=owners, switch=switch, keep=keep)
    return facts


def evaluate(row, facts, method, ratio):
    r = Q(ratio)
    s, b = facts[method], facts['band']
    which, ref = (label(x['switch'], r) for x in (s,b))
    def admissible(info):
        f, u = info['gains']
        return level(f[1], u[1], r), level(f[0], u[0], r)
    p, q = admissible(s), admissible(b)
    result = decision(s['keep'], b['switch'], r)
    if result == 'same':
        check(p == q, 'Shared active maximum must have identical bounds')
        err = (Q(0),Q(0))
    else:
        err = (max(Q(0),100*(p[0]/q[1]-1)),100*(p[1]/q[0]-1))
        if result == 'higher':
            check(err[0] > 0, 'Overlapping amplitude enclosures')
    key = dict(case=row['case'], command=row['command'])
    if ratio == PROBES[0]:
        check('open' not in (which,ref) and which == row[method+'_at_3p60'],
              (key, 'Unresolved reference decision'))
    detail = dict(**key,tip_channels=row['pattern'],search=method,allowance_ratio_MNm=ratio,
                  limiting=which,band_limiting=ref,same_limit=int(which==ref) if 'open' not in (which,ref) else '',
                  force_owner=s['owners'][0],travel_owner=s['owners'][1],**pair('switch',s['switch']),
                  **pair('input_per_travel_N_per_um',p),**pair('excess_pct',err),verdict=result)
    probe = dict(**key,ratio_MNm=ratio,**pair('band_input',q),**pair('freq_input',p),
                 outcome=result,**pair('excess_pct',err)) if method == 'freq' else None
    return detail, probe


def pack(items):
    buf = io.StringIO(newline='')
    out = csv.DictWriter(buf, fieldnames=list(items[0]), lineterminator='\n')
    out.writeheader()
    out.writerows(items)
    return buf.getvalue().encode('utf8')


def tables(root):
    path = root/SOURCE
    check(path.is_file() and path == path.resolve(), 'Missing or redirected channel data')
    with path.open(encoding='utf-8-sig',newline='') as fh:
        data = list(csv.DictReader(fh,strict=True))
    check(len(data)==49 and all(None not in x and None not in x.values() for x in data),
          'Expected the complete study')
    rows = {(x['case'], x['command']):x for x in data}
    check(len(rows) == len({tuple(Q(x[k]) for k in ['n','H','micro','k_kNm','d_kNsm'])
                            for x in data}) == len(data),'Repeated setting')
    limits, tests, regions = [], [], {}
    for key, row in sorted(rows.items()):
        facts = analyze(row)
        for search in ('tip','freq','band'):
            limits.append(evaluate(row, facts, search, PROBES[0])[0])
        tests.extend(evaluate(row, facts, 'freq', r)[1] for r in PROBES)
        keep = facts['freq']['keep']
        kind = mode(keep)


        regions[key] = kind, facts['band']['switch'], keep, facts['freq']['owners']
    counts = Counter(v[0] for v in regions.values())
    check(counts == {'lower':12, 'upper':2, 'all':35}, ('Reconsider the classification',counts))
    edges, owners = [], set()
    for kind, op in [('lower',max),('upper',min)]:
        group = {k:v[1] for k,v in regions.items() if v[0] == kind}


        edge = tuple(op(q[i] for q in group.values()) for i in (0,1))
        active = [k for k, (a,b) in group.items()
                  if (b >= edge[0] if kind=='lower' else a <= edge[1])]
        check(len(active)==1 and group[active[0]]==edge, ('Unresolved edge', kind, active))
        key = active[0]
        owners.add(key)
        row = rows[key]
        edges.append(dict(edge=kind,settings=len(group),case=key[0],command=key[1],
                          tip_channels=row['pattern'],**pair('ratio_MNm',edge),
                          safe_MNm=display(edge[int(kind=='lower')], kind=='lower'),
                          outer_MNm=display(edge[int(kind=='upper')], kind=='upper')))
    l, h = edges
    check(Q(l['safe_MNm']) < Q(h['safe_MNm']), 'No certified common interval')
    recovery = []
    for k, (kind, chi, keep, who) in regions.items():
        row = rows[k]
        recovery.append(dict(case=k[0],command=k[1],tip_channels=row['pattern'],requirement=kind,
                             force_recovered=int(keep[0]),travel_recovered=int(keep[1]),
                             **pair('band_MNm',chi),determines_edge=int(k in owners),
                             freq_force_owner=who[0],freq_travel_owner=who[1]))
    for r in PROBES:
        res = [x for x in tests if x['ratio_MNm']==r]
        check(len(res)==49 and all(x['outcome']!='open' for x in res), ('Uncertain probe',r))
        safe = Q(l['safe_MNm']) <= Q(r) <= Q(h['safe_MNm'])
        if safe:
            check(all(x['outcome']=='same' for x in res), ('Interior point',r))
        if Q(r)<Q(l['outer_MNm']) or Q(r)>Q(h['outer_MNm']):
            check(any(x['outcome']=='higher' for x in res), ('Exterior point',r))
    return {k+'.csv':pack(x) for k,x in [('limits',limits),('recovery',recovery),
                                        ('probes',tests),('common_interval',edges)]}


def tests():
    n = 0


    for f,u in product(map(Q,(1,2,7)),repeat=2):
        for phi, psi in product(map(Q,(1,2,4)),repeat=2):
            a,b = f/phi, u/psi
            keep = a==f, b==u
            for r in (f/u/6, f/u, a/b, (f/u+a/b)/2, f/u*6):
                p = min(r/a, 1/b)
                q = min(r/f, 1/u)
                check(p==level(a,b,r) and q==level(f,u,r),'Reciprocal rule')
                check(decision(keep,(f/u,f/u),r)==('same' if p==q else 'higher'),
                      'Equality and tie')
                check(min(phi,psi)<=p/q<=max(phi,psi),'Envelope ratio')
                n += 1
    for keep in product((True,False),repeat=2):
        verdict = decision(keep,(Q(2),Q(4)),Q(3))
        check(verdict==('open' if keep[0]!=keep[1] else 'same' if keep[0] else 'higher'),
              'Enclosure uncertainty')
        n += 1
    for vals in ((0,1,1),(1,-1,1),(1,1,0)):
        try:
            level(*vals)
        except ValueError:
            n += 1
        else:
            raise AssertionError('Invalid input accepted')
    for z in (Q(1,3), Q(-1,7), Q(2), Q(5,10**21)):
        a, b = Q(display(z)), Q(display(z,True))
        check(a <= z <= b and b-a<=Q(1,10**18), 'Decimal enclosure')
        n += 1
    return n


def main():
    p = argparse.ArgumentParser(description='Admissible input for an unknown cable path and separate force and stroke limits.')
    p.add_argument('mode',choices=['units','build','compare','audit','replay'])
    p.add_argument('--work',type=Path)
    args = p.parse_args()
    print('Allowance algebra, ties, uncertainty and rejection tests',tests(),flush=True)
    if args.mode=='units':
        return
    supplied = args.mode in ('audit','replay')
    work = args.work.resolve() if args.work else ROOT
    if args.mode!='audit':
        check(not work.is_relative_to(ROOT) and not ROOT.is_relative_to(work),'External work required')
    else:
        check(args.work is None, 'Audit reads the supplied package')
    if not supplied:
        check((work/SOURCE).read_bytes() == (ROOT/SOURCE).read_bytes(),
              'The channel inputs differ from the verified study')
    result = tables(ROOT if supplied else work)
    if args.mode in ('replay','build'):
        out = work/OUTPUT
        out.mkdir(parents=True,exist_ok=False)
        for name, content in result.items():
            (out/name).write_bytes(content)
    if args.mode in ('audit','compare','replay'):
        for loc in {work, ROOT}:
            folder = loc/OUTPUT
            check({p.name for p in folder.iterdir()}==set(result),'Unexpected or missing output')
            for name, content in result.items():
                item = folder/name
                check(item.resolve()==item and item.read_bytes()==content,('Output differs',name))
    print('Admissible input', args.mode, {k:v.count(b'\n')-1 for k,v in result.items()})


if __name__=='__main__':
    main()
