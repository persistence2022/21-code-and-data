import csv
import tempfile
from pathlib import Path
from collections import Counter, defaultdict
import numpy as np
from frequency_conditions import all_inputs, points, MESHES, STRAINS, AREAS, selections, verify_cells
from spectral_stationary import read, write
from spectral_angles import require, circle_max
from demand_scan import sha


def samples(c, stations, keep):
    by_input = defaultdict(list)
    for v in stations:
        by_input[v['route'],float(v['omega'])].append(v)
    ref = {}
    require(set(by_input)=={(q,f)for q in ('P','Q')for f in points(c)},'Direct carrier assignments')
    for f in points(c):
        amp = []
        for q in ('P','Q'):
            raw = by_input[q,f]
            h = c['H']
            require([int(y['order']) for y in raw]==list(range(-h,h+1)), 'Missing signed order')
            for v in raw:
                require(v['P']==c['P'] and 0<=float(v['defect'])<1.e-10
                        and 0<=float(v['equilibrium'])<1.e-8 and 0<=float(v['max_stationary'])<1.e-10,
                        'Station data')
            s = np.array([complex(float(v['real']),float(v['imag']))for v in raw])
            vals = [circle_max(s*m)for m in keep]
            require(max(t[2]for t in vals)<1.e-10, 'Repeated stationarity check')
            amp.append(np.array([t[0]for t in vals]))
        ref[f] = 1.e6*(amp[0]/amp[1]-1.)
    return ref


def regroup(path, conditions):
    ref = read(path/'conditions.csv')
    raw = defaultdict(list)
    for v in read(path/'points.csv'):
        raw[v['P']].append(v)
    cells = defaultdict(list)
    for v in read(path/'cells.csv'):
        cells[v['P'],v['area']].append(v)
    check = {z['P']for z in ref}
    require(len(check)==len(ref) and set(raw)==check and set(cells)=={(k,t)for k in check for t in AREAS},
            'Input keys')
    out, anchors = [], []
    for r in ref:
        c, target = conditions[r['P']]
        require(set(c)==set(r) and all(str(v)==r[k]for k,v in c.items()),'Changed physical inputs')
        lab,keep = selections(c['n'],c['H'])
        truth = samples(c,raw[c['P']],keep)
        for area in AREAS:
            out.extend(verify_cells(c,target,lab,area,cells[c['P'],area],truth))
        for k,t in enumerate(lab):
            vals=['hull_a','witness_P','witness_Q','mean_a','midpoint','mean_b','hull_b']
            fixed,free,source=target[t]
            row=dict(P=c['P'],Q=c['Q'],mask=k,method=t[0],n1=t[1],n2=t[2],
                     fixed=fixed,free=free,sample=source)
            row.update({s+'_ppm':truth[c[s]][k]for s in vals})
            anchors.append(row)
    return out, anchors


def summarize(source, result):
    c = all_inputs(source)
    comparisons, points = [], []
    for n in MESHES:
        for t in STRAINS:
            f = result/f'case_{n}_{t}'
            rows,direct = regroup(f, c)
            require({z['P']for z in rows}=={k for k,(v,_) in c.items()
                                          if (v['n'],v['micro'])==(n,t)},'Grid assignment')
            comparisons.extend(rows)
            points.extend(direct)
    require(len({(v['P'],v['area'],v['mask'])for v in comparisons})==len(comparisons)==28752
            and len({(v['P'],v['mask'])for v in points})==len(points)==14376,'Coverage')
    basic = {(v['P'],v['mask']):v for v in comparisons if v['area']=='mean'}
    for row in comparisons:
        if row['area']!='hull':continue
        inner = basic[row['P'],row['mask']]
        require(inner['status']!='reversal' or row['status']!='consistent','Nested domains')
        require(row['status']!='consistent' or inner['min_signed_direct_ppm']>-7.e-5,'Inconsistent signs')
    groups=defaultdict(list)
    for r in comparisons:
        for fam in ('base','common','unique'):
            if fam=='unique' or r['sample'] in (fam,'shared'):
                groups[fam,r['area'],r['channel']].append(r)
    summary=[]
    for (fam, region, channel), g in sorted(groups.items()):
        num = Counter(v['status'] for v in g)
        moved=[v for v in g if v['changed']==1]
        separated=[v for v in g if v['status']=='consistent']
        vals=[min(abs(v['low']),abs(v['high']))for v in separated]
        row = dict(family=fam, area=region, channel=channel, pairs=len(g),
                   consistent=num['consistent'], reversal=num['reversal'], unresolved=num['open'],
                   across_cells=sum(v['unresolved']>0 for v in g),
                   changed=len(moved),changed_consistent=sum(v['status']=='consistent'for v in moved),
                   missed_rectangle=sum(v['rectangle_open']>0 for v in separated),
                   min_gap_ppm=min(vals) if vals else '', worst_direct_miss=max(v['direct_miss_ppm']for v in g))
        summary.append(row)
    for s in AREAS:
        for fam,size in [('base',5544),('common',9936),('unique',14376)]:
            rows=[r for r in summary if r['area']==s and r['family']==fam]
            require(sum(x['pairs']for x in rows)==size,'Summary size')
            print('Common frequency',s,fam,*(sum(x[k] for x in rows)for k in
                  ('consistent','reversal','unresolved','changed','changed_consistent','missed_rectangle')),flush=True)
    return {'classified':comparisons, 'anchors':points, 'summary':summary}


def check(source, result):
    tables = summarize(source,result)
    with tempfile.TemporaryDirectory() as tmp:
        for name, rows in tables.items():
            p = Path(tmp)/(name+'.csv')
            write(p,rows)
            require(sha(p)==sha(result/p.name),'Different common-frequency reduction '+name)
    print('Checked continuous frequency domains and independent evaluations',flush=True)

