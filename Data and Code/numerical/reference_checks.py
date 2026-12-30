import argparse,hashlib,math,csv,sys
from pathlib import Path
from fractions import Fraction as Q
ROOT=Path(__file__).resolve().parent

def read(p):
    with p.open(encoding='utf-8-sig',newline='') as h:
        raw=csv.DictReader(h,strict=True)
        keys=raw.fieldnames
        need(keys and all(keys) and len(keys)==len(set(keys)),('Invalid header',p))
        result=list(raw)
        need(all(None not in row and None not in row.values() for row in result),('CSV row width',p))
        return result
def need(ok,tag):
    if not ok:raise ArithmeticError(tag)
def numeric(a,k):return float(a[k])
def check(w):
    beam=w/'continuum_results'/'refined'
    z=read(beam/'summary.csv')[0]
    omega=float((Q(z['omega_rad_s_low'])+Q(z['omega_rad_s_high']))/2)
    goal={(v['parameter'],v['row'],v['col']):float((Q(v['value_low'])+Q(v['value_high']))/2)
          for v in read(beam/'coefficients.csv')}
    need(len(goal)==238,'Block count')
    measured=read(w/'shooting_results'/'unit'/'uniform.csv')
    need(len(measured)==8 and len({x['identity']for x in measured})==8 and
         all(0<=float(r['error'])<1.e-10 for r in measured),'Uniform beam checks')
    pairs=[('B','modal_scaled'),('R','cross_scaled'),('J','moment_scaled'),('K','self_scaled')]
    for kind,n in [('pilot',2),('run',6)]:
        folder=w/'shooting_results'/kind
        levels=read(folder/'levels.csv')
        data=read(folder/'coefficients.csv')
        need(len(levels)==n and len(data)==n*238,'Shooting records')
        need([int(x['substeps']) for x in levels]==[4*2**j for j in range(n)],'Refinement steps')
        for line in levels:
            div=line['substeps']
            need(int(line['intervals'])==54*int(div),'Material and cable boundaries')
            parts=[r for r in data if r['substeps']==div]
            keys=lambda r:(r['parameter'],r['row'],r['col'])
            need(len(parts)==len({keys(r) for r in parts})==238,div)
            for x in parts:
                u=goal[keys(x)]
                d=abs(u-float(x['shooting']))
                need(abs(u-float(x['reference_midpoint']))<=abs(u)*1.e-14,'Grouped reference')
                need(abs(d-float(x['absolute_error']))<=max(abs(u)*1.e-14,1.e-27),'Operator to shooting')
            for k,f in pairs:
                vals=[p for p in parts if p['parameter']==k]
                a=max(abs(float(x['shooting'])-goal[keys(x)])for x in vals)
                b=max(abs(goal[keys(x)])for x in vals)
                need(abs(a/b-float(line[f]))<2.e-14,'Block error '+f)
            e=abs(float(line['omega_rad_s'])/omega-1)
            need(abs(e-float(line['frequency_relative']))<2.e-14,'Eigenfrequency error')
        if kind=='run':
            need(all(float(line[f])<q for f,q in [('frequency_relative',5.e-9),('end_residual',1.e-9),
                 ('modal_scaled',1.e-7),('cross_scaled',5.e-7),('moment_scaled',5.e-7),
                 ('self_scaled',5.e-7),('reciprocity',1.e-9)]),'Shooting tolerance')
            for k,f in pairs:
                need(all(float(x[f])>float(y[f])for x,y in zip(levels,levels[1:])),f)
    for mode in ('integral','discrete','main','refined'):
        rows=[r for r in read(w/'order_results/full/slopes.csv') if r['metric']==mode]
        need(len(rows)==128,'Derivative partitions')
        for r in rows:
            need(Q(r['slope_t_low'])<=Q(r['slope_t_high'])<0 and
                 0<Q(r['rate_a_low'])<=Q(r['rate_a_high']),'Derivative order')
            need(Q(r['value_low'])>0 and Q(r['q'])<1,'Inverse')
    print('Independent spectral, endpoint and derivative checks passed. Final shooting intervals',line['intervals'])

def compare(w):
    check(w)
    for tag,n in [('continuum_results',18),('order_results',8),('shooting_results',5)]:
        files=lambda d:{p.relative_to(d).as_posix()for p in (d/tag).rglob('*.csv')}
        got=files(w)
        need(got==files(ROOT)and len(got)==n,tag)
        for key in sorted(got):
            f,g=ROOT/key,w/key
            if f.read_bytes()==g.read_bytes():continue
            need(tag=='shooting_results',key)

            a=read(f);b=read(g)
            need(len(a)==len(b)and a[0].keys()==b[0].keys(),key)
            for x,y in zip(a,b):
                for col,h in x.items():
                    if h==y[col]:continue
                    need(col not in ('parameter','substeps','row','col','intervals','identity'),(col,key))
                    scale={'B':.01,'R':2.e-7,'J':3.e-9,'K':5.e-8}.get(x.get('parameter'),1.)
                    need(math.isclose(float(h),float(y[col]),rel_tol=5.e-11,abs_tol=1.e-11*scale),(key,col))
            print('Shooting table passed stated tolerance',key)
        print(tag,len(got),'tables compared')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Reconcile continuous operator bounds with independent boundary shooting.')
    ap.add_argument('--work',type=Path,default=ROOT)
    ap.add_argument('--compare',action='store_true')
    args=ap.parse_args()
    (compare if args.compare else check)(args.work.resolve())
