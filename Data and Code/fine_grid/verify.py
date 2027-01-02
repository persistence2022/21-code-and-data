from pathlib import Path
import csv
from itertools import product
from collections import defaultdict
import math
import sys

ROOT=Path(__file__).resolve().parent/'results'
CAL=('nodal','curvature')
SCHEMES=(('joint',25),('fixed',53),('joint',53),('joint',54))
GRIDS={576:8,768:10,960:12,1152:14,1440:14,1728:14,2016:14,2304:14}
CHANNELS=tuple(product('PQ',(.75,1.,1.27),'CLU'))

def check(state,name):
    if not state:
        raise ArithmeticError(name)

def same(a,b):
    check(math.isclose(a,b,rel_tol=1.e-11,abs_tol=1.e-8),('Different values',a,b))

def inspect(folder=ROOT):
    def number(v):
        try:
            x=float(v)
        except ValueError:
            return v
        check(math.isfinite(x),'Nonfinite output')
        return x
    def get(name,k=None):
        with (Path(folder)/(name+'.csv')).open(encoding='utf-8-sig',newline='') as fp:
            rows=[{j:number(v) for j,v in r.items()} for r in csv.DictReader(fp,strict=True)]
        if k is not None: check(len(rows)==k,('Size',name,len(rows),k))
        return rows
    def key(r,ks):
        return tuple(r[k] for k in ks.split())
    def unique(name,ks,k):
        tab={key(r,ks):r for r in get(name,k)}
        check(len(tab)==k,'Unique '+name)
        return tab
    pair='n calibration'
    channel=pair+' path Omega sector'
    policy=pair+' policy b'
    nom=unique('reference',pair,16)
    axes=set(product(GRIDS,CAL))
    check(set(nom)==axes,'Grids')
    nominal=unique('nominal',channel,288)
    stability=unique('storage',pair+' path Omega modes',192)
    for k,row in nom.items():
        check(row['area']==260000 and row['H']==GRIDS[k[0]],'Command cover')
        check(row['upper_Q']<row['lower']<=row['upper'] and row['width_ppm']<.0316,'Reference enclosure')
        for path in 'PQ':
            x=[nominal[k+(i,om,s)] for i,om,s in CHANNELS if path==i]
            same(max(z['upper'] for z in x),row['upper' if path=='P' else 'upper_Q'])
            for om,keep in product((.75,1.,1.27),(24,48)):
                z=stability[k+(path,om,keep)]
                check(min(z['decay'],z['storage'],z['mass_min'])>0 and
                      max(z['rho128'],z['rho256'])<z['ceiling']<1.,'Storage')
                same(z['alpha'],row['alpha'])
    for r in get('witness',32)+get('cuts',4):
        check(r['relative']<1.e-9 and r['residual']<1.e-9,'Reconstructed cuts')
    blocks=get('blocks')
    cells=defaultdict(list)
    for r in blocks:
        check(0<=r['gamma']<.95 and 0<r['terminal']<1 and r['schur']>0,'Inverse and tail')
        check(r['vertices'] in (0,64) and r['left']<r['right'],'Cells')
        cells[key(r,channel)].append(r)
    check(len(cells)==288,'Carrier groups')
    for k,group in cells.items():
        check(group[0]['left']==5. and group[-1]['right']==9. and
              all(r['right']==s['left'] for r,s in zip(group,group[1:])),'Contiguous frequency range')
    summaries=unique('summary',policy,64)
    direct=unique('direct',policy,64)
    gains=unique('channels',policy+' path Omega sector',1152)
    for axis,scheme in product(axes,SCHEMES):
        k=axis+scheme
        best=summaries[k]
        group=[gains[k+c] for c in CHANNELS]
        same(max(r['upper_ppm'] for r in group),best['upper_ppm'])
        same(max(r['lower_ppm'] for r in group if r['lower_ppm']!=''),best['lower_at_policy'])
        for c,r in zip(CHANNELS,group):
            cell=cells[axis+c]
            same(max(t[scheme[0]+str(scheme[1])] for t in cell),r['gain_upper'])
            same(r['upper_ppm'],1.e6*(r['gain_upper']/nom[axis]['lower']-1))
            if r['lower_ppm']!='':
                same(r['lower_ppm'],1.e6*(r['gain_lower']/nom[axis]['upper']-1))
                check(abs(r['dm']-r['c'])<=scheme[1] and abs(r['dm'])<=100 and
                      max(abs(r['dk']),abs(r['dd']))<=1000,'Compatible vertex')
                check(r['lower_ppm']<=r['upper_ppm'],'Gain ordering')
            if scheme[1]==53 and c[0]=='P':
                same(r['k_plus'],570.1658 if scheme[0]=='joint' else 570.1652)
        q=direct[k]
        check(q['lower']-1.e-8<=q['reconstructed']<=q['upper']+1.e-8 and q['residual']<1.e-9,'Direct response')
        check(max(q['lower'],q['vertex_lower'])<=min(q['upper'],q['vertex_upper']),'Independent vertex')
    proof=unique('lower','b',2)
    for b in (53,54):
        q=proof[(b,)]
        check(q['area']==260000 and q['reading']==100-b,'Whole command rectangle')
        same(q['lower_ppm'],(q['lower']-1)*1.e6)
        support=[r for r in get('cuts') if r['b']==b]
        check(len(support)==2 and {r['dm'] for r in support}=={100-2*b,100},'Admissible endpoints')
        for row in support:
            s=row['sector']
            ref=nom[q[s+'_grid'],q[s+'_calibration']]
            same(ref['upper'],row['reference'])
            check(abs(row['dm']-row['reading'])==b and row['dk']==-row['dd'] and abs(row['dk'])==1000,'Support state')
    def worst(s,b,field='upper_ppm'):
        return max(summaries[k+(s,b)][field] for k in axes)
    check(worst('fixed',53,'lower_at_policy')>1000,'Specified command')
    a=worst('joint',25)
    b=worst('joint',53)
    c=worst('joint',54)
    check(a<proof[53,]['lower_ppm']<=b<=1000<proof[54,]['lower_ppm']<=c,'Decisions')
    return dict(slabs=len(blocks),vertex_slabs=sum(int(r['vertices']>0) for r in blocks),
                width_ppm=max(r['width_ppm'] for r in nom.values()),
                direct_residual=max(r['residual'] for r in direct.values()),
                multiplier=max(r['ceiling'] for r in stability.values()),
                known_25=a,lower_53=proof[53,]['lower_ppm'],upper_53=b,
                gain_25=1.e6*(1000.-a)/(2001000.+a),gain_53=1.e6*(1000.-b)/(2001000.+b),
                stress_25=(1.e6+a)*1000050./999950.-1.e6,
                lower_54=proof[54,]['lower_ppm'],upper_54=c,fixed_lo=worst('fixed',53,'lower_at_policy'),
                fixed_hi=worst('fixed',53))

if __name__=='__main__':
    print(inspect(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT))
