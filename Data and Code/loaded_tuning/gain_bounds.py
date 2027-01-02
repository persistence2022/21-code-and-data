from pathlib import Path
from decimal import Decimal as D
from collections import Counter
import csv, sys
from itertools import product

def require(v):
    if not v:
        raise ArithmeticError('Inconsistent measurement domain or response bounds')

def tables(root):
    def read(label):
        with (root/(label+'.csv')).open(encoding='utf-8-sig',newline='')as fp:
            return list(csv.DictReader(fp))
    ref,other=read('references')
    require(D(ref['lower'])>D(other['upper']) and ref['path']=='P')
    q,r=read('observation')
    require(D(q['reaction_kN'])<0<D(r['reaction_kN']))
    stable=read('stability')
    require(len(stable)==12 and max(D(s['ceiling'])for s in stable)<1)
    ends=read('commands')
    require(len(ends)==4)
    points=read('loaded_vertices')
    for path,om,j in product('PQ',('.75','1','1.27'),'CLU'):
        same=lambda u:u['path']==path and D(u['Omega'])==D(om) and u['sector']==j
        cuts=sorted(filter(same,read('loaded_segments')),key=lambda t:D(t['left']))
        require(D(cuts[0]['left'])==5 and D(cuts[-1]['right'])==9)
        require(all(D(a['right'])==D(b['left'])for a,b in zip(cuts,cuts[1:])))
        group=list(filter(same,points))
        require(Counter(tuple(D(g[k]) for k in ('c','residual_ppm','dk','dd')) for g in group)==
                Counter(product((-75,75),(-25,25),(-1000,1000),(-1000,1000))))
        for v in group:
            pair,=[t for t in ends if t['path']==path and D(t['c'])==D(v['c'])]
            require(D(v['dm'])==D(v['c'])+D(v['residual_ppm']))
            for key in ('k','d'):
                actual=D(pair[key])*(1+D(v['d'+key])/D(10)**6)
                require(abs(actual-D(v['actual_'+key]))<D('1e-9'))
        b,=filter(same,read('bounds'))
        require(D(b['weighted_ratio'])>1 and D(b['uniform_ratio'])>1)
        require(max(D(v['upper']) for v in group)==D(b['tight_upper']))
    unit=D('1e6')
    upper=(max(D(row['tight_upper']) for row in read('bounds'))/D(ref['lower'])-1)*unit
    claimed,=read('policy')
    require(abs(upper-D(claimed['upper_ppm']))<D('1e-7'))
    limits={row['data']:D(row['lower_ppm'])for row in read('exclusions')}
    require(limits['both']<=D(claimed['lower_at_policy'])<upper<1000)
    states=read('cuts')
    for title in limits:
        pair=[s for s in states if s['data']==title]
        require(len(pair)==2 and pair[0]['c']==pair[1]['c'])
        require(all(abs(D(s['dm'])-D(s['c']))<=D(s['b']) for s in pair))
        if title in ('both','path_only'):
            require(pair[0]['path']==pair[1]['path'])
    calculations=[]
    for name,x in limits.items():
        is_upper=name=='both'
        v=upper if is_upper else x
        radius=unit*abs(v-1000)/(2*unit+1000+v)
        for perturbation in (0,50):
            factor=(unit+perturbation)/(unit-perturbation)
            y=(unit+v)*(factor if is_upper else 1/factor)-unit
            require(y<1000 if is_upper else y>1000)
            calculations.append(dict(data=name,bound='upper' if is_upper else 'lower',error_ppm=perturbation,
                excess_ppm=float(y),critical_error_ppm=float(radius)))
    return calculations

def write(results,output):
    rows=tables(results)
    with (output/'gain_error.csv').open('w',newline='',encoding='utf-8') as fp:
        w=csv.DictWriter(fp,list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(r)

if __name__=='__main__':
    write(Path(sys.argv[1]),Path(sys.argv[2]))