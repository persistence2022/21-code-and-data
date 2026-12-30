from pathlib import Path
import sys,os,hashlib,json,csv,datetime,time
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'resolution'))
from model import *
from operator_check import iterative
from factorized import factor,Factored,nodal
from switches import design_input
from functools import lru_cache
import multiblade as mb

SPEEDS=[.75,1.02625,1.034375,1.0425,1.050625,1.05875,1.066875,1.27]
STUDIES=[(8,6),(12,8),(12,10),(16,10)]

@lru_cache(1)
def components(home,n):
    folder=home/'anchor_results'/'locked'/'refined'
    data=records(folder/'geometry.csv');s=basis(5,n)
    paths=[]
    x=np.array([float(r['x_m'])for r in data if r['profile']=='0'])
    dev=records(folder/'device.csv')
    for i in (0,1):
        e=np.array([float(r['e_m'])for r in data if r['profile']==str(i)])

        a=mechanics.trace(s,'frozen',x,e,'frozen',0)
        paths.append(a)
    geom=NS(paths=paths,s=s)
    p=params(sr.params(home,5),geom,'length')
    for i,v in enumerate(p):
        assert abs(float(dev[i]['kc_Nm'])/v.kc-1.)<1e-13
        assert abs(float(dev[i]['mc_kg'])/v.mc-1.)<1e-13
    return geom,p,design_input(home,12)[1][2]

def worker(args):
    home,n,H,om=args
    geom,pars,pt=components(home,n)
    k,d=pt
    factors=factor(geom.s,om,geom.paths[0]['base'])
    physical=nodal(geom.s.b,om)
    rows=[];decisions=[];controls=[]
    for i,path in enumerate(geom.paths):
        y=Factored(geom.s.b,om,6,H,path['base'],factors)
        p=pars[i]
        dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
        data=dict(n_el=48*n,H=H,speed=om,route=i,k_kNm=k,d_kNsm=d)
        cache={}
        group=[]
        for j in range(3):
            system=limits.System(y,p,1.,mm.rv,k,d,j)
            lo,hi,w,count,bins=limits.single_band(system,p,0.,tol=2e-7)
            U,r,df,num=iterative(y,w,r=8)
            gain=ports_at(y,w,j,p,U,k,d).gain
            assert lo-1e-8<=gain<=hi+1e-8
            for keep in [24,48,64]:
                if keep not in cache:
                    Y,basis_rank,err=mb.build(physical,path['load'],keep)
                    cache[keep]=dyn.system(Y,om,dev,k,d)
                v=cache[keep].harmonic(w,[0,1,-1][j],4)
                rel=abs(v/gain-1.)
                controls.append(dict(**data,sector=j+1,omega=w,keep=keep,point=gain,mbc=v,rel=rel))
                if rel<=dyn.PROTOCOL['relative_gain_limit']:break
            group.append(dict(**data,sector=j+1,omega=w,lower=lo,upper=hi,full=gain,mbc=v,keep=keep,rel=rel,
               accepted=int(rel<=dyn.PROTOCOL['relative_gain_limit']),residual=r,symmetry=df,iterations=num,calls=count,
               first=bins[0,0],last=bins[-1,1],leaves=len(bins)))
        rows+=group
        a,b,c=group
        top=max(group,key=lambda v:v['lower'])
        margin=top['lower']-max(v['upper']for v in group if v!=top)
        decisions.append(dict(**data,upper_minus_collective_low=c['lower']-a['upper'],
                   upper_minus_collective_high=c['upper']-a['lower'],controlling=top['sector']if margin>0. else 0,
                   max_gain_low=top['lower'],max_gain_high=max(v['upper']for v in group),margin=margin,
                   max_relative=max(v['rel']for v in group),min_mu=factors[-1]['mu_min'],gvd_min=factors[-1]['gvd_min']))
    print(n,H,om,[t['controlling']for t in decisions],max(v['rel']for v in rows),flush=True)
    return rows,decisions,controls

def unit():

    assert list(mm.speeds)==[.75,1.,1.27]
    assert len(set(SPEEDS))==len(SPEEDS) and SPEEDS==sorted(SPEEDS)

def run(home,dest,workers,small):
    unit()
    jobs=[(home,n,h,w)for n,h in (STUDIES[:1]if small else STUDIES)for w in (SPEEDS[3:4]if small else SPEEDS)]
    if workers==1 or small:out=list(map(worker,jobs))
    else:
        with ProcessPoolExecutor(max_workers=min(workers,len(jobs)))as pool:out=list(pool.map(worker,jobs))
    rows,decisions,controls=[sum((x[i]for x in out),[])for i in range(3)]
    save(dest,'sector_bounds',rows);save(dest,'ranking',decisions);save(dest,'mbc',controls)
    if any(not r['accepted']for r in rows):raise ArithmeticError('Additional modal comparison required')
    assert len(rows)==6*len(jobs)
    print('Checked channels',len(rows),'maximum MBC change',max(r['rel']for r in rows))
if __name__=='__main__':
    if sys.flags.optimize:raise ValueError('Assertions must be enabled')
    home=Path(sys.argv[1]).resolve();dest=Path(sys.argv[2]).resolve()
    assert not dest.is_relative_to(ROOT)
    run(home,dest,int(sys.argv[3]),'--small'in sys.argv)

