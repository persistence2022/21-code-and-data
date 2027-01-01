from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
import sys
import numpy as np

A=Path(__file__).resolve().parent
N=A.parent/'numerical'
sys.path.insert(0,str(A))
sys.path.insert(0,str(A.parent/'checks'))
from receiving import selected,specifications,output
from information import R,enclose,need,mm,save,jobs,SPEEDS,band,fixed_cover
from joint import Speed,Trial,Model
from curvature_study import beam,damping
from channel_review import components
from stability import dyn,metric
from preload import nodal_svd
from separation import assess

GRIDS=((12,8),(16,10),(20,12),(24,14))
MEASUREMENTS=((17,'shared'),(100,'identified'),(25,'identified'),(53,'identified'))

@lru_cache(1)
def alpha(div):
    return damping(beam(div))

@lru_cache(1)
def calibrated(div,H):
    m=Model(div,H,keep=8)
    a=alpha(div)
    m.start=m.y[0,.75].alpha
    for y in m.y.values():
        need(y.alpha==m.start,'Initial calibration')
        y.alpha=a
        y.b=dict(y.b,alpha=a)
    for i,om,sector in product((0,1),SPEEDS,range(3)):
        m.s[i,om,sector]=Speed(Trial(m.y[i,om],m.p[i],mm.rv,*m.pt,nm=10),sector)
    return m

def nominal(spec):
    div,H=spec
    m=calibrated(div,H)
    cols=dict(n=m.n,H=H)
    data=[]
    for i,path in enumerate('PQ'):
        kd,gain,targets,res=m.propose(0,0,path,0)
        e,peaks=band(m.y,m.p,i,kd,0,tol=9.e-9)
        need(e['low']-1.e-6<=gain<=e['high']+1.e-6 and res<2.e-6,'Reference candidate')
        if i==0:
            cover,details=fixed_cover(m.y,m.p,kd,targets,gain,0,3.e-8)
            ref=dict(**cols,alpha_before=m.start,alpha=alpha(div),k_P=kd[0],d_P=kd[1],**cover,upper=e['high'],
                     width_ppm=1.e6*(e['high']/cover['lower']-1.))
            rows=[dict(n=m.n,**r)for r in details]
        else:
            need(e['high']<ref['lower']<=ref['upper']and 0<ref['width_ppm']<.1,'Path and width')
            ref.update(k_Q=kd[0],d_Q=kd[1],upper_Q=e['high'])
        data+=[dict(**cols,**t)for t in peaks]
    print('Reference',ref,flush=True)
    return [ref],rows,data

def checks(spec):
    div,om=spec
    a=alpha(div)
    geom,pars,_=components(N,div)
    F=nodal_svd(geom.s.b,om)
    F.alpha=a
    data=[]
    for i,keep in product((0,1),(24,48)):
        p=pars[i]
        dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
        Y,r,err=dyn.mb.build(F,geom.paths[i]['load'],keep)
        need(np.linalg.norm(Y['C']-a*Y['M'])<1.e-12,'Model damping')
        z=metric(Y,om,dev,(562.,573.,114.,116.,250))
        need(z['ceiling']<1 and z['decay']>0 and z['storage']>0,'Storage and decay')
        data.append(dict(n=div*48,path='PQ'[i],Omega=om,modes=keep,rank=r,static=err,alpha=a,**z))
    print('Stability',div*48,om,max(r['ceiling']for r in data),flush=True)
    return data

def transfer(spec):
    div,H,rows,i,ref=spec
    m=calibrated(div,H)
    need(m.y[i,.75].alpha==ref['alpha'] and m.n==ref['n'],'Reference match')
    return enclose(rows,m,i,np.array([ref['lower'],ref['upper']]))

def run(folder,small=False):
    pairs=specifications(folder)
    specs=GRIDS[-1:]if small else GRIDS
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        jobs0=[pool.submit(checks,(div,om))for div,H in specs for om in ((.75,)if small else SPEEDS)]
        refs=list(pool.map(nominal,specs))
        for j,part in enumerate(('references','witness','nominal')):
            save('calibrated_'+part+'.csv',[r for t in refs for r in t[j]])
        save('calibrated_stability.csv',[r for j in jobs0 for r in j.result()])
        tasks=[]
        for (div,H),k in zip(specs,refs,strict=True):
            for b,pol in (MEASUREMENTS[-1:]if small else MEASUREMENTS):
                for i in range(2):tasks.append((div,H,selected(pairs,b,pol),i,k[0][0]))
        output('calibrated',list(pool.map(transfer,tasks)))
    values,probes=assess(Path.cwd(),'calibrated')
    need(not probes,'Reassembly grouping')
    for lab,z in zip(('pairs','channels','outcomes'),values,strict=True):
        save('distance_'+lab+'.csv',z)
    for r in values[-1]:print('Damping transfer',r,flush=True)

if __name__=='__main__':
    dest=Path.cwd().resolve()
    if dest.is_relative_to(A.parent.parent)or any(dest.iterdir()):raise ValueError('Run in a new empty folder')
    run(Path(sys.argv[1]).resolve(strict=True),'--small'in sys.argv[2:])