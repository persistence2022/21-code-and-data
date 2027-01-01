from pathlib import Path
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from information import R,E,POLICIES,need,mm,save,jobs,SPEEDS,band,fixed_cover,sectorname
from joint import Model,geometry,reference,load,N
from information import enclose,get_ends,command
from joint import norm,solve_physical
from channel_review import components
from stability import metric,dyn
from preload import nodal_svd

GRIDS=((20,12),(24,14))
RADII=(0,17,18,25,53,54,100)

@lru_cache(1)
def build(div,H):
    m=Model(div,H,keep=8)
    for v,p in zip(load(N/'cross_results/n576_H8_load0/C/device.csv'),m.p,strict=True):
        for key,val in [('mi_kg',p.mi*mm.rv),('kc_Nm',p.kc),('mc_kg',p.mc)]:
            need(abs(float(v[key])/val-1.)<1.e-12,'Physical transfer')
    return m

def benchmark(spec):
    div,H=spec
    m=build(div,H)
    k=dict(n=m.n,H=m.H)
    records=[]
    for i,path in enumerate('PQ'):
        x,g,items,res=m.propose(0,0,path,0)
        rec,channel=band(m.y,m.p,i,x,0,tol=9.e-9)
        need(rec['low']-1.e-6<=g<=rec['high']+1.e-6 and res<2.e-6,'Independent candidate')
        if not i:
            base,cuts=fixed_cover(m.y,m.p,x,items,g,0,3.e-8)
            ref=dict(**k,k_P=x[0],d_P=x[1],**base,upper=rec['high'],width_ppm=1.e6*(rec['high']/base['lower']-1.))
            points=[dict(n=m.n,**z)for z in cuts]
        else:
            need(rec['high']<ref['lower']<=ref['upper'] and 0<ref['width_ppm']<.1,'Governing path')
            ref.update(k_Q=x[0],d_Q=x[1],upper_Q=rec['high'])
        records+=[dict(**k,**r)for r in channel]
    print('Reference',ref,flush=True)
    return [ref],points,records

def frozen(cfg):
    div,om=cfg
    geom,pars,_=components(N,div)
    F=nodal_svd(geom.s.b,om)
    rows=[]
    for i,keep in product((0,1),(24,48)):
        p=pars[i]
        dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
        Y,r,err=dyn.mb.build(F,geom.paths[i]['load'],keep)
        v=metric(Y,om,dev,(562.,573.,114.,116.,250))
        need(v['ceiling']<1. and v['decay']>0 and v['storage']>0,'Frozen stability')
        rows.append(dict(n=div*48,path='PQ'[i],Omega=om,modes=keep,rank=r,static=err,**v))
    print('Stability',div*48,om,max(r['ceiling']for r in rows),flush=True)
    return rows

def specifications(source):
    t=load(source/'policy_ends.csv')
    return [dict(b=int(s['b']),policy=s['policy'],path=s['path'],c=int(s['c']),k=float(s['k']),d=float(s['d']))for s in t]

def selected(rows,b,pol):
    z=[r for r in rows if r['b']==b and r['policy']==pol]
    need(len(z)==(1 if pol=='shared'else 2)*(1 if b==R else 2),'Command table')
    return z

def send(cfg):
    items,div,H,ref,i=cfg
    model=build(div,H)
    need(model.n==int(ref['n']) and model.H==int(ref['H']),'Grid reference')
    scale=np.array([float(ref[x])for x in ('lower','upper')])
    return enclose(items,model,i,scale)

FILES=('boxes','channels','vertices','segments')
def output(name,groups):
    for lab,records in zip(FILES,zip(*groups),strict=True):
        save(name+'_'+lab+'.csv',[r for block in records for r in block])

def program(folder,small=False):
    rows=specifications(folder)
    specs=GRIDS[:1]if small else GRIDS
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        fm=[pool.submit(frozen,(div,om))for div,H in specs for om in (SPEEDS[:1]if small else SPEEDS)]
        tests=list(pool.map(benchmark,specs))
        for idx,s in enumerate(('references','witness','nominal')):
            save('transfer_'+s+'.csv',[r for group in tests for r in group[idx]])
        save('transfer_stability.csv',[r for item in fm for r in item.result()])
        runs=[]
        for (div,H),g in zip(specs,tests,strict=True):
            for b,pol,i in product((25,)if small else RADII,POLICIES,range(2)):
                runs.append((selected(rows,b,pol),div,H,g[0][0],i))
        output('transfer',list(pool.map(send,runs)))

def control_inputs(folder):
    prec=load(Path(__file__).resolve().parent/'results/precision_settings.csv')
    theta={}
    for r in prec:
        if r['id']=='measured':
            z=np.array([float(r['k']),float(r['d'])])
            need((z==theta.setdefault(r['path'],z)).all(),'Baseline pair')
    return specifications(folder),theta

def controlled(cfg):
    rows,theta,div,i,variant=cfg
    path='PQ'[i]
    model=geometry(div)
    lo,hi=get_ends(rows,i)
    half=R-rows[0]['b']
    centre=(lo+hi)/2.
    rise=np.array([model.p[i].mi*mm.rv*49.*half*1.e-9,0.])
    direction=(hi-lo)/2.
    if variant=='pivot':centre=theta[path]
    elif variant=='intercept':pass
    elif variant=='spring':rise[0]=direction[0]
    else:raise ValueError(variant)
    nodes=[dict(path=path,policy=variant,c=v*half,b=R-half,k=x[0],d=x[1])for v in (-1,1)for x in [centre+v*rise]]
    return enclose(nodes,model,i,reference(model))

def calibrations(folder,small=False):
    rows,theta=control_inputs(folder)
    variations=('pivot','intercept','spring')
    work=[(selected(rows,b,'identified'),theta,div,i,kind)for b,div,i,kind in product((25,), (12,16),range(2),variations)]
    if small:work=work[:1]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        output('control',list(pool.map(controlled,work)))

def probe(group):
    records,slabs=group
    out=[]
    normalized=((0.,0.,0.,0.),(.33,-.74,-.71,.82),(-.89,.98,.97,-.93),(-.28,-.49,.34,-.70))
    for row in records:
        n=int(row['n'])
        i='PQ'.index(row['path'])
        b=int(row['b'])
        model=geometry(n//48)
        p=model.p[i]
        lo,hi=(np.array([float(row[f])for f in t])for t in (('km','dmn'),('kp','dpl')))
        w=np.array([R-b,b,E,E])
        ids=np.flatnonzero(w)
        corners=np.array(list(product((-1,1),repeat=len(ids))))
        for om,j,w0 in ((.75,0,6.528724),(1.27,2,7.327291),(1.,1,8.816357)):
            y=model.y[i,om]
            key=(row['b'],row['policy'],row['n'],row['path'],om,sectorname(j))
            err_bound=slabs[key]
            def solve(t):
                z=np.zeros(4)
                z[ids]=t
                c,res,ek,ed=w*z
                x=command(c,b,lo,hi)
                kd=x*(1.+1.e-6*np.array([ek,ed]))
                need(np.max(abs(.5*(lo+hi)+.5*(hi-lo)*z[0]-x))<2.e-12,'Command reconstruction')
                resp,_,_,err=solve_physical(y,p,p.mi*mm.rv*(1.+(c+res)*1.e-6),1000*kd[0],1000*kd[1],j,w0,external=0)
                return resp[0],max(err),dict(c=c,residual_ppm=res,dk=ek,dd=ed,k=kd[0],d=kd[1])
            vectors,balance,_=zip(*(solve(v)for v in corners))
            for rec in normalized:
                v=np.array(rec)[ids]
                weights=np.prod((1.+corners*v)/2.,axis=1)
                need(abs(weights.sum()-1.)<1.e-14 and np.max(abs(weights@corners-v))<1.e-14,'Barycentric weights')
                z,eq,trace=solve(v)
                defect=norm(z-np.einsum('i,i...->...',weights,vectors))
                upper=err_bound*min(1.,4*(1-weights.max()))
                residual=max(*balance,eq)
                need(residual<1.e-9 and defect<upper and norm(z)<=float(row['gain_upper']),'Interior equilibrium')
                out.append(dict(b=b,policy=row['policy'],n=n,path=row['path'],Omega=om,sector=sectorname(j),omega=w0,
                                **trace,peak=norm(z),defect=defect,bound=upper,fraction=defect/upper,balance=residual))
    return out

def inside(folder,small=False):
    boxes=load(folder/'policy_boxes.csv')
    slabs={}
    for t in load(folder/'policy_segments.csv'):
        w={'C':6.528724,'L':8.816357,'U':7.327291}[t['sector']]
        if float(t['Omega'])!={'C':.75,'L':1.,'U':1.27}[t['sector']]:continue
        if float(t['left'])<=w<float(t['right']):
            key=(t['b'],t['policy'],t['n'],t['path'],float(t['Omega']),t['sector'])
            need(key not in slabs,'Unique frequency interval')
            slabs[key]=float(t['increment'])
    need(len(slabs)==3*len(boxes),'Probe coverage')
    work=[([r for r in boxes if r['n']==n and r['path']==p],slabs)for n,p in product(('576','768'),'PQ')]
    if small:work=work[:1]
    with ProcessPoolExecutor(max_workers=min(jobs(),4))as pool:
        data=[r for block in pool.map(probe,work)for r in block]
    print('Balance',len(data),max(x['balance']for x in data),max(x['fraction']for x in data),flush=True)
    save('control_interior.csv',data)

if __name__=='__main__':
    root=Path(sys.argv[1]).resolve(strict=True)
    tiny='--small'in sys.argv
    if '--transfer'in sys.argv:program(root,tiny)
    else:
        calibrations(root,tiny)
        inside(root,tiny)
