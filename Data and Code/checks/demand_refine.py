from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import time,os,csv,json,hashlib,tempfile,sys,shutil
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from numpy.linalg import norm
from demand_bound import Band,need,BASE,HERE,NAMES,spread,harmonic_bound,transform
from demand_scan import (caseplan,sha,digest,identity,emit,read,settings,systems,
                         change_order,channel_code,cached,tag,SPEEDS)
from demand_direct import solve_one
STAGES=('fine_tiles','fine_peaks','eligible','fixed_phase')
LIMITS=np.array([2.e-8,5.e-7,5.e-7,5.e-7,5.e-7,5.e-7,5.e-7])
P_DEG=9
GRID=4096
LOW_MODES=10

def rebuild_basis(y):
    from factorized import Factored

    return Factored(y.b,y.om,LOW_MODES,y.N,{'Q':y.full_P},
           (y.full_mu,np.eye(len(y.full_mu)),y.full_G,y.stats))

def refine(kernel):

    nodes=[(0,m) for m in range(16)]
    keep=[]
    nc=0
    while nodes:
        pending=[]
        for depth,index in nodes:
            need(depth<=22,('Refinement stalled',depth,index))
            h=np.ldexp(.125,-depth)
            w=5+(2*index+1)*h
            q=kernel.local(w,h)
            nc+=1
            if q is not None:keep.append((depth,index,w,h,q))
            else:pending.extend(((depth+1,index*2),(depth+1,index*2+1)))
        floor=np.maximum.reduce([x[-1][0]for x in keep])if keep else np.zeros(len(NAMES))
        frozen=[]
        for depth,index,w,h,q in keep:
            if np.all(q[1]<=floor*(1.+LIMITS)):frozen.append((depth,index,w,h,q))
            else:
                if depth>=22:raise ArithmeticError(('Resolution floor',w,q[1]/floor-1,LIMITS))
                pending.extend(((depth+1,index*2),(depth+1,index*2+1)))
        nodes,keep=pending,frozen
    keep.sort(key=lambda x:x[2])
    need(nc==2*len(keep)-16 and keep[0][2]-keep[0][3]==5. and keep[-1][2]+keep[-1][3]==9.,
         'Final cover')
    need(all(q[2]+q[3]==z[2]-z[3] for q,z in zip(keep,keep[1:])),'Missing frequency')
    return keep
def device_floor(model,w,h,details):






    A,D1,D2=model.s.coefficient(w)
    lu=lu_factor(A,check_finite=False)
    solve=lambda z:lu_solve(lu,z,check_finite=False)
    xs=[solve(model.b)]
    xs.append(solve(-h*(D1@xs[-1])))
    for _ in range(2,model.degree+1):
        xs.append(solve(-h*(D1@xs[-1])-h*h*(D2@xs[-2])))
    Y=np.vstack(xs)@model.C
    controls=(transform(model.degree)@Y).reshape(-1,3,model.L)
    need(np.max(norm(controls[0]-details[-1],axis=1)/norm(details[-1],axis=1))<1e-10,'Coefficient recurrence')
    delta=abs(controls-controls[0]).sum(axis=-1).max(0)[1:]
    floor=details[7][1:3]-delta-details[5][1:3]-details[6][1:3]
    need(min(floor)>0,'Unresolved device response in the tip cell')
    return floor,delta

def mixcheck(y,p,pt,j,w):
    x,err,it,bal=solve_one(y,p,*pt,j,w)
    normed=norm(x,axis=1)

    low,high=harmonic_bound(x[1:],y.orders,16384)
    return np.r_[normed[0],low,abs(x[1:,y.N]),normed[1:]],high,err,bal

def scan(cfg,data,profile,out):
    n,t,hs=cfg
    sub=out/'balance'
    sub.mkdir()
    trial,z,rv=systems(data,sub,n,t,hs)
    xs={k:[] for k in STAGES}
    systems0={(i,om):rebuild_basis(z.system[i][om]) for i in (0,1) for om in SPEEDS}
    for h in hs:
        for lab,commands,original,grid in settings(data,n,h,t,profile=='pilot'):
            pt=tuple(float(commands[0][v])for v in ('k_kNm','d_kNsm'))
            t0=time.perf_counter()
            tip_stations=[]
            for i in (0,1):
                work=[]
                for io,om in enumerate(SPEEDS):
                    y=change_order(systems0[i,om],h)
                    for j in range(3):
                        name=channel_code(n,h,t,lab,i,io,j)
                        s=Band(y,z.sets[i],*pt,j,mode='reference',degree=P_DEG,phases=GRID)
                        cover=refine(s)
                        L=np.vstack([r[-1][0]for r in cover])
                        U=np.vstack([r[-1][1]for r in cover])
                        lower=L.max(0)
                        upper=U.max(0)
                        need(np.all((upper/lower-1.)<=LIMITS+1.e-12),'Interval spread')
                        for q,(d,k,w,g,v)in enumerate(cover):
                            tile=dict(id=name,a=w-g,b=w+g,level=d,gamma=v[2],margin=v[3])
                            for qty,bl,bh in zip(NAMES,L[q],U[q],strict=True):
                                tile[qty+'_low']=bl
                                tile[qty+'_high']=bh
                            xs['fine_tiles'].append(tile)
                            if U[q,0]>=lower[0]:
                                work.append((name,w,g,v,s))
                        for q,field in enumerate(NAMES):
                            frequency=cover[np.argmax(L[:,q])][2]
                            eligible=U[:,q]>=lower[q]
                            r=np.flatnonzero(eligible)
                            xs['fine_peaks'].append(dict(id=name,quantity=field,lower=lower[q],upper=upper[q],
                                frequency=frequency,first=cover[r[0]][2]-cover[r[0]][3],
                                last=cover[r[-1]][2]+cover[r[-1]][3],cells=len(cover),tolerance=LIMITS[q]))


                        if i==0:tip_stations.append({})
                        for q in (1,2,3,4):
                            tip_stations[io*3+j][i,q]=cover[np.argmax(L[:,q])][2]
                best=max(u[3][0][0] for u in work)
                for name,w,g,v,s in work:
                    if v[1][0]<best:continue
                    floors,delta=device_floor(s,w,g,v)
                    xs['eligible'].append(dict(id=name,a=w-g,b=w+g,tip_floor=best,tip_cap=v[1][0],
                       elastic_min=floors[0],elastic_max=v[1][1],stroke_min=floors[1],stroke_max=v[1][2],
                       force_variation=delta[0],stroke_variation=delta[1]))

            if n==576 and h==8 and lab in ('joint','retain'):
                for io,om in enumerate(SPEEDS):
                    for j in range(3):
                        selected=tip_stations[io*3+j]
                        for f in (1,2,3,4):
                            w=.5*(selected[0,f]+selected[1,f])
                            for i in (0,1):
                                y=change_order(systems0[i,om],h)
                                low,upper,e,b=mixcheck(y,z.sets[i],pt,j,w)
                                code=channel_code(n,h,t,lab,i,io,j)
                                xs['fixed_phase'].append(dict(id=code,basis=NAMES[f],omega=w,
                                    **dict(zip(NAMES,low)),elastic_hi=upper[0],stroke_hi=upper[1],residual=e,equilibrium=b))
            print('Refined',tag(n,h,t),lab,len(xs['fine_tiles']),'tiles',round(time.perf_counter()-t0,3),flush=True)
    for name in STAGES:
        if xs[name]:emit(out/(name+'.csv'),xs[name])
    return dict(case=f'grid{n}_T{t}',cells=len(xs['fine_tiles']),peaks=len(xs['fine_peaks']))
def run_piece(args):
    data,cache,cfg,profile,meta=args
    sig=digest([meta,cfg,profile])
    colony=cache/('grid%d_T%d'%cfg[:2])
    if colony.exists():
        if not cached(colony,sig):raise RuntimeError('Rebuild in an unused cache. Signature mismatch.')
        print('Verified refinement cache',colony.name,flush=True)
        return colony
    with tempfile.TemporaryDirectory(prefix='evidence_',dir=cache)as d:
        out=Path(d)/'records'
        out.mkdir()
        stats=scan(cfg,data,profile,out)
        keys={p.relative_to(out).as_posix():sha(p)for p in sorted(out.rglob('*'))if p.is_file()}
        stats.update(signature=sig,dependencies=meta,outputs=keys)
        (out/'complete.json').write_text(json.dumps(stats,indent=1),encoding='utf8')
        need(cached(out,sig),'Save error')
        out.rename(colony)
    return colony
def compute(data,out,cache,profile='full',workers=2):
    data=Path(data).resolve(strict=True)
    out=Path(out).resolve()
    cache=Path(cache).resolve()
    for path in (out,cache):
        for src in (data,HERE.parent):
            need(not path.is_relative_to(src) and not src.is_relative_to(path),'Separate source and results')
    need(not out.is_relative_to(cache) and not cache.is_relative_to(out),'Separate cache and output')
    need(not out.exists()or not any(out.iterdir()),'Choose an empty destination')
    out.mkdir(parents=True,exist_ok=True)
    cache.mkdir(parents=True,exist_ok=True)
    meta=identity(data,profile)
    meta['refinement']=sha(Path(__file__))
    tasks=[(data,cache,t,profile,meta)for t in caseplan(profile)]
    if len(tasks)>1 and workers>1:
        with ProcessPoolExecutor(max_workers=min(workers,3))as pool:paths=list(pool.map(run_piece,tasks))
    else:paths=list(map(run_piece,tasks))
    need(meta==dict(identity(data,profile),refinement=sha(Path(__file__))),'Inputs changed during evaluation')
    for name in STAGES:
        sources=[d/(name+'.csv') for d in paths if (d/(name+'.csv')).is_file()]
        if name=='fixed_phase'and profile=='pilot':
            need(not sources,'Pilot conditions')
            continue
        need(len(sources)==(min(len(tasks),2) if name=='fixed_phase'else len(tasks)),('Refinement files',name))
        with (out/(name+'.csv')).open('xb')as f:
            head=None
            for p in sources:
                with p.open('rb')as g:
                    title=g.readline()
                    if head is None:
                        head=title
                        f.write(title)
                    need(title==head,'Unexpected columns')
                    shutil.copyfileobj(g,f)
    print('Refinement finished',profile,flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Refinement and a test over every possible tip maximizer.')
    p.add_argument('--data',type=Path,default=BASE)
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--profile',choices=('pilot','contrast','full'),default='full')
    a=p.parse_args()
    compute(a.data,a.results,a.cache,a.profile,a.workers)

