import tempfile
from pathlib import Path
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from numpy.linalg import norm
from demand_scan import systems,read,emit,change_order,need,BASE,HERE
from demand_bound import Band,transform

WIDTH=2.**-17
MODES=18
GRID=8192
SAFETY=1.e-11
DEGREE=8

def projected_floor(model,v):

    L=model.L
    raw=v[-1][1:]
    orders=model.y.orders
    freq=np.zeros((2,GRID),complex)
    freq[:,orders%GRID]=raw
    ind=abs(np.fft.fft(freq,axis=1)).argmax(1)
    U=np.exp((-2j*np.pi/GRID)*ind[:,None]*orders)
    central=np.sum(raw*U,axis=1)
    unit=np.conj(central)/abs(central)
    ctrl=model.last
    need(norm(ctrl[0]-v[-1])/norm(v[-1])<1.e-11,'Center')
    scalar=(np.sum(ctrl[:,1:]*U[None,:,:],axis=2)*unit[None,:]).real
    delta=v[5][1:3]+v[6][1:3]
    floor=scalar.min(0)-delta
    need(min(floor)>0 and max(abs(abs(central)/v[7][1:3]-1))<1e-10,'Angular projection')
    return floor

class Local(Band):
    def controls(self,w,h):
        v=self.local(w,h)
        need(v is not None,'Neumann series at selected frequencies')
        M,F,G=self.inverse(w,h)
        X=[M@self.b]
        X.append(-F@X[0])
        for _ in range(2,self.degree+1):X.append(-F@X[-1]-G@X[-2])
        Y=(self.Ct@np.stack(X,axis=1))
        self.last=(transform(self.degree)@Y.T).reshape(-1,3,self.L)
        return v

def tighten(sources,d):
    data,t,n,eligible=d
    hd,hh=zip(*((int(sources[r['id']]['H']),r)for r in eligible))
    with tempfile.TemporaryDirectory()as tmp:
        trial,z,rv=systems(data,Path(tmp),n,t,hd)
    from factorized import Factored
    models={}
    def get(code):
        r=sources[code]
        i=int(r['receiver'])
        om=float(r['Omega'])
        if (i,om)not in models:
            ref=z.system[i][om]
            models[i,om]=Factored(ref.b,om,MODES,max(hd),{'Q':ref.full_P},
               (ref.full_mu,np.eye(len(ref.full_mu)),ref.full_G,ref.stats))
        y=change_order(models[i,om],int(r['H']))
        return Local(y,z.sets[i],float(r['k_kNm']),float(r['d_kNsm']),int(r['sector'])-1,degree=DEGREE,phases=GRID)
    tile_groups=defaultdict(list)
    for r in eligible:
        code=r['id']
        u=sources[code]
        tile_groups[u['case'],u['command'],u['receiver']].append((code,float(r['a']),float(r['b'])))
    results=[]
    for key,nodes in tile_groups.items():
        kernels={c:get(c)for c in dict.fromkeys(a[0]for a in nodes)}
        best=0.
        previous=[]
        ancestors=[]
        while nodes:
            current=[]
            for code,a,b in nodes:
                w,h=(a+b)/2.,(b-a)/2.
                s=kernels[code]
                v=s.controls(w,h)
                fl=(1-SAFETY)*projected_floor(s,v)
                hi=(1+SAFETY)*v[1]
                lo=(1-SAFETY)*v[0]
                best=max(best,lo[0])
                row=dict(id=code,a=a,b=b,tip_lo=lo[0],tip_hi=hi[0],elastic_min=fl[0],
                    elastic_max=hi[1],stroke_min=fl[1],stroke_max=hi[2],gamma=v[2],margin=v[3])
                current.append(row)
            nodes=[]
            for row in current:
                code,a,b=row['id'],row['a'],row['b']
                if row['tip_hi']>=best and b-a>WIDTH:
                    ancestors.append(row)
                    mid=.5*(a+b)
                    nodes.extend(((code,a,mid),(code,mid,b)))
                else:previous.append(row)
        for r in ancestors:
            r['subdivided']=1
            r['best_center']=best
            r['possible']=0
            results.append(r)
        for r in previous:
            r['subdivided']=0
            r['best_center']=best
            r['possible']=int(r['tip_hi']>=best)
            results.append(r)
        need(any(r['possible']for r in previous),'No survivor')
    print('Local coverage',n,t,len(results),sum(r['possible']for r in results),flush=True)
    return results

def run(job):return tighten(*job)

def compute(data,coarse,fine,target,workers=2):
    data,coarse,fine,target=[Path(v).resolve()for v in (data,coarse,fine,target)]
    for src in (data,coarse,fine,HERE.parent):
        need(not(target.is_relative_to(src)or src.is_relative_to(target)),'Separate output')
    need(not target.exists() or not any(target.iterdir()),'Choose an empty folder')
    target.mkdir(parents=True,exist_ok=True)
    sources={r['id']:r for r in read(coarse/'settings.csv')}
    cases=defaultdict(list)
    for r in read(fine/'eligible.csv'):
        q=sources[r['id']]
        cases[int(q['micro']),int(q['n'])].append(r)
    need(len(cases)==6,'Balanced pair coverage')
    tasks=[({r['id']:sources[r['id']]for r in v},(data,t,n,v))for (t,n),v in cases.items()]
    if workers>1:
        with ProcessPoolExecutor(max_workers=min(2,workers))as pool:out=list(pool.map(run,tasks))
    else:out=list(map(run,tasks))
    emit(target/'local_tiles.csv',[r for x in out for r in x])

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Refine all eligible tip-peak cells and enclose the device response on each survivor.')
    p.add_argument('--data',type=Path,default=BASE)
    for field in ['coarse','fine','target']:p.add_argument('--'+field,type=Path,required=True)
    p.add_argument('--workers',type=int,default=2)
    compute(**vars(p.parse_args()))

