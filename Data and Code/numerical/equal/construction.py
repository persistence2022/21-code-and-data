import sys
from pathlib import Path
import numpy as np
from scipy.optimize import root
_H=Path(__file__).resolve().parent
sys.path.insert(0,str(_H.parent/'guides'))
from mechanics import basis,beta,line,values,actions,analytic,trace,geometry,routes,NS,mm,sr
def operator(s,x):
    u,v=values(s.mesh,x)
    Z=np.diff(u,axis=0)/np.diff(x)[:,None]

    return s.U.T@np.stack([Z[0]-v[0],v[1]-Z[0],Z[1]-v[1],v[2]-Z[1]],axis=1)
def project(x,e,n=1):

    h=np.diff(x);a=np.diff(e)/h
    c=1./np.sqrt(1+n*a*a);Q=np.eye(3)[[0,1,1,2]]
    v=Q@e
    dc=-n*(a*c**3/h)[:,None]*np.diff(np.eye(3),axis=0)
    return v*c.repeat(2),Q*c.repeat(2)[:,None]+v[:,None]*dc.repeat(2,axis=0)
def task(s,x,h):
    e=line(h,s.rho,s.L,x)
    P=operator(s,x)
    M=np.array([s.mode,s.t])@P
    T=P.T@P
    q,_=project(x,e)
    a=P@q
    target=np.r_[M@q,q@T@q]
    Q=np.eye(3)[[0,1,1,2]]
    U=M@Q;G=Q.T@T@Q
    z=np.cross(*U);z/=np.linalg.norm(z)
    straight=np.sqrt(1.-(beta-s.rho*h)**2)*e
    y=straight-2.*(straight@G@z)/(z@G@z)*z
    def evaluate(y,n=1):
        w,V=project(x,y,n)
        return (np.r_[M@w,w@T@w]-target)/target, np.vstack([M,2.*w@T])@V/target[:,None]
    res=root(evaluate,y,jac=True,tol=1.e-12)
    diff,j=evaluate(res.x)
    other=P@project(x,res.x)[0]
    candidates=np.unique(np.r_[x,geometry('stations')[0]])
    frac=np.max(np.interp(candidates,x,res.x)/routes.chord(candidates))
    return NS(e=e,a=a,P=P,M=M,T=T,target=target,seed=y,yy=res.x,diff=diff,j=j,other=other,
              gap=np.linalg.norm(a-other)/np.linalg.norm(a),frac=frac,evaluate=evaluate)

import itertools,json,csv,os
from mechanics import product,protocol
cfg=json.loads((_H/'equality.json').read_text('utf8'))
def stations():
    u=np.sort(np.r_[geometry('stations')[0][1:-1],routes.L*.9])
    assert len(np.unique(u))==len(u)==cfg['stations']
    return u
def save(directory,name,rows):
    f=Path(directory)/(name+'.csv')
    f.parent.mkdir(exist_ok=True,parents=True)
    with f.open('w',encoding='utf8',newline='')as stream:
        a=csv.DictWriter(stream,list(rows[0]),lineterminator='\n')
        a.writeheader()
        for r in rows:
            a.writerow({k:format(v,'.17g') if isinstance(v,(float,np.floating))else v for k,v in r.items()})
def table(directory,name):
    with (Path(directory)/(name+'.csv')).open(encoding='utf8')as fp:return list(csv.DictReader(fp))
def single(s):
    rows=[]
    for z in stations():
        x=np.array([0.,z,s.L])
        for h in cfg['tip_projection_m']:
            v=task(s,x,h)
            check=trace(s,'single',x,v.yy,'primary',0)
            assert np.linalg.norm(check['coord']-v.other)/np.linalg.norm(v.other)<1.e-11
            err=max(abs(v.diff))
            row=dict(tip=h,x=z,root0=v.seed[0],turn0=v.seed[1],end0=v.seed[2],
                root1=v.yy[0],turn1=v.yy[1],end1=v.yy[2],gap=v.gap,max_chord_fraction=v.frac,
                residual=err,matched=int(err<=cfg['max_error']),same_side=int(min(v.yy)>=0.),
                within=int(v.frac<=cfg['max_chord_fraction']),distinct=int(v.gap>cfg['min_difference']))
            row['eligible']=int(all(row[g] for g in ['matched','same_side','within','distinct']))
            rows.append(row)
    return rows
def integral_blocks(s,x):


    T=np.zeros((6,6));a=np.zeros(6)
    for j,(lo,hi)in enumerate(zip(x[:-1],x[1:])):
        r=np.r_[lo,s.st[(s.st>lo)&(s.st<hi)],hi]
        EI=np.interp(r,s.st,s.EI)
        q=(r-lo)/(hi-lo)
        for i,v in enumerate([1.-q,q]):
            a[2*j+i]=product(r,v,s.L-r,EI)
            for k,w in enumerate([1.-q,q]):
                T[2*j+i,2*j+k]=product(r,v,w,EI)
    return T,a
def rank(A):
    sing=np.linalg.svd(A,compute_uv=False)
    return sing[-1]/sing[0]
class Pair:
    def __init__(self,s,x,integral=False):
        self.x=x=np.array(x);self.s=s
        assert np.all(np.diff(x)>0)and len(x)==4
        self.dx=np.diff(x);self.D=np.diff(np.eye(4),axis=0)/self.dx[:,None]
        self.Q=Q=np.eye(4)[[0,1,1,2,2,3]]
        u,v=values(s.mesh,x)
        V=np.diff(u,axis=0)/self.dx[:,None]
        P=s.U.T@np.stack([part for j in range(3)for part in [V[j]-v[j],v[j+1]-V[j]]],axis=1)
        self.P=P
        self.M=np.array([s.mode,s.t])@P;self.T=P.T@P
        if integral:self.T,self.M[1]=integral_blocks(s,x)
        self.U=self.M@Q;self.G=Q.T@self.T@Q
        self.N=np.linalg.svd(self.U/np.linalg.norm(self.U,axis=1)[:,None],full_matrices=True)[2][2:].T
        self.B=self.N@np.linalg.inv(np.linalg.cholesky(self.N.T@self.G@self.N).T)
        checkpts=np.unique(np.r_[x,stations()])
        self.chord=np.stack([np.interp(checkpts,x,w) for w in np.eye(4)],axis=1)/routes.chord(checkpts)[:,None]
        self.integral=integral
    def projection(self,e):
        a=self.D@e;c=1./np.sqrt(1.+a*a);p=self.Q@e
        J=self.Q*c.repeat(2)[:,None]-p[:,None]*(a*c**3)[:,None].repeat(2,axis=0)*self.D.repeat(2,axis=0)
        return p*c.repeat(2),J
    def raw(self,e):
        w,V=self.projection(e)
        return np.r_[self.M@w,w@self.T@w],np.vstack([self.M,2.*w@self.T])@V
    def begin(self,h):
        self.h=h;self.straight=line(h,self.s.rho,self.s.L,self.x)
        self.target,J=self.raw(self.straight)
        w,Q=self.projection(self.straight)
        self.w=w
        self.rank0=rank(J/self.target[:,None])
        self.port0=rank(self.P@Q)
        assert abs(self.target[0]/beta-1)<1.e-10
        if not self.integral:
            e=self.straight*np.sqrt(1.-(beta-self.s.rho*h)**2)
            self.center=e-self.B@(self.B.T@self.G@e)
            self.radius=np.sqrt((e-self.center)@self.G@(e-self.center))
            self.radial=(e-self.center)/self.radius
            z=self.B.T@self.G@self.radial
            assert abs(z@z-1.)<1.e-9
            r=self.B@np.array([-z[1],z[0]])
            self.ortho=r if r[np.argmax(abs(r))]>0 else-r
            assert max(abs(np.r_[self.U@e,e@self.G@e]/self.target-1.))<1.e-10
        return self
    def initial(self,j):
        th=2*np.pi*j/cfg['phases'];c=np.cos(th);d=np.sin(th)
        start=self.center+self.radius*(c*self.radial+d*self.ortho)
        fourth=(-d*self.radial+c*self.ortho)@self.G
        fourth=fourth/np.linalg.norm(fourth)
        err=max(abs(np.r_[self.U@start,start@self.G@start]/self.target-1.))
        assert err<1.e-10
        return start,fourth,err
    def solve(self,start,fourth,seed=None):
        def residual(e):
            obs,J=self.raw(e)
            return np.r_[obs/self.target-1.,fourth@(e-start)],np.vstack([J/self.target[:,None],fourth])
        z=root(residual,start if seed is None else seed,jac=True,tol=1.e-12)
        e=z.x;v,J=residual(e)
        w,V=self.projection(e);diff=w-self.w

        gap=np.sqrt(max(0.,diff@self.T@diff)/self.target[2])
        return NS(e=e,res=max(abs(v[:3])),orth=abs(v[3]),gap=gap,j=J,
                  port=rank(self.P@V),rank=rank(J),iterations=z.nfev)
    def stats(self,e):
        return min(e),max(self.chord@e),np.degrees(np.arctan(max(abs(self.D@e))))
def rowkey(r):
    return dict(tip=r.h,x1=r.x[1],x2=r.x[2],rank_straight=r.rank0,rank_port=r.port0)
def choices(r):
    for j in range(1,cfg['phases']):
        seed,fourth,raw=r.initial(j)
        low,frac,angle=r.stats(seed)
        row=dict(**rowkey(r),phase=j,raw_err=raw,seed_min=low,seed_frac=frac,seed_angle=angle)
        row.update({k:''for k in ['e0','e1','e2','e3','residual','phase_error','port_rank','jac_rank','calls','gap','min_arm','max_fraction','max_angle']})
        if low<0. or frac>cfg['max_chord_fraction']:
            code='start_geometry'
        else:
            z=r.solve(seed,fourth)
            low,frac,angle=r.stats(z.e)
            row.update(dict(e0=z.e[0],e1=z.e[1],e2=z.e[2],e3=z.e[3],residual=z.res,phase_error=z.orth,
                        port_rank=z.port,jac_rank=z.rank,calls=z.iterations,gap=z.gap,min_arm=low,max_fraction=frac,max_angle=angle))
            if max(z.res,z.orth)>cfg['max_error']:code='root'
            elif z.gap<=cfg['min_difference']:code='trivial'
            elif low<0. or frac>cfg['max_chord_fraction']:code='geometry'
            elif angle>cfg['angle_deg']:code='angle'
            elif min(z.port,z.rank,r.rank0,r.port0)<=cfg['min_rank_ratio']:code='rank'
            else:code='eligible'
        row['status']=code
        yield row
def select(s,dest):
    from collections import Counter
    singles=single(s)
    save(dest,'single',singles)
    print('One-guide trial',len(singles),'eligible',sum(r['eligible']for r in singles),flush=True)
    out=[];station_rows=[]
    for a,b in itertools.combinations(stations(),2):
        model=Pair(s,[0.,a,b,s.L])
        for h in cfg['tip_projection_m']:
            model.begin(h)
            z=list(choices(model))
            out.extend(z)
            sub=[r for r in z if r['status']=='eligible']
            station_rows.append(dict(**rowkey(model),count=len(sub),best_gap=max((r['gap']for r in sub),default=0.)))
    save(dest,'attempts',out);save(dest,'station_pairs',station_rows)
    print('Two-guide trial',len(out),Counter(r['status']for r in out),flush=True)
    best=[]
    for h in cfg['tip_projection_m']:
        eligible=[r for r in out if r['status']=='eligible'and r['tip']==h]
        if eligible:
            r=max(eligible,key=lambda v:v['gap']);best.append(r)
            print('tip',h,'eligible',len(eligible),'selected',r['x1'],r['x2'],r['phase'],'gap',r['gap'],flush=True)
    if best:save(dest,'selected',best)
def modules():
    s=basis(5,2)
    x=np.array([0.,14.35,55.35,s.L])
    r=Pair(s,x).begin(.30)
    e0,x4,err=r.initial(3)
    ref=Pair(s,x,True).begin(.30)
    for arm in [r.straight,e0,np.array([1.,.4,.8,.4])]:
        direct=trace(s,'proof',x,arm,'test',0)
        w,V=r.projection(arm)
        assert np.linalg.norm(r.P@w-direct['coord'])/np.linalg.norm(direct['coord'])<1.e-11
        a,xy,_=analytic(s,x,arm)
        o,J=ref.raw(arm)
        assert max(abs(o[1:]/[xy,a]-1.))<1.e-10
        for d in np.eye(4):
            h=1.e-5
            od=(ref.raw(arm+h*d)[0]-ref.raw(arm-h*d)[0])/(2*h)
            assert max(abs((od-J@d)/o))<1.e-7
    assert min(r.rank0,r.port0)>1.e-8
    print('Segment work, exact integral and derivative checks passed. Ranks',r.rank0,r.port0,flush=True)
    for j in range(32):
        r.initial(j)
    print('Linearized geometry circle reproduces all three projections.')
if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError('Enable assertions')
    if sys.argv[1]=='tests':modules()
    elif sys.argv[1]=='search':select(basis(5,int(sys.argv[3])),sys.argv[2])
    else:raise ValueError(sys.argv[1])

