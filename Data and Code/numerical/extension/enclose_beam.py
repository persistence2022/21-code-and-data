from pathlib import Path
import sys,time,os,json
import numpy as np
import pandas as pd
import wide
from ports import c,beta,mc,kc,write
from peak_grid import storage,checkpoint,name,stable,Cached
from refine import mix_response,r0
D=Path(__file__).resolve().parent

class Slice:
    def __init__(self,A,i,x,sector,r):
        self.name=(A.om,i,x,sector)
        self.x=x;self.ratio=r
        self.freq=u=A.omega[i]
        self.v=v=u+A.om*A.n
        self.n=n=A.ns
        self.eye=np.eye(n)
        W=A.tower(A.U[i:i+1],np.array([u]),[0,1,-1][sector])[0]
        E=np.zeros((3*n,n))
        E[::3,:]=self.eye*beta*(1-x)
        E[1::3,:]=self.eye*beta*x/A.b['rest_slope']
        y0=W[0::3,A.N*3];f=E.T@W[:,A.N*3]
        R=E.T@W@E
        T=W[::3]@E
        p=kc-2*mc*v**2;s=kc+mc*v**2
        L=self.eye+R*p
        q=np.linalg.solve(L,f)
        Ls=np.linalg.solve(L,R*s)
        self.a=(y0-T@(p*q))*1e6
        self.H=(T*s-(T*p)@Ls)*1e6
        self.h=s*q/1000
        self.B=(np.diag(kc-(r*c['mi_kg']+2*mc)*v**2)-s[:,None]*Ls)/1000
    def matrix(self,X):
        return self.B+(X[:,0,None,None]+1j*X[:,1,None,None]*self.v)*self.eye
    def gain(self,X):
        h=np.linalg.solve(self.matrix(X),np.broadcast_to(self.h,(len(X),self.n))[...,None])[...,0]
        return np.linalg.norm(self.a+h@self.H.T,axis=1)
    def lower(self,X):
        Q=np.linalg.inv(self.matrix(X))
        h=Q@self.h
        y=self.a+h@self.H.T
        gain=np.linalg.norm(y,axis=1)
        u=y.conj()/gain[:,None]

        g=((u@self.H)[:,None,:]@Q)[:,0,:]
        a=X[:,2];b=X[:,3]
        lin=a*abs(np.sum(g*h,axis=1).real)+b*abs(np.sum(g*h*self.v,axis=1).imag)
        rho=np.hypot(a[:,None],b[:,None]*self.v)
        l2=lambda z:np.sqrt((abs(z)**2).sum(axis=-1))
        t=np.linalg.norm(Q*rho[:,None,:],axis=(1,2))
        h0=(Q@h[...,None])[...,0];h1=(Q@(h*self.v)[...,None])[...,0]
        size=a*l2(h0)+b*l2(h1)
        rem=l2(g*rho)*size/np.maximum(1-t,1e-15)
        return np.where(t<1,np.maximum(0,gain-lin-rem),0),gain

def benchmark(A):
    rng=np.random.default_rng(215021)
    errors=[];worst=[];n=0
    for j,x in enumerate([0.,.46,1.]):
        k=np.array([0.,20.,810.,2000.]);d=np.array([80.,106.,160.,210.])
        design=np.c_[np.full(len(k),r0*c['mi_kg']),k*1e3,d*1e3]
        ii=[1,len(A.omega)//2,len(A.omega)-2]
        actual=mix_response(A,A.omega[ii],np.full(len(k),x),design)
        for i,idx in enumerate(ii):
            f=Slice(A,idx,x,j,r0)
            y=f.gain(np.c_[k,d])
            errors.append(max(abs(y/actual[i,:,j]-1)))
            pts=rng.uniform([180,100,.1,.1],[1790,190,180,19],(60,4))
            lo,h=f.lower(pts)
            for a in [-1,1]:
                for b in [-1,1]:
                    Y=pts[:,:2]+pts[:,2:]*[a,b]
                    gl=f.gain(Y)
                    worst.append(max(lo/gl-1))
                    n+=len(Y)
            assert np.max(abs(f.gain(pts)/h-1))<1e-10
    print('Affine operator error',max(errors),'corner tests',n,'largest lower/actual minus one',max(worst),flush=True)
    assert max(errors)<1e-8 and max(worst)<1e-10
    return [max(errors),n,max(worst)]

def cover(anchors,limit):
    boxes=np.array([[1000.,145.,1000.,65.]])
    size=2000*130
    minimum=np.inf;area=0.;n=0;leaves=0;tested=0;interior=None
    for depth in range(62):
        assert len(boxes)<1000000
        n+=len(boxes)
        done=np.zeros(len(boxes),dtype=bool)
        maxg=np.zeros(len(boxes));maxL=np.zeros_like(maxg)
        for f in anchors:
            ix=np.where(~done)[0]
            if not len(ix):break
            tested+=len(ix)
            for j in range(0,len(ix),600):
                q=ix[j:j+600]
                lo,g=f.lower(boxes[q])
                maxg[q]=np.maximum(maxg[q],g)
                maxL[q]=np.maximum(maxL[q],lo)
                done[q]=maxL[q]>=limit
        if np.any(done):
            area+=np.sum(4*boxes[done,2]*boxes[done,3]);leaves+=done.sum()
            minimum=min(minimum,maxL[done].min())
        if done.all():
            assert abs(area/size-1)<1e-10
            return True,None,[minimum,area,leaves,depth,n,tested]
        if np.any(maxg<limit):
            return False,boxes[maxg.argmin(),:2],[0,area,leaves,depth,n,tested]
        X=boxes[~done]
        idx=np.zeros_like(X)
        du=X[:,2]>7.*X[:,3]
        idx[du,0]=X[du,2]*.5;idx[~du,1]=X[~du,3]*.5
        X[:,2:]-=idx[:,:2]
        boxes=np.vstack([X-idx,X+idx])
    raise RuntimeError('Enclosure depth reached')
def assess(A,X,r,xy):
    cnd=np.tile([c['mi_kg']*r,xy[0]*1e3,xy[1]*1e3],(len(X),1))
    peaks=[]
    for om,v in A.items():
        g=mix_response(v,v.omega,X,cnd)

        for i,x in enumerate(X):
            p=g[:,i]
            for j in range(3):
                k=p[:,j].argmax()
                peaks.append((p[k,j],om,k,x,j))
    return sorted(peaks,reverse=True)
def bound(A,xs,r,xy,observed=None,trial=False):
    start=time.perf_counter()
    points=assess(A,xs,r,xy)
    target=points[0][0]
    if observed is not None:assert abs(target/observed-1)<1e-9


    first=target
    current=xy.copy()
    anchors=[];seen=set();attempts=[];ids=[]
    def add(items,cut):
        for g,om,i,x,j in items:
            if g>=cut and (om,i,x,j) not in seen:
                f=Slice(A[om],i,x,j,r)
                seen.add((om,i,x,j))
                anchors.append(f)
                ids.append([om,i,A[om].omega[i],x,j+1,g])
    add(points,.985*target)
    for tol in ([.001,.005,.02]if trial else [.0001,.00025,.0005,.0009,.001,.002,.005]):
        for rerun in range(28):
            cutoff=target/(1+tol)
            ok,pt,details=cover(anchors,cutoff)
            z=len(anchors)
            if ok:
                attempts.append([tol,cutoff,z,*details,1,np.nan,np.nan,np.nan])
                return [first,target,*current,*details,len(anchors),len(attempts),sum(a[7]for a in attempts),time.perf_counter()-start],attempts,ids
            new=assess(A,xs,r,pt)
            val=new[0][0]
            attempts.append([tol,cutoff,z,*details,0,*pt,val])
            if val<target:target=val;current=pt
            add(new,.996*target)
            if len(anchors)==z and val>=cutoff:raise ValueError('No new anchor for an unresolved centre')
        print('Relaxing numerical cut',tol,flush=True)
    raise RuntimeError('Failed to close design rectangles')
def read_maps(root,speeds):
    results={}
    for om in speeds:
        with np.load(root/(name(om)+'.npz'))as v:results[om]=Cached(v)
    return results
def job(home,dest,trial=False):
    root,logs=storage(home)
    inputdir=logs/'pilot' if trial else root
    speeds=[1.27] if trial else stable
    A=read_maps(inputdir,speeds)
    z=benchmark(A[1.27])
    u=pd.concat([pd.read_csv(inputdir/(name(om)+'.csv'),dtype=str).astype(float) for om in speeds])
    u=u[u.step<(.06 if trial else .006)]
    rows=[];trials=[];where=[];entries=[]
    tasks=[(0.,1.07)] if trial else [(v,r)for v in [0.,1.]for r in w_ratios()]+[(-1.,r0)]
    for x,r in tasks:
        shared=x<0
        v=u[(u.ratio==r)&(u.method==9)] if shared else u[(u.ratio==r)&(u.fraction==x)&(u.method<=7)]
        assert len(v)==len(speeds)*(21 if shared else 7)
        xs=np.sort(v.fraction.unique())
        g=v.groupby('method').raw_peak.max()
        pick=g.idxmin()
        pt=v[v.method==pick].iloc[0][['k_kNm','d_kNsm']].values
        rec,tlog,href=bound(A,xs,r,pt,g.min(),trial)
        rows.append([x,r,pick,*pt,*rec])
        trials.extend([[x,r,*t]for t in tlog])
        where.extend([[x,r,*t]for t in href])
        for j,peak in g.items():
            val=v[v.method==j].interpolated.max()
            entries.append([x,r,j,peak,val,rec[4],rec[1],max(0,100*(peak/rec[1]-1)),100*(peak/rec[4]-1)])
        print('Enclosed',x,r,'gain interval',rec[4],rec[1],'old gain',rec[0],'rectangles',rec[8],'anchors',rec[10],flush=True)
    write(dest,'design_bounds','fraction,ratio,method,k_kNm,d_kNsm,candidate,upper,new_k_kNm,new_d_kNsm,lower,area,leaves,depth,last_boxes,last_evals,anchors,attempts,all_boxes,seconds',rows)
    write(dest,'loss_bounds','fraction,ratio,method,raw,interpolated,best_lower,best_upper,loss_lower_pct,loss_upper_pct',entries)
    write(dest,'bound_trace','fraction,ratio,tolerance,cutoff,n_anchors,lower,area,leaves,depth,boxes,evals,finished,k_kNm,d_kNsm,witness',trials)
    write(dest,'anchor_list','fraction,ratio,Omega,grid_index,omega,mix,mode,witness_gain',where)
    write(dest,'bound_checks','matrix_error,corners,worst_residual',[z])
def w_ratios():return wide.conf['ratios']
def main(home,pilot_only=False):
    home=Path(home);root,logs=storage(home)
    out=[f+'.csv' for f in ('design_bounds','loss_bounds','bound_trace','anchor_list','bound_checks')]
    dep=lambda r,omegas:[r/(name(s)+t)for s in omegas for t in ('.csv','.npz')]
    src=[Path(__file__).resolve()]
    checkpoint(home,'cover_pilot',lambda d:job(home,d,True),dep(logs/'pilot',[1.27]),out,src)
    if not pilot_only:checkpoint(home,'cover_full',lambda d:job(home,d),dep(root,stable),out,src)
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)

