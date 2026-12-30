import os,sys,hashlib,json,datetime,time,math
from pathlib import Path
import numpy as np
import pandas as pd
from functools import lru_cache
import wide
import bandcover as bc
from bandcover import norm,op,Sector,Energy
class Surface:
    def __init__(self,y,r,k,d,mode):

        self.y=y
        def coeff(z):return np.stack([z.A0,z.A1,z.A2])
        self.s=Sector(y,0.,r,k,d,mode)
        g=coeff(self.s)
        r1=coeff(Sector(y,1.,r,k,d,mode))
        mid=coeff(Sector(y,.5,r,k,d,mode))
        c2=2*(g+r1-2*mid)
        self.C=np.stack([g,r1-g-c2,c2],axis=0)

        assert norm(self.C[1:,1].imag)<1e-12
        self.C[1:,1]=self.C[1:,1].real
        self.R=self.s.R;self.t=y.N
    def centred(self,w,x,h,j):
        C=self.C
        B=C[0]+x*(C[1]+x*C[2])
        D=C[1]+(2*x)*C[2]
        H=C[2]
        A=B[0]+w*(B[1]+w*B[2])
        blocks={(1,0):h*(B[1]+2*w*B[2]),(2,0):(h*h)*B[2],
                (0,1):j*(D[0]+w*(D[1]+w*D[2])),(0,2):(j*j)*(H[0]+w*(H[1]+w*H[2])),
                (1,1):(h*j)*(D[1]+(2*w)*D[2]),(1,2):(h*j*j)*(H[1]+(2*w)*H[2]),
                (2,1):(h*h*j)*D[2],(2,2):(h*h*j*j)*H[2]}
        return A,blocks
@lru_cache(None)
def controls(deg):
    ix=[(j,i-j)for i in range(deg+1)for j in range(i+1)]
    b=bc.bernstein(deg)
    K=np.stack([np.outer(b[:,i],b[:,j]).ravel() for i,j in ix],axis=1)
    return ix,K
def bound(S,w,x,h,j,limit,degree=3):
    A,B=S.centred(w,x,h,j)
    M=np.linalg.inv(A)

    F={k:M@g for k,g in B.items()}
    size={k:norm(z)for k,z in F.items()}
    dw=sum(t for k,t in size.items()if k[0]);dx=sum(t for k,t in size.items()if k[1])
    split=0 if dw>=dx else 1
    gamma=sum(size.values())
    if gamma>=.95:return split,None
    X=M@S.R;v=X[:,S.t]
    gain=norm(S.R.T@v)*1e6
    margin,e=S.y.estimate(w+h)
    m=margin-e*e*norm(M)/(1-gamma)
    if m<=0:return split,None
    e0=S.s.err(X,w)
    e1=(h*(2*max(abs(w+S.s.v0))+S.y.alpha)+h*h)*S.y.ed
    dX=e1+e*gamma/(1-gamma)
    er=(norm(e0)+dX*norm(X))*(norm(e0[:,:,S.t])+dX*norm(v))/m*1e6

    diff=sum(norm(f@v)for f in F.values())/(1-gamma)
    a0=S.s.proj*diff*1e6
    if gain+a0+er<=limit:
        return split,[gain,gain+a0+er,gain,a0,er,gamma,m,0]
    ix,K=controls(degree)

    res={(0,0):-v}
    Y=[]
    for i,l in ix:
        g=-res.pop((i,l),np.zeros_like(v))
        Y.append(S.R.T@g)
        for (p,q),f in F.items():
            pair=(p+i,q+l)
            r=f@g
            if pair in res:res[pair]+=r
            else:res[pair]=r
    tail=S.s.proj*sum(norm(z)for z in res.values())/(1-gamma)*1e6
    poly=max(norm(K@np.stack(Y),axis=-1))*1e6
    return split,[gain,poly+tail+er,poly,tail,er,gamma,m,degree]
def cover(S,limit,box=(5.,9.,0.,1.),degree=3,budget=200000,verbose=False):
    stack=[(*box,0)]
    cases=0;rows=[];t0=time.perf_counter()
    while stack:
        a,b,c,d,k=stack.pop()
        w=(a+b)/2;x=(c+d)/2
        split,info=bound(S,w,x,(b-a)/2,(d-c)/2,limit,degree)
        cases+=1
        if verbose and cases%5000==0:print('Cells',cases,len(stack),a,c,round(time.perf_counter()-t0),flush=True)
        if info and info[1]<=limit:
            rows.append([a,b,c,d,k,*info]);continue
        if k>=54 or cases>=budget:
            raise RuntimeError(('Joint subdivision unresolved',cases,a,b,c,d,info))
        if not split:stack.extend([(a,w,c,d,k+1),(w,b,c,d,k+1)])
        else:stack.extend([(a,b,c,x,k+1),(a,b,x,d,k+1)])
    z=np.asarray(rows)
    area=np.sum((z[:,1]-z[:,0])*(z[:,3]-z[:,2]))
    assert abs(area-(box[1]-box[0])*(box[3]-box[2]))<1e-12
    return z,cases

def select(root,method):
    settings=bc.read(root/'results'/'enclosure'/'design_bounds.csv')
    a=settings.loc[settings.fraction<0].iloc[0]
    z=pd.concat([bc.read(root/'results'/'frequency'/(bc.speedname(w)+'.csv'))for w in bc.speeds])
    peak=z.loc[z.method==method,'response_upper'].max()
    return (a.ratio,*( (a.k_kNm,a.d_kNsm)if method==9 else (a.new_k_kNm,a.new_d_kNsm)),peak)
def trial(root,dest):
    b=bc.assemble_rotor(2)
    cur=bc.curvature(b,2)
    y=Energy(b,1.27,4,3,cur);fine=Energy(b,1.27,7,3,cur)
    r,k,d,limit=select(root,9)
    s=Surface(y,r,k,d,2)
    checks=[]
    for v,x,h,l in [(6.6,.5,.08,.05),(7.2,.9,.01,.1),(8.6,.3,.03,.03)]:
        A,B=s.centred(v,x,h,l)
        for a,j in [(-1.,-1.),(.1,.5),(.95,-.33),(1.,1.)]:
            ref=Sector(y,x+j*l,r,k,d,2).coefficient(v+a*h)[0]
            update=A+sum(U*a**p*j**q for (p,q),U in B.items())
            checks.append(norm(update-ref)/norm(ref))
    assert max(checks)<1e-12
    f,n=cover(s,limit*1.03,degree=3)
    samples=[];rng=np.random.default_rng(215021)
    for a,b,c,e,_,_,top,*_ in f[::4]:
        for t0,t1 in [(a,c),(b,e),(rng.uniform(a,b),rng.uniform(c,e))]:
            ok,g=bc.interval(Sector(fine,t1,r,k,d,2),t0,0.)
            assert ok and g[1]<=top*(1+1e-9)
            samples.append(g[1]/top-1)
    print('Joint check',n,'cells',len(samples),'samples',max(checks),max(samples),flush=True)
    bc.save(pd.DataFrame([[max(checks),len(checks),n,len(samples),max(samples)]],columns='pencil nt trials ns excess'.split()),dest/'trial.csv')
bracket=(.7629,.7631)
def minimum(s,w):

    a,b=bracket;sz=(b-a)/8
    values=[]
    for i in range(8):
        g=s.s;ctr=a+sz*(i+.5)
        A,F=s.centred(w,ctr,0.,sz/2)
        M=np.linalg.inv(A)
        X=M@s.R;v=X[:,s.t];val=norm(s.R.T@v)*1e6
        terms=[M@F[k] for k in [(0,1),(0,2)]]
        q=sum(norm(f) for f in terms)
        assert q<1
        margin,e=s.y.estimate(w)
        den=margin-e**2*norm(M)/(1-q)
        assert den>0

        error=1e6*(g.proj*sum(norm(f@v)for f in terms)/(1-q)+
                   e**2*norm(X)*norm(v)/(den*(1-q)**2))
        values.append(val-error)
    return min(values)
def run_speed(root,dest,om,tag):
    b,cur=bc.energy();y=Energy(b,om,4,6,cur)
    rows=[];cases=[];cross=[]
    for method in [9,10]:
        r,k,d,limit=select(root,method)
        for mode in range(3):
            s=Surface(y,r,k,d,mode)
            cap=limit*1.00002
            z,n=cover(s,cap,degree=3)
            high=z[:,6].max()
            details=z[z[:,6].argmax()]
            area=np.sum((z[:,1]-z[:,0])*(z[:,3]-z[:,2]))
            assert area==4. and high<=cap
            rows.append([method,r,k,d,om,mode+1,len(z),n,area,z[:,4].max(),cap,high,*details[:4]])
            cases.append(np.c_[np.tile([method,om,mode+1],(len(z),1)),z])
            if method==9:
                candidate=(om,mode) in [(.75,0),(1.27,2)]
                if candidate:
                    out=[]
                    for t in bracket:
                        c0=Sector(y,t,r,k,d,mode)
                        g,it,lo,hi,f=bc.envelope(c0,prec=1e-6)
                        out.append([lo,hi,f])
                    lower=minimum(s,out[0][2])
                    cross.append([om,mode+1,*bracket,lower,np.nan,*out[0],*out[1],0])
                else:
                    t,qt=cover(s,149.9,box=(5.,9.,*bracket))
                    cross.append([om,mode+1,*bracket,np.nan,t[:,6].max(),*[np.nan]*6,qt])
            print('Joint coverage',method,om,mode+1,n,high,flush=True)
    bc.save(pd.DataFrame(rows,columns='method ratio k_kNm d_kNsm Omega mode intervals evaluations area depth limit upper left right x0 x1'.split()),dest/(tag+'.csv'))
    bc.save(pd.DataFrame(np.vstack(cases),columns='method Omega mode left right x0 x1 depth centre upper polynomial tail complement amplification margin degree'.split()),dest/(tag+'_cells.csv'))
    bc.save(pd.DataFrame(cross,columns='Omega mode x0 x1 uniform_min uniform_max lo0 hi0 omega0 lo1 hi1 omega1 trials'.split()),dest/(tag+'_cross.csv'))

def name(om):return 'joint_%03d'%round(om*100)
def block(home,om):
    label='pilot' if om==0 else name(om)
    logs=home/'logs'/'joint'
    dest=logs/'pilot' if om==0 else home/'results'/'joint'
    for d in [logs,dest]:d.mkdir(parents=True,exist_ok=True)
    files=[Path(__file__).resolve(),Path(bc.__file__).resolve(),home/'results'/'enclosure'/'design_bounds.csv']
    files.extend(home/'results'/'frequency'/(bc.speedname(x)+'.csv')for x in bc.speeds)
    key=hashlib.sha256((wide.key(files)+pd.__version__).encode()).hexdigest()
    done=logs/(label+'.json')
    if done.exists():
        v=json.loads(done.read_text(encoding='utf8'))
        if v['fingerprint']==key and all((dest/k).exists()and wide.digest(dest/k)==sha for k,sha in v['outputs'].items()):
            print('Verified joint',label,flush=True);return
    t0=time.perf_counter()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    if om==0:
        trial(home,dest)
        names=['trial']
    else:
        run_speed(home,dest,om,label)
        names=[label,label+'_cells',label+'_cross']
    rec=dict(fingerprint=key,started=start,seconds=time.perf_counter()-t0,outputs={n+'.csv':wide.digest(dest/(n+'.csv')) for n in names})
    tmp=done.with_suffix('.pending');tmp.write_text(json.dumps(rec,indent=2)+'\n',encoding='utf8')
    os.replace(tmp,done)
    print('Saved joint',label,round(rec['seconds'],2),flush=True)
def main(home,pilot=False):
    from concurrent.futures import ProcessPoolExecutor
    home=Path(home)
    block(home,0.)
    if pilot:return
    tasks=bc.speeds
    n=max(1,min(3,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or all((home/'logs'/'joint'/(name(om)+'.json')).exists()for om in tasks):
        for om in tasks:block(home,om)
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            jobs=[pool.submit(block,home,om)for om in tasks]
            for job in jobs:job.result()
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)

