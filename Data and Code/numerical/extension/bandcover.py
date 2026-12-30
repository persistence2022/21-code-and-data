from pathlib import Path
import hashlib,sys,os,json,datetime,time,math
import numpy as np
import pandas as pd
from scipy.linalg import eigh,lu_factor,lu_solve
import wide
from ports import assemble_rotor,ports,mc,kc,beta,c
from gravity_beam import Bare
D=Path(__file__).resolve().parent
norm=np.linalg.norm
def op(a):

    u=abs(a)
    return min(norm(u),np.sqrt(u.sum(0).max()*u.sum(1).max()))


def curvature(b,div):




    src=np.loadtxt(wide.BASE/'input'/'blade5.csv',skiprows=1,delimiter=',')
    r,m,k=src[:,:3].T
    m=m*c['scale5']
    s=np.arange(div)/div
    x=np.r_[(r[:-1,None]+np.diff(r)[:,None]*s).ravel(),r[-1]]
    l=np.diff(x);n=len(l);nd=n*2
    assert b['M'].shape==(nd,nd)

    e=np.interp(x,r,k)
    A=np.empty((n,2,2))
    A[:,0,0]=(3*e[:-1]+e[1:])*l/12
    A[:,0,1]=A[:,1,0]=(e[:-1]+e[1:])*l/12
    A[:,1,1]=(e[:-1]+3*e[1:])*l/12
    P=np.linalg.inv(np.linalg.cholesky(A).transpose(0,2,1))

    cols=np.empty((n,2,2))
    cols[:,0,0]=l*l/3;cols[:,0,1]=l*l/6
    cols[:,1,0]=l/2;cols[:,1,1]=l/2
    H=cols@P
    pos=x[1:,None]-x[None,1:]
    ok=pos>=0
    T=np.zeros((n,2,n,2))
    T[:,0]=(H[None,:,0,:]+pos[...,None]*H[None,:,1,:])*ok[...,None]
    T[:,1]=H[None,:,1,:]*ok[...,None]
    T=T.reshape(nd,nd)


    M=T.T@(b['M']@T)
    S=T.T@(b['S']@T)
    G=T.T@(b['G']@T)
    Q=T.T@ports(b,1)[0]
    q=np.linalg.eigh(M)
    w=1/np.sqrt(q[0][-1]);p=q[1][:,-1]
    slope=(T[-1]@p)/(T[-2]@p)
    def sym(g):return .5*(g+g.T)
    return dict(M=sym(M),S=sym(S),G=sym(G),Q=Q,T=T,rest=w,slope=slope,
                norm_error=norm(P.transpose(0,2,1)@A@P-np.eye(2)),
                static=Q[1:,1]@Q[1:,1]+Q[0,1]**2)

class Energy:
    def __init__(self,b,om,p=4,N=6,basis=None):
        self.b=b;self.om=om;self.N=N;self.p=p
        self.orders=n=np.arange(-N,N+1);self.L=L=len(n)
        self.alpha=b['alpha']
        if basis is None:
            M=b['M'].toarray();K=b['K'].toarray()+b['S'].toarray()*om**2
            G=b['G'];P=ports(b,1)[0]
        else:
            M=basis['M'];K=np.eye(len(M))+om**2*basis['S']
            G=basis['G'];P=basis['Q']
        mu,V=eigh(M,K,driver='gvd')
        mu=mu[::-1];V=V[:,::-1]
        assert mu.min()>0

        G=V.T@(G@V)
        G=(G+G.T)*.5
        self.high_mass=mu[p]
        self.g=op(G[p:,p:])
        P=V.T@P
        self.full_P=P;self.full_G=G;self.full_mu=mu
        Q,R=np.linalg.qr(P[p:,:])
        U=np.zeros((len(mu),p+3))
        U[:p,:p]=np.eye(p);U[p:,p:]=Q
        self.U=U
        self.Qa=U.T@P
        self.mass=M0=U.T@(mu[:,None]*U)
        self.gravity=G0=U.T@G@U
        E=np.c_[mu[:,None]*U-U@M0,G@U-U@G0]

        E[:p]=0
        E[:,:p]=0
        R=np.linalg.qr(E,mode='r')
        self.Ed,self.Eg=np.hsplit(R,2)
        self.ed=op(self.Ed);self.eg=op(self.Eg)
        self.port_defect=norm(P-U@self.Qa)/norm(P)
        self.gram=norm(U.T@U-np.eye(p+3))
        self.m=p+3
        assert self.port_defect<1e-10 and self.gram<1e-10
    def estimate(self,hi):
        vhi=max(abs(hi+self.om*self.orders))
        lower=1-vhi**2*self.high_mass-self.g
        zero=(vhi**2+(self.alpha)**2)**.5*vhi*self.ed+self.eg
        return lower,zero
class Sector:
    def __init__(self,y,fraction,ratio,k,d,sector):
        self.omega=y.om;self.y=y
        n=y.orders;L=y.L;m=y.m;sz=m+1
        self.n=n;self.v0=y.om*n;self.center=y.N
        ix=np.where((n+[0,1,-1][sector])%3==0)[0]
        N=self.dim=sz*L+len(ix)
        mi=ratio*c['mi_kg']
        t,cc,h=y.Qa.T
        a=fraction*cc+(1-fraction)*beta*t
        ac=np.r_[a,-1/np.sqrt(kc)]
        M=np.zeros((sz,sz));M[:m,:m]=y.mass+2*mc*np.outer(a,a)
        M[m,m]=(2*mc+mi)/kc;M[m,:m]=M[:m,m]=mc*a/np.sqrt(kc)
        K=kc*np.outer(ac,ac)
        K[:m,:m]+=np.eye(m);K[m,m]+=1000*k/kc
        B=np.zeros((sz,sz));B[:m,:m]=y.alpha*y.mass;B[m,m]=1000*d/kc
        M0=np.zeros((N,N));K0=M0.copy();C0=M0.copy()
        U0=np.repeat(y.om*n,sz)
        U0=np.r_[U0,y.om*n[ix]]
        V=np.broadcast_to(U0,(N,N)).copy()
        r=np.zeros((N,L))
        for j in range(L):
            z=slice(sz*j,sz*j+sz);r[sz*j:sz*j+m,j]=t
            M0[z,z]=M;C0[z,z]=B;K0[z,z]=K
            if j:
                e=slice(sz*j-sz,sz*j-1)
                q=slice(sz*j,sz*j+m)
                K0[e,q]=K0[q,e]=-.5*y.gravity
        for j,i in enumerate(ix):
            w=sz*L+j
            M0[w,w]=c['M_T_kg']/c['K_T_N_m']
            C0[w,w]=c['C_T_N_s_m']/c['K_T_N_m']
            K0[w,w]=1
            for g in (i-1,i+1):
                if 0<=g<L:
                    z=slice(sz*g,sz*g+m)
                    M0[w,z]=M0[z,w]=np.sqrt(.75/c['K_T_N_m'])*h
                    V[w,z]=V[z,w]=y.om*n[i]
        self.A0=K0+1j*C0*V-M0*V**2
        self.A1=1j*C0-2*M0*V
        self.A2=-M0
        self.R=r
        self.proj=op(r)
        assert norm(self.A0-self.A0.T)<1e-9
    def coefficient(self,w):
        A=self.A0+w*(self.A1+w*self.A2)
        return A,self.A1+(2*w)*self.A2,self.A2
    def err(self,x,w,order=0):

        y=self.y;m=y.m;L=y.L
        q=x[:(m+1)*L].reshape(L,m+1,-1)[:,:m,:]
        v=w+self.v0
        z=[-v**2+1j*y.alpha*v,-2*v+1j*y.alpha,-np.ones(len(v))][order]
        z0=(y.Ed@q)*z[:,None,None]
        if order==0:
            g=-.5*(y.Eg@q)
            z0[1:]+=g[:-1];z0[:-1]+=g[1:]
        return z0

from functools import lru_cache
@lru_cache(None)
def bernstein(n):


    a=np.array([[math.comb(i,j)/math.comb(n,j)for j in range(n+1)]for i in range(n+1)])
    return np.r_[a,a[1:]*(-1.)**np.arange(n+1)]
def interval(s,w,h,deg=7):
    K,K1,K2=s.coefficient(w)
    M=np.linalg.inv(K)
    X0=M@s.R
    t=s.center
    y0=s.R.T@X0[:,t]
    observed=norm(y0)*1e6
    F=h*(M@K1);G=h*h*(M@K2)
    gamma=op(F)+op(G)
    if gamma>=.95:
        return False,[observed,np.inf,np.inf,np.inf,np.inf,gamma,np.nan,0.]

    X=[X0,-F@X0]
    for i in range(2,deg+1):X.append(-F@X[-1]-G@X[-2])
    e1=F@X[-1]+G@X[-2];e2=G@X[-1]
    tail=(norm(e1)+norm(e2))/(1-gamma)
    tail1=(norm(e1[:,t])+norm(e2[:,t]))/(1-gamma)
    Y=np.stack([s.R.T@z[:,t] for z in X])
    ub=np.max(norm(bernstein(deg)@Y,axis=-1))*1e6
    ta=s.proj*tail1*1e6


    margin,e=s.y.estimate(w+h)
    d=margin-e*e*op(M)/(1-gamma)
    if d<=0:
        return False,[observed,np.inf,ub,ta,np.inf,gamma,d,0.]


    a=tail*e;b=tail1*e
    for j,z in enumerate(X):
        r=s.err(z,w)
        a+=norm(r);b+=norm(r[:,:,t])
        for k in [1,2]:
            r=s.err(z,w,k)
            a+=h**k*norm(r);b+=h**k*norm(r[:,:,t])
    se=a*b/d*1e6
    r=s.err(X0,w)
    re=norm(r)*norm(r[:,:,t])/(margin-e*e*op(M))*1e6
    return True,[observed,ub+ta+se,ub,ta,se,gamma,d,re]
def envelope(s,initial=16,prec=3e-6,known=0.,deg=7):

    stack=[(5+i*4/initial,5+(i+1)*4/initial,0)for i in range(initial)]
    passed=[]
    cases=0;best=known;freq=np.nan;witness=0.
    while stack:
        a,b,j=stack.pop()
        w=(a+b)*.5;h=(b-a)*.5
        good,q=interval(s,w,h,deg)
        cases+=1
        if good:
            if q[0]-q[-1]>witness:
                witness=q[0]-q[-1];freq=w
                best=max(best,witness)
            if q[1]<=best*(1+prec):
                passed.append([a,b,j,*q])
                continue
        if j>=25:raise RuntimeError((a,b,j,q,best))
        stack.extend([(a,w,j+1),(w,b,j+1)])
    steps=np.array(sorted(passed))
    assert steps[0,0]==5. and steps[-1,1]==9. and np.all(steps[1:,0]==steps[:-1,1])
    peak=steps[:,4].max()
    assert peak>=witness and peak<=best*(1+prec)*(1+1e-12)
    return steps,cases,witness,peak,freq

import enclose_beam as old
def complete(y,w):


    cache=os.environ.get('P21_OPEN_OPERATORS')
    if not cache:return _direct(y,w)
    from operator_store import reuse
    return reuse(Path(cache),y,w,beta,_direct)
def _direct(y,w):


    P=y.full_P.copy()
    P[:,1]*=y.b['rest_slope']/beta
    m=len(y.full_mu);n=y.L
    F=-.5*y.full_G
    rhs=np.zeros((n,m,3*n),dtype=complex)
    v=w+y.om*y.orders
    a=1-(v**2-1j*y.alpha*v)[:,None]*y.full_mu[None,:]
    store=[]
    for j in range(n):
        L=np.diag(a[j])
        rhs[j,:,j*3:j*3+3]=P
        b=rhs[j]
        if j:
            L-=F@store[-1][:,:m]
            b=b-F@store[-1][:,m:]
        z=lu_solve(lu_factor(L,check_finite=False),np.column_stack([F,b]),check_finite=False)
        store.append(z)
    out=np.empty_like(rhs)
    for j in reversed(range(n)):
        out[j]=store[j][:,m:]
        if j<n-1:out[j]-=store[j][:,:m]@out[j+1]
    res=a[...,None]*out-rhs
    pp=F@out
    res[1:]+=pp[:-1];res[:-1]+=pp[1:]
    per=norm(res,axis=(0,1))/norm(rhs,axis=(0,1))
    B=(P.T@out).reshape(3*n,3*n)
    defect=norm(B-B.T)/norm(B)
    assert max(per)<1e-10 and defect<1e-10
    return (B+B.T)*.5,max(per),defect
def exact_slice(y,w,x,j,r):
    B,err,df=complete(y,w)
    mapping=old.Cached(dict(om=y.om,N=y.N,U=B[None],omega=np.array([w]),slope=y.b['rest_slope']))
    return old.Slice(mapping,0,x,j,r),err,df
def read(path):return pd.read_csv(path,dtype=str).astype(float)
def pilot(root,dest):
    rows=[];bands=[]
    for div,N in [(2,3),(8,6)]:
        b=assemble_rotor(div);basis=curvature(b,div)
        om=1.27
        ys=[Energy(b,om,p,N,basis) for p in [3,4,7]]
        assert basis['norm_error']<1e-10
        bare=Bare(b,om,N)
        for x,j,r,k,d,w in [(0,0,1.,0.,146.,6.85),(1,2,1.07,1010.,101.7,7.45),(.5,1,1.14,1999.,208.,5.75)]:
            t=time.perf_counter()
            exact,err,defect=exact_slice(ys[1],w,x,j,r)
            val=exact.gain(np.array([[k,d]]))[0]
            total=time.perf_counter()-t
            A=old.Cached(dict(om=om,N=N,U=bare.compliance(w)[None],omega=np.array([w]),slope=b['rest_slope']))
            signed=old.Slice(A,0,x,j,r).gain(np.array([[k,d]]))[0]
            for y in ys:
                s=Sector(y,x,r,k,d,j)
                ok,q=interval(s,w,0)
                assert ok
                actual=abs(q[0]-val)
                assert actual<=q[-1]+val*1e-10 and abs(signed/val-1)<.00005
                rows.append([div,N,x,j+1,r,w,y.p,signed,val,q[0],q[-1],actual,abs(signed/val-1),err,defect,y.gram,y.port_defect,basis['norm_error'],basis['rest'],basis['slope'],total])
            if x==1:
                for y in ys[:2]:
                    s=Sector(y,x,r,k,d,j)
                    cover,cases,lower,upper,freq=envelope(s)

                    hi=Sector(ys[-1],x,r,k,d,j)
                    band_test=[]
                    for low,up,_,_,box_limit,*res in cover[::5]:
                        for t0 in np.linspace(low,up,5):
                            ok,p=interval(hi,t0,0)
                            assert ok
                            band_test.append(p[1]/box_limit-1)
                    assert max(band_test)<1e-9
                    bands.append([div,N,y.p,lower,upper,freq,len(cover),cases,max(band_test)])
            print('Frequency pilot',div,x,'full',val,'direct',signed,'duration',total,flush=True)
    a=pd.DataFrame(rows,columns='div N fraction mode ratio w retained nodal complete projected remainder error relative_check residual symmetry orthogonality port basis rest slope seconds'.split())
    b=pd.DataFrame(bands,columns='div N retained lower upper peak_at intervals trials ceiling_error'.split())
    for _,z in b.groupby('div'):assert z.lower.max()<=z.upper.min()
    save(a,dest/'band_test.csv');save(b,dest/'pilot_cover.csv')
    print(b.to_string(index=False),flush=True)

def save(data,path):
    data.to_csv(path,index=False,float_format='%.17g',lineterminator='\n')

def design(root):
    d=root/'results'/'enclosure'
    z=read(d/'design_bounds.csv')
    u=read(d/'periodic_075.csv')
    u=u[(u.step<.006)&(u.fraction.isin([0,1]))&(u.method<=7)]
    selected=list(u[['fraction','ratio','method','k_kNm','d_kNsm']].itertuples(index=False,name=None))
    assert len(selected)==56
    for row in z.itertuples():
        if row.fraction>=0:
            selected.append((row.fraction,row.ratio,0,row.new_k_kNm,row.new_d_kNsm))
        else:
            for f in np.linspace(0,1,21):
                selected.extend([(f,row.ratio,9,row.k_kNm,row.d_kNsm),(f,row.ratio,10,row.new_k_kNm,row.new_d_kNsm)])
    assert len(selected)==106
    return selected
def energy():
    b=assemble_rotor(8)
    return b,curvature(b,8)
def response(root,dest,om,label):
    settings=design(root)
    b,Q=energy()
    y=Energy(b,om,4,6,Q)
    records=[];details=[];memo={}
    for i,(x,r,m,k,d) in enumerate(settings):
        key=(x,r,k,d)
        for j in range(3):
            sig=(*key,j)
            if sig in memo:
                idx,steps,cases,lo,hi,freq=memo[sig]
            else:
                s=Sector(y,x,r,k,d,j)
                steps,cases,lo,hi,freq=envelope(s)
                idx=1+len(memo)
                memo[sig]=(idx,steps,cases,lo,hi,freq)
                details.append(np.c_[np.full(len(steps),idx),steps])
            a=steps[steps[:,4].argmax()]
            records.append([x,r,m,k,d,om,j+1,idx,cases,len(steps),steps[:,2].max(),lo,hi,freq,
                            (hi/lo-1),a[0],a[1],a[5],a[6],a[7],a[8],a[9]])
        if (i+1)%10==0:print('Frequency',label,i+1,'of',len(settings),flush=True)
    names='fraction ratio method k_kNm d_kNsm Omega mode ref trials intervals depth response_lower response_upper lower_at width critical_left critical_right polynomial tail complement amplification margin'.split()
    tbl=pd.DataFrame(records,columns=names)
    assert max(tbl.width)<=3.01e-6 and min(tbl.margin)>0
    save(tbl,dest/(label+'.csv'))
    tbl=pd.DataFrame(np.vstack(details),columns='ref left right depth centre upper polynomial tail complement amplification margin centre_error'.split())
    save(tbl,dest/(label+'_cover.csv'))
def rectangle(root,dest):
    base=root/'results'/'enclosure'
    u=read(base/'anchor_list.csv')
    v=read(base/'design_bounds.csv')
    b,Q=energy()
    ys={a:Energy(b,a,4,6,Q)for a in sorted(set(u.Omega))}
    corners={};info=[];bounds=[];log=[]
    for row in v.itertuples():
        pts=u[(u.fraction==row.fraction)&(u.ratio==row.ratio)]
        refs=[]
        for a in pts.itertuples():
            tag=(a.Omega,a.omega)
            if tag not in corners:
                B,err,df=complete(ys[a.Omega],a.omega)
                mapping=old.Cached(dict(om=a.Omega,N=6,U=B[None],omega=np.array([a.omega]),slope=b['rest_slope']))
                corners[tag]=(mapping,err,df)
            ref,err,df=corners[tag]
            sl=old.Slice(ref,0,a.mix,int(a.mode-1),a.ratio)
            refs.append(sl)
            sample=sl.gain(np.array([[row.new_k_kNm,row.new_d_kNsm]]))[0]
            f=Sector(ys[a.Omega],a.mix,a.ratio,row.new_k_kNm,row.new_d_kNsm,int(a.mode-1))
            ok,q=interval(f,a.omega,0)
            assert ok and abs(sample-q[0])<=q[-1]+1e-10*sample
            info.append([a.fraction,a.ratio,a.Omega,a.omega,a.mix,a.mode,err,df,sample,q[0],q[-1],abs(sample-q[0])])
        def advance(cut):
            ok,pt,t=old.cover(refs,cut)
            log.append([row.fraction,row.ratio,cut,int(ok),*t])
            if ok:return t,None
            return t,max(s.gain(pt[None])[0]for s in refs)
        high=max(s.gain(np.array([[row.new_k_kNm,row.new_d_kNsm]]))[0]for s in refs)
        for eps in [2e-6,5e-6,1e-5,3e-5,1e-4,2e-4]:
            details,trial=advance(row.lower*(1-eps))
            if trial is None:break
        assert trial is None
        low=details[0]
        assert low<=high

        for i in range(18):
            if high/low-1<3e-6:break
            answer,value=advance(.5*(low+high))
            if value is None:
                details=answer;low=details[0]
            else:high=value
        assert high>=low and abs(details[1]-260000)<1e-7
        bounds.append([row.fraction,row.ratio,len(refs),*details,high,row.lower,100*(low/row.lower-1)])
        print('Continuous design lower check',row.fraction,row.ratio,low,high,flush=True)
    save(pd.DataFrame(bounds,columns='fraction ratio anchors lower area leaves depth boxes evals sampled_upper initial_lower change_pct'.split()),dest/'lower.csv')
    save(pd.DataFrame(info,columns='fraction ratio Omega omega mix mode residual symmetry complete projected bound error'.split()),dest/'anchor_residual.csv')
    save(pd.DataFrame(log,columns='fraction ratio cutoff covered lower area leaves depth boxes evals'.split()),dest/'rectangles.csv')

def speedname(om):return 'omega_%03d'%round(100*om)
speeds=(.75,1.,1.27)
def block(root,label):
    root=Path(root)
    parts=root/'results'/'frequency';logs=root/'logs'/'frequency'
    dest=logs/'pilot' if label=='pilot' else parts
    for d in [parts,logs,dest]:d.mkdir(parents=True,exist_ok=True)
    setup=root/'results'/'enclosure'
    files=[D/f for f in ('bandcover.py','enclose_beam.py','peak_grid.py','refine.py')]
    if label=='pilot':
        names=['band_test','pilot_cover']
    elif label=='lower':
        names=['lower','anchor_residual','rectangles']
        files+=[setup/'anchor_list.csv',setup/'design_bounds.csv']
    else:
        names=[label,label+'_cover']
        files+=[setup/'periodic_075.csv',setup/'design_bounds.csv']
    key=wide.key(files)
    key=hashlib.sha256((key+pd.__version__).encode('utf8')).hexdigest()
    done=logs/(label+'.json')
    if done.exists():
        v=json.loads(done.read_text(encoding='utf8'))
        if v['fingerprint']==key and all((dest/k).exists()and wide.digest(dest/k)==sha for k,sha in v['outputs'].items()):
            print('Verified frequency',label,flush=True);return
    t0=time.perf_counter()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    if label=='pilot':pilot(root,dest)
    elif label=='lower':rectangle(root,dest)
    else:response(root,dest,next(m for m in speeds if label==speedname(m)),label)
    outputs={n+'.csv':wide.digest(dest/(n+'.csv')) for n in names}
    s=dict(fingerprint=key,started=start,seconds=time.perf_counter()-t0,outputs=outputs)
    tmp=done.with_suffix('.pending')
    tmp.write_text(json.dumps(s,indent=2)+'\n',encoding='utf8')
    os.replace(tmp,done)
    print('Saved frequency',label,round(s['seconds'],2),flush=True)

def main(home,trial=False):
    from concurrent.futures import ProcessPoolExecutor
    home=Path(home)
    block(home,'pilot')
    if trial:return
    tasks=['lower']+[speedname(t)for t in speeds]
    n=max(1,min(4,int(os.getenv('BLADE_WORKERS','4'))))
    if n==1 or all((home/'logs'/'frequency'/(k+'.json')).exists()for k in tasks):
        for k in tasks:block(home,k)
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            jobs=[pool.submit(block,home,k) for k in tasks]
            for job in jobs:job.result()
if __name__=='__main__':
    main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)
