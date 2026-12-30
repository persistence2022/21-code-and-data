import os,sys,time,datetime,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import eigh
import compatibility as ct
from compatibility import bc,wide,sr,D
from ports import beta
def trans(a):return a.swapaxes(-1,-2)
def size(a):return np.linalg.norm(a,axis=(-2,-1))
def op(a):return np.linalg.svd(a,compute_uv=False)[...,0]
def form(x):return np.linalg.norm(x,axis=-1)
def blocks(A):

    n,m,a,b=A.shape
    B=np.zeros((n,m*a,m*b),dtype=A.dtype)
    for j in range(m):B[:,j*a:(j+1)*a,j*b:(j+1)*b]=A[:,j]
    return B
def diag(v):return np.eye(v.shape[-1])*v[...,None]
def feedback(F,B):
    X=np.linalg.inv(np.eye(B.shape[-1])+F@B)
    return X@F,X
def normalized_root(C):


    b=np.sqrt(C.diagonal())
    w,U=eigh(C/np.outer(b,b))
    assert min(w)>-1e-11
    H=(U*np.sqrt(np.maximum(w,0)))*b[:,None]
    assert np.max(abs(C-H@H.T)/np.outer(b,b))<1.e-11
    return H
def empty(m,r):
    return np.zeros((m,r,r),complex)
def inputs(f,p,w,j,lb):

    v=w[:,None] if j==0 else np.c_[w,w+2*j*f.om]
    z=v*v-1j*f.alpha*v
    count=len(w);q=v.shape[1];r=3*q
    tower=empty(count,r)
    if j:
        tower[:,2::3,2::3]=-sr.rfac(p,w+j*f.om)[:,None,None]
    full={}
    for m in (1,2,7,9,11):
        f.model=m
        full[m]=blocks(f.freq(v,0).reshape(count,q,3,3))
    bound=[]
    for m,c,V in [(7,0.,f.V),(9,f.lam,f.H)]:
        assert np.all(lb>z.real)
        U=normalized_root(V)
        W=blocks((abs(z-c)/np.sqrt(lb-z.real))[...,None,None]*U)
        bound.append((full[m],W))
    return v,tower,full,bound
def certify(F,B,W):


    G,X=feedback(F,B)
    tip=G[:,::3,0]
    Z=X@W
    rho=op(trans(W)@B@Z)
    num=op(Z[:,::3,:])*form(Z[:,0,:])
    er=np.divide(num,1-rho,out=np.full_like(rho,np.inf),where=rho<1)
    return tip,er,rho

def algebra(f,p,w,v,full,tw,dev,j,complete):

    tau=diag(dev*beta**2)
    I=np.eye(v.shape[-1])
    T0=feedback(full[1],tw)[0][:,::3,::3]
    T=feedback(full[11],tw)[0][:,::3,::3]
    T1=feedback(T0,tau)[0]
    Tf=feedback(T,tau)[0]
    Tc=T0-T0@tau@np.linalg.solve(I+T@tau,T0)
    TR=feedback(T0+f.R[0,0]*I,tau)[0]
    static=feedback(full[2],tw+blocks(dev[...,None,None]*np.diag([0.,1.,0.])))[0][:,::3,::3]
    exact=complete[:,::3,::3]
    W=T0@tau@(TR-T1)@tau@T0
    err=Tf-T1
    comp=size(Tf-exact)/size(exact)
    sc=size(Tc-T1-T0@tau@err@tau@T0)/size(exact)
    ss=size(static-T1-W)/size(exact)

    x=err[:,:,0];y=W[:,:,0]
    delta=form((static-exact)[:,:,0])**2-form(x)**2
    predicted=form(y)**2-2*np.sum((x.conj()*y).real,axis=1)
    identity=abs(delta-predicted)/(size(exact)**2)
    if j==0:
        pred=1-(tau[:,0,0]*T0[:,0,0])**2
        diff=abs((Tc[:,0,0]-Tf[:,0,0])-pred*(T1[:,0,0]-Tf[:,0,0]))/size(exact)
        amp=abs(pred)
    else:
        diff=np.zeros_like(ss)
        amp=form((Tc-Tf)[:,:,0])/form(x)
    error=max(np.max(i)for i in [comp,sc,ss,identity,diff])
    return error,amp,form((static-exact)[:,:,0])/form(x),form(x),form((static-exact)[:,:,0])
def smoke():


    rng=np.random.default_rng(215021)
    for n in (3,6):
        for v in (0.,1.):
            Q=rng.normal(size=(18,n,n))+1j*rng.normal(size=(18,n,n))
            F=Q+trans(Q)
            W=rng.normal(size=(18,n,n))*.013
            W[:,:,-1]=0.
            B=diag(v*(rng.normal(size=(18,n))+1j*rng.normal(size=(18,n))))
            J=diag(np.exp(1j*rng.normal(size=(18,n))))
            ref=feedback(F+W@J@trans(W),B)[0][:,::3,0]
            pred,er,rho=certify(F,B,W)
            assert (rho<1).all() and (form(ref-pred)<=er+1e-12).all()
    print('Resolvent module tests passed',flush=True)

def trial(home,dest,mw,kind,r,smoke_run=False):
    p=sr.params(home,mw);start=time.perf_counter()
    b,core,x,_=ct.route_info(mw,kind,2 if smoke_run else 4)
    tasks=bc.read(home/'results'/'compatibility'/(ct.tag(mw,kind,r)+'_decisions.csv'))
    if smoke_run:tasks=tasks[tasks.model.isin([1,2,7])]
    w=np.linspace(p.band_low,p.band_high,41 if smoke_run else 401)
    rows=[];audit=[];dat=[];checked=0
    for om in ct.limits.speeds(mw):
        K=np.eye(len(b['H']))+om**2*core['S']
        M=core['M'];n=len(M)
        l2=1/eigh(M,K,subset_by_index=[n-2,n-2],driver='gvx',eigvals_only=True)[0]
        lower=.98*l2
        f=ct.Ports(b,core,om,x)
        assert abs(l2/f.eigs[1]-1)<1e-8 and lower<=f.eigs[1]
        independent={}
        for a in tasks.itertuples():
            setting=np.array([[r*p.mi,1e3*a.k_kNm,1e3*a.d_kNsm]])
            f.model=11
            independent[a.model]=sr.free(f,p,w,setting,5)[:,0]
        for sector,j in enumerate([0,-1,1],1):
            v,tw,full,bounds=inputs(f,p,w,j,lower)
            for a in tasks.itertuples():
                setting=np.array([[r*p.mi,1e3*a.k_kNm,1e3*a.d_kNsm]])
                dev=sr.device(p,v,setting)
                B=tw+blocks(dev[...,None,None]*np.diag([0.,1.,0.]))
                Y=feedback(full[11],B)[0]
                truth=Y[:,::3,0]
                g=form(truth)
                cross=abs(1e6*g/independent[a.model][:,sector-1]-1).max()
                alge=0.;nless=nmore=nsless=nsmore=nreversed=0
                if kind==0:
                    alge,af,ast,e1,es=algebra(f,p,w,v,full,tw,dev,j,Y)
                    nless=(af<1-1e-8).sum();nmore=(af>1+1e-8).sum()
                    nsless=(ast<1-1e-8).sum();nsmore=(ast>1+1e-8).sum()
                    nreversed=(((af<1-1e-8)&(ast>1+1e-8))|((af>1+1e-8)&(ast<1-1e-8))).sum()
                    if a.model in (1,2) and r==1.07 and om==max(ct.limits.speeds(mw)):
                        dat.extend(zip(np.repeat(a.model,len(w)),np.repeat(sector,len(w)),w,af,ast,1e6*e1,1e6*es,1e6*g))
                audit.append([a.model,om,sector,l2,lower,abs(l2/f.eigs[1]-1),cross,alge,
                    len(w),nless,nmore,nsless,nsmore,nreversed])
                for method,(V,W)in zip([7,9],bounds):
                    approx,er,rho=certify(V,B,W)
                    actual=form(approx-truth)
                    over=np.max(np.maximum(actual-er,0)/g)
                    assert max(over,cross,alge)<1e-8
                    sensitivity=np.max(np.divide(actual,er,out=np.zeros_like(er),where=er>0))
                    gl=form(approx)-er;gu=form(approx)+er
                    rows.append([a.model,om,sector,method,len(w),np.sum(rho>=1),rho.max(),
                       max(gl.max(),0)*1e6,gu.max()*1e6,g.max()*1e6,w[g.argmax()],
                       w[gl.argmax()],w[gu.argmax()],over,sensitivity])
                    checked+=len(w)
    label=ct.tag(mw,kind,r)
    def save(s,t,names):
        z=pd.DataFrame(t,columns=names.split())
        z.insert(0,'ratio',r);z.insert(0,'kind',kind);z.insert(0,'MW',mw)
        bc.save(z,dest/(label+'_'+s+'.csv'))
    save('bounds',rows,'model Omega sector expansion n failures rho lo hi exact peak_freq lower_freq upper_freq violation utilisation')
    save('identities',audit,'model Omega sector lambda2 floor relative_eigen independent algebra n full_decrease full_increase static_decrease static_increase direction_flip')
    if dat:save('samples',dat,'model sector omega factor static_factor one_error static_error tip_gain')
    print('Local screen',label,'node bounds',checked,'time',round(time.perf_counter()-start,2),flush=True)
    return [label+'_'+s+'.csv' for s in (['bounds','identities','samples'] if dat else ['bounds','identities'])]

def block(par):
    home,task=par
    pilot=not task
    log=home/'logs'/'screen'
    dest=log/'pilot' if pilot else home/'results'/'screen'
    for p in (log,dest):p.mkdir(parents=True,exist_ok=True)
    dep=[D/n for n in ('screen.py','compatibility.py','second_rotor.py','routes.py','limits.py','bandcover.py')]
    tasks=[(5,0,1.07),(10,1,.95)]if pilot else [task]
    dep+=[home/'results'/'rotors.csv']+[home/'results'/'compatibility'/(ct.tag(*t)+'_decisions.csv')for t in tasks]
    key=hashlib.sha256((wide.key(dep)+pd.__version__+str(task)).encode()).hexdigest()
    f=log/(('screen_pilot' if pilot else ct.tag(*task))+'.json')
    if f.exists():
        a=json.loads(f.read_text('utf8'))
        if a['fingerprint']==key and all((dest/n).exists() and wide.digest(dest/n)==s for n,s in a['outputs'].items()):
            return
    t=time.perf_counter();utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    files=[]
    if pilot:smoke()
    for task in tasks:
        files.extend(trial(home,dest,*task,pilot))
    out={n:wide.digest(dest/n)for n in files}
    tmp=f.with_suffix('.pending')
    tmp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-t),indent=2)+'\n',encoding='utf-8')
    os.replace(tmp,f)
def main(home,pilot=False):
    from concurrent.futures import ProcessPoolExecutor
    home=Path(home).resolve()
    block((home,()))
    if pilot:return
    jobs=[(home,q)for q in ct.cases()]
    n=max(1,min(4,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or (not os.getenv('BLADE_FORCE_POOL') and all((home/'logs'/'screen'/(ct.tag(*q)+'.json')).exists()for _,q in jobs)):
        for job in jobs:block(job)
    else:
        with ProcessPoolExecutor(max_workers=n)as exc:list(exc.map(block,jobs))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot'in sys.argv)

