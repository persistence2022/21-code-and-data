from pathlib import Path
import sys,json,os,time,datetime
import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.linalg import eigh
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import wide
from ports import BASE,Dynamic,beta,write
from gravity_beam import Bare,parabolic

D=Path(__file__).resolve().parent
def rows(f):return pd.read_csv(f,dtype=str).astype(float)
def params(home,mw):return rows(home/'results'/'rotors.csv').set_index('MW').loc[mw]
def data(mw):return np.loadtxt(BASE/'input'/('blade%d.csv'%mw),skiprows=1,delimiter=',')
def beam(mw,div):
    cfg=json.loads((BASE/'config'/'study.json').read_text(encoding='utf8'))['model']
    st=data(mw)
    q=np.arange(div)/div
    t=st[:-1,None,:3]*(1.-q[None,:,None])+st[1:,None,:3]*q[None,:,None]
    t=np.vstack([t.reshape(-1,3),st[-1,:3]])
    x,m,EI=t.T
    zeta=cfg['zeta5']
    if mw==5:m=m*cfg['scale5']
    else:zeta=float(np.loadtxt(BASE/'input'/'assembly10.csv',delimiter=',',skiprows=1)[4])

    h=np.diff(x);d=np.diff(m)/h
    def downstream(z):return np.r_[np.cumsum(z[::-1])[::-1],0.]
    linear=lambda a,b,t:a*t+b*t**2/2
    radial=lambda a,b,r,t:r*linear(a,b,t)+a*t**2/2+b*t**3/3
    ground=downstream(linear(m[:-1],d,h))
    spin=downstream(radial(m[:-1],d,x[:-1],h))
    v,w=leggauss(8);s=(1+v)/2
    pack=[];ii=[];jj=[];ns=len(x)*2;H=np.zeros(ns)
    for i,L in enumerate(h):
        z=s*L
        f=m[i]+d[i]*z
        a=EI[i]+s*(EI[i+1]-EI[i])
        g=cfg['gravity_m_s2']*(ground[i]-linear(m[i],d[i],z))
        r=spin[i]-radial(m[i],d[i],x[i],z)
        W=w*L/2

        P=np.array([[1,0,-3/L**2,2/L**3],[0,1,-2/L,1/L**2],[0,0,3/L**2,-2/L**3],[0,0,-1/L,1/L**2]])
        zero=np.zeros_like(z);one=zero+1
        N=P@np.array([one,z,z**2,z**3])
        G=P@np.array([zero,one,2*z,3*z**2])
        B=P@np.array([zero,zero,2*one,6*z])
        local=lambda U,v:(U*(W*v))@U.T
        M=local(N,f)
        pack.append(np.array([M,local(B,a),local(G,r)-M,local(G,g)]).reshape(4,16))
        ind=2*i+np.arange(4);H[ind]+=N@(W*f)
        ii.extend(np.repeat(ind,4));jj.extend(np.tile(ind,4))
    def mat(p):
        Y=coo_matrix((p,(ii,jj)),shape=(ns,ns)).tocsr()[2:,2:]
        return (Y+Y.T)/2
    M,K,S,G=[mat(a)for a in np.hstack(pack)]
    n=ns-2;mu,u=eigh(M.toarray(),K.toarray(),subset_by_index=[n-1,n-1])
    return dict(div=div,M=M,K=K,G=G,S=S,H=H[2:],rest_slope=u[-1,0]/u[-2,0],
                alpha=2*zeta/np.sqrt(mu[0]),bare=1/np.sqrt(mu[0]),L=x[-1]-x[0],mass=ground[0])

def device(p,v,z):
    mi,k,d=z.T
    v2=v*v
    return p.kc-2*p.mc*v2-(p.kc+p.mc*v2)**2/(p.kc+k-(mi+2*p.mc)*v2+1j*d*v)
def rfac(p,v):
    return .75*v**4/(p.KT-p.MT*v*v+1j*p.CT*v)
def free(F,p,w,z,j):

    v=np.array([w,w-2*F.om,w+2*F.om])
    h=F.freq(v,j).reshape(3,len(w),1,3,3)
    t=rfac(p,w[:,None]+F.om*np.array([-1.,1.]))[:,None,:]
    a=device(p,v[...,None],z)
    f=a/(1+a*h[...,1,1])
    aa=h[...,0,0]-f*h[...,0,1]**2
    ab=h[...,0,2]-f*h[...,0,1]*h[...,1,2]
    bb=h[...,2,2]-f*h[...,1,2]**2
    lower=lambda s:np.moveaxis(s[1:],0,-1)
    u=t*ab[0,:,:,None]/(1-t*(bb[0,:,:,None]+lower(bb)))
    return np.concatenate([abs(aa[0,:,:,None]),np.hypot(abs(aa[0,:,:,None]+ab[0,:,:,None]*u),abs(lower(ab)*u))],axis=-1)*1e6

def solve(s,p,omega,z):
    q=np.empty((len(omega),len(z),2,3))
    n=s.n;h=s.ns
    adj=(abs(n[:,None]-n)==1).astype(float)
    for a0 in range(0,len(omega),16):
        I=slice(a0,a0+16);ww=omega[I]
        U=np.stack([s.compliance(a)for a in ww])
        v=ww[:,None]+s.om*n
        d=np.moveaxis(device(p,v[...,None],z),1,-1)
        for r,t in enumerate([0,1,-1]):
            take=(n+t)%3==0
            V=adj[:,take]
            a=rfac(p,v[:,take])[:,:,None]
            W=U[:,:,2::3]@V
            X=np.linalg.solve(np.eye(take.sum())-a*(V.T@W[:,2::3,:]),a*(V.T@U[:,2::3,:]))
            B=U+W@X
            for l,coef in enumerate([p.beta/s.b['rest_slope'],p.beta]):
                j=1-l
                Q=np.eye(h)+d[:,:,:,None]*B[:,None,j::3,j::3]*coef**2
                Y=d*B[:,None,j::3,3*s.N]*coef
                s0=np.linalg.solve(Q,Y[...,None])[...,0]
                q[I,:,l,r]=1e6*np.linalg.norm(B[:,None,0::3,3*s.N]-coef*np.einsum('bki,bji->bjk',B[:,0::3,j::3],s0),axis=-1)
    return q
def lib(p):
    u=np.loadtxt(BASE/'input'/'candidates.csv',skiprows=1,delimiter=',')
    rows=np.array([[r,*x]for r in wide.conf['ratios']for x in u])
    z=rows[:,[0,2,3]]*np.array([p.mi,p.k_scale,p.d_scale])
    return rows,z
def static(mw,b,p,div):
    d=data(mw)
    q=d[:,0];EI=d[:,2]
    f=Dynamic(b,0)
    y=[]
    for path in [1,2]:
        f.make(path)
        def dens(x):
            e=f.arm if path==1 else p.beta*(q[-1]-x)
            return e**2/np.interp(x,q,EI)
        h=quad(dens,q[0],q[-1],points=q[1:-1],epsabs=1e-20,epsrel=1e-12,limit=150)[0]
        val=f.static[1,1]
        cal=f.P[0,1]/f.P[0,0]
        y.append([mw,div,path,b['mass'],b['bare']/2/np.pi,f.arm,cal,h,val,p.kc*f.F0[1,1],abs(h/val-1)])
    return y

def validate(home,dest):
    audit=[];errors=[]
    for mw in [5,10]:
        p=params(home,mw);b=beam(mw,4);om=1.27 if mw==5 else 9.6*np.pi/30
        assert abs(p.beta-beta)<1e-12
        y=static(mw,b,p,4);audit+=y
        h=rows(home/'results'/'finite_element.csv')
        freq=h.loc[(h.case_id==(1 if mw==5 else 8))&(h.Omega==0)&(h.subdivision==4),'FE_Hz'].iloc[0]
        freq_err=abs(y[0][4]/freq-1)
        assert freq_err<1e-5 and abs(b['mass']/p.total-1)<1e-9
        F=Dynamic(b,om)
        q,z=lib(p);z=z[[0,38,179,255]]
        freq=np.linspace(p.band_low,p.band_high,13)
        N0=Bare(b,om,4,False)
        x=solve(N0,p,freq,z)
        for j in range(2):
            r=free(F.make(j+1),p,freq,z,5)
            e=np.max(abs(r/x[:,:,j]-1))
            assert e<.0001
            errors.append([mw,j+1,freq_err,e])
        if mw==5:
            m=Bare(b,om,4)
            v=solve(m,p,freq,z)
            u=m.evaluate(freq,z).transpose(0,1,3,2)
            assert np.max(abs(v/u-1))<1e-10
    write(dest,'benchmark','MW,path,freq_error,operator_error',errors)
    write(dest,'parameters','MW,subdivision,path,mass,frequency_Hz,offset,beta,analytic,static,loading,error',audit)
    print('Second rotor tests',errors,flush=True)

def scan(home,dest,div,N,om,pilot=False):
    label=tag(div,N,om)
    p=params(home,10)
    t,z=lib(p)
    if pilot:t=t[[10,19,170,249]];z=z[[10,19,170,249]]
    grid=np.linspace(p.band_low,p.band_high,41 if pilot else 801)
    b=beam(10,div)
    s=Bare(b,om,N)
    val=solve(s,p,grid,z)
    results=[]
    def collect(A,idx,steps):
        for stride in (1,2):
            pk,v=parabolic(grid[::stride],A[::stride])
            for l in range(len(t)):
                for j in range(2):
                    g=pk[l,j]
                    sector=np.argmax(g)
                    results.append([div,N,om,(grid[1]-grid[0])*stride,stride,j+1,idx,t[l,0],t[l,1],z[l,1],z[l,2],*g,sector+1,v[l,j,sector],max(g)])
    collect(val,0,1)
    if div==4 or pilot:
        F=Dynamic(b,om)
        for model in (1,2,3,4,5):
            pair=np.empty_like(val)
            for j in range(2):
                F.make(j+1)
                for l in range(0,len(z),32):
                    sl=slice(l,l+32)
                    pair[:,sl,j]=free(F,p,grid,z[sl],model)
            collect(pair,model,1)
    write(dest,label,'subdivision,N,Omega,step,stride,path,model,ratio,id,k,d,collective,lower,upper,mode,omega,worst',results)
    if np.isclose(om,angles[0]):
        info=static(10,b,p,div)
        write(dest,'static_'+str(div),'MW,subdivision,path,mass,frequency_Hz,offset,beta,analytic,static,loading,error',info)
    print('Finished second-rotor set',label,len(results),flush=True)
def tag(div,n,om):return 'rotor10_%d_%d_%03d'%(div,n,round(om*100))
angles=np.array([6.,7.8,9.6])*np.pi/30
def main(home):
    home=Path(home)
    dest=home/'results'/'second';logs=home/'logs'/'second'
    for q in [dest,logs/'pilot']:q.mkdir(exist_ok=True,parents=True)
    def block(label,fn,names):
        f=logs/(label+'.json');t=logs/'pilot' if label=='pilot' else dest
        key=wide.key([Path(__file__).resolve(),home/'results'/'rotors.csv',home/'results'/'finite_element.csv'])
        if f.exists():
            v=json.loads(f.read_text(encoding='utf8'))
            if key==v['fingerprint']and all((t/k).exists()and wide.digest(t/k)==sha for k,sha in v['outputs'].items()):
                print('Verified second rotor',label,flush=True)
                return
        t0=time.perf_counter();start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
        fn(t)
        s=dict(fingerprint=key,started=start,seconds=time.perf_counter()-t0,outputs={k+'.csv':wide.digest(t/(k+'.csv'))for k in names})
        tmp=f.with_suffix('.pending');tmp.write_text(json.dumps(s,indent=2)+'\n',encoding='utf8');os.replace(tmp,f)
        print('Saved',label,round(s['seconds'],2),flush=True)
    def trial(t):
        validate(home,t)
        scan(home,t,2,3,angles[0],True)
    block('pilot',trial,['parameters','benchmark',tag(2,3,angles[0]),'static_2'])
    for d,N in [(4,4),(8,6)]:
        for om in angles:
            s=tag(d,N,om)
            block(s,lambda t:scan(home,t,d,N,om),[s]+(['static_'+str(d)]if om==angles[0]else []))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE)

