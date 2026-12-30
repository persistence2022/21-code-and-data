import sys,os,json,datetime,time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.linalg import expm
import wide as w
from ports import Dynamic,assemble_rotor,write,mc,kc,beta,c
from routes import offset,name as route_name
from refine import tag,r0
from cycle_check import independent_projection,direct
from floquet_grid import check
D=Path(__file__).resolve().parent
class MBC:
    def __init__(self,Y,om,mi,k,d):
        m=len(Y['a']);n=m+1
        self.m=m;self.n=n;self.om=om
        self.output=np.r_[Y['tip'],0.]
        M=np.zeros((n,n));C=M.copy();K=M.copy();G=M.copy()
        a=Y['a'];E=np.outer(a,a)
        M[:m,:m]=Y['M']+2*mc*E;M[:m,m]=M[m,:m]=mc*a;M[m,m]=mi+2*mc
        C[:m,:m]=Y['C'];C[m,m]=d
        K[:m,:m]=Y['K']+kc*E;K[:m,m]=K[m,:m]=-kc*a;K[m,m]=kc+k
        G[:m,:m]=Y['G']

        J=np.array([[0.,0,0],[0,0,1.],[0,-1.,0]])*om
        g0=np.array([[0,1,0],[1.,0,0],[0,0,0]])/np.sqrt(2)
        gc=np.diag([0.,1,-1])*.5
        gs=np.array([[0.,0,0],[0,0,1],[0,1,0]])*.5
        block=lambda a:np.pad(a,((0,1),(0,1)))
        F=block(np.kron(np.eye(3),M))
        F[-1,-1]=c['M_T_kg']
        F[n:n+m,-1]=F[-1,n:n+m]=np.sqrt(1.5)*Y['H']
        R=block(np.kron(np.eye(3),C)+2*np.kron(J,M))
        R[-1,-1]=c['C_T_N_s_m']
        B=block(np.kron(np.eye(3),K)+np.kron(J,C)+np.kron(J@J,M)-np.kron(g0,G))
        B[-1,-1]=c['K_T_N_m']
        self.M=F;self.C=R;self.K=B
        self.cos=-block(np.kron(gc,G));self.sin=-block(np.kron(gs,G))
        self.dim=len(B)
        self.s=np.sqrt(np.r_[np.diag(B),np.diag(F)])
        np.linalg.cholesky(F)
    def period(self,nums):
        m=self.dim;F=self.M
        s=self.s
        A=np.block([[np.zeros_like(F),np.eye(m)],[-np.linalg.solve(F,self.K),-np.linalg.solve(F,self.C)]])
        A=(A*s[:,None])/s[None,:]
        V=[-np.linalg.solve(F,u)*s[m:,None]/s[None,:m]for u in [self.cos,self.sin]]
        out=[]
        period=2*np.pi/self.om/3
        for num in nums:
            dt=period/num
            flow=expm(dt*A)


            X=np.eye(2*m)
            idx=(np.arange(num)+.5)*2*np.pi/num
            dc=dt*np.cos(idx);ds=dt*np.sin(idx)
            for ca,sa in zip(dc,ds):
                X[m:]+=(ca*V[0]+sa*V[1])@X[:m]
                X=flow@X
            out.append(np.max(abs(np.linalg.eigvals(X)))**3)
        return out
    def harmonic(self,omega,r,layers=3):
        v=omega-r*self.om+np.arange(-layers,layers+1)*3*self.om
        rhs=np.zeros((len(v),self.dim),complex)
        n=self.n
        if r:
            rhs[layers,n:2*n]=self.output/np.sqrt(2)
            rhs[layers,2*n:3*n]=1j*r*self.output/np.sqrt(2)
        else:rhs[layers,:n]=self.output
        upper=(self.cos+1j*self.sin)/2
        lower=upper.conj()
        B=[];Q=[]
        for i,u in enumerate(v):
            P=self.K+1j*u*self.C-u*u*self.M
            g=rhs[i].copy()
            if i:
                P-=lower@B[-1]
                g-=lower@Q[-1]
            z=np.linalg.solve(P,np.column_stack([upper,g]))
            B.append(z[:,:-1]);Q.append(z[:,-1])
        for i in range(len(v)-2,-1,-1):Q[i]-=B[i]@Q[i+1]
        z=np.asarray(Q)[:,:-1].reshape(-1,3,n)@self.output
        return 1e6*np.linalg.norm(z)
def build(F,a,keep):
    h=F.b['H'];t=np.zeros_like(h);t[-2]=1
    p=F.U.T@np.column_stack([t,a,h])


    R=p[keep:]/np.sqrt(F.lam[keep:,None])
    R/=np.linalg.norm(R,axis=0)
    U,sig,_=np.linalg.svd(R,full_matrices=False)
    rank=np.count_nonzero(sig>1e-9)
    Z=U[:,:rank]/np.sqrt(F.lam[keep:,None])
    Z=np.linalg.qr(Z,mode='reduced')[0]
    W=np.zeros((len(F.lam),keep+rank))
    W[:keep,:keep]=np.eye(keep);W[keep:,keep:]=Z
    K=W.T@(F.lam[:,None]*W)
    P=W.T@p
    U=F.U@W
    G=U.T@(F.b['G']@U)
    exact=p.T@(p/F.lam[:,None])
    fe=P.T@np.linalg.solve(K,P)
    scale=np.sqrt(np.outer(exact.diagonal(),exact.diagonal()))
    err=np.max(abs(exact-fe)/scale)
    assert err<1e-8
    return dict(M=np.eye(len(K)),K=K,G=G,H=P[:,2],C=F.alpha*np.eye(len(K)),a=P[:,1],tip=P[:,0]),rank,err
def validate():
    p=independent_projection()
    M,K,S,G,H,C=p
    rows=[]
    for om in [.75,1.,1.27]:
        Y=dict(M=np.array([[M]]),K=np.array([[K+S*om**2]]),G=np.array([[G]]),H=np.array([H]),C=np.array([[C]]),a=np.array([beta]),tip=np.ones(1))
        spec=[r0*c['mi_kg'],127740.,130492.]
        model=MBC(Y,om,*spec)
        rad=model.period([128,256,512])
        exact=check(p,om,np.array([spec]),np.zeros((1,3)),1024)[0]
        for freq in [5.5,6.45,7.45,8.7]:
            z=direct(p,om,*spec,freq,10)[-1]
            y=[model.harmonic(freq,r) for r in [0,1,-1]]
            e=np.max(abs(y/z-1))
            rows.append([om,freq,e,*rad,exact,abs(rad[-1]-exact)])
    t=np.asarray(rows)
    print('MBC test relative gain',max(t[:,2]),'radius difference',max(t[:,-1]),flush=True)
    assert max(t[:,2])<1e-8 and max(t[:,-1])<1e-6
    return rows
def read(f):return pd.read_csv(f,dtype=str).astype(float)
def run(home,folder,om,pilot=False):
    div=8
    b=assemble_rotor(div);f=Dynamic(b,om);v=Dynamic(b,0)
    g=read(home/'results'/'path'/(tag(8,6,om)+'.csv'))
    q=g[(g.step==.005)&(((g.method.isin([2,5,7]))&(g.fraction.isin([0.,1.])))|((g.method==9)&g.fraction.isin([0.,.5,1.])))]
    items=[]
    for row in q.itertuples():
        x=row.fraction
        a=(1-x)*offset(b,v,0.)[0]+x*offset(b,v,1.)[0]
        freq=[row.omega_C,row.omega_L,row.omega_U][int(row.mode)-1]
        items.append([1,x,row.ratio,row.method,row.k_kNm,row.d_kNsm,row.mode,freq,row.worst,a])
    u=read(home/'results'/'routes'/(route_name(om)+'_spots.csv'))
    for row in u[(u.onset.isin([.9,-1.]))&u.method.isin([2,5,7])].itertuples():
        a=offset(b,v,row.onset)[0]
        items.append([2,row.onset,r0,row.method,row.k_kNm,row.d_kNsm,row.mode,row.omega,row.refined,a])
    assert len(items)==33
    out=[];models={}
    if pilot:items=[items[0],items[-9],items[-1]]
    for t in items:
        tag0,x,r,j,k,d,sector,omega,control,a=t
        for count in [1,4,8,12]:
            key=(tag0,x,count)
            if key not in models:models[key]=build(f,a,count)
            Y,rank,err=models[key]
            mb=MBC(Y,om,r*c['mi_kg'],k*1000,d*1000)
            z=[mb.harmonic(omega,[0,1,-1][int(sector)-1],i)for i in (2,3)]
            rs=mb.period([64,128,256])
            out.append([om,*t[:-1],count,rank,err,*z,abs(z[0]/z[1]-1),abs(z[1]/control-1),*rs,abs(rs[-1]-rs[-2])])
    write(folder,'mbc_%03d'%round(om*100),'Omega,family,path,ratio,method,k_kNm,d_kNsm,mode,omega,control,retained,enriched,static_error,L2,L3,sideband_change,gain_error,rho64,rho128,rho256,rho_change',out)
    print('MBC',om,'rows',len(out),'maximum per enrichment and highest radius',np.array([[n,max(z[16]for z in out if z[10]==n),max(z[-1]for z in out if z[10]==n),max(z[-2]for z in out if z[10]==n)]for n in [1,4,8,12]]),flush=True)
def test(home,ts):
    a=validate()
    write(ts,'mbc_test','Omega,omega,gain_error,rho128,rho256,rho512,rk1024,absolute_error',a)
    run(home,ts,1.27,True)
def main(home,pilot=False):
    home=Path(home)
    logs=home/'logs'/'mbc';out=home/'results'/'mbc'
    for f in [logs/'pilot',out]:f.mkdir(exist_ok=True,parents=True)
    for om in ([None]if pilot else [None,.75,1.,1.27]):
        v=om or 1.27
        dest=out if om else logs/'pilot'
        deps=[Path(__file__).resolve(),D/'refine.py',D/'routes.py',w.BASE/'src'/'floquet_grid.py',home/'results'/'path'/(tag(8,6,v)+'.csv'),home/'results'/'routes'/(route_name(v)+'_spots.csv')]
        sig=w.key(deps)
        lab='mbc_%03d'%round(v*100)
        file=logs/((lab if om else 'pilot')+'.json')
        if file.exists():
            q=json.loads(file.read_text(encoding='utf8'))
            if sig==q['key']and all((dest/k).is_file()and w.digest(dest/k)==sha for k,sha in q['outputs'].items()):
                print('Verified MBC',file.stem,flush=True)
                continue
        start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds');t0=time.perf_counter()
        if om:run(home,dest,v)
        else:test(home,dest)
        names=[lab] if om else [lab,'mbc_test']
        obj=dict(key=sig,started=start,seconds=time.perf_counter()-t0,outputs={n+'.csv':w.digest(dest/(n+'.csv'))for n in names})
        tmp=file.with_suffix('.pending')
        tmp.write_text(json.dumps(obj,indent=2)+'\n',encoding='utf8')
        os.replace(tmp,file)
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else w.BASE,'--pilot' in sys.argv)

