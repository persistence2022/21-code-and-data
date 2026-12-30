from pathlib import Path
import hashlib,sys,os,time,json,datetime
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve_banded
import wide
from ports import assemble_rotor,c,mc,kc,act,beta
from gravity_beam import Bare,parabolic
D=Path(__file__).resolve().parent
L=61.5
labels=['tip','root','beam','device','elastic','inerter','power','reaction','cable_moment']
class Recover(Bare):
    def __init__(self,div,om,N,gravity=True):
        b=assemble_rotor(div)
        super().__init__(b,om,N,gravity)
        src=np.loadtxt(wide.BASE/'input'/'blade5.csv',delimiter=',',skiprows=1)
        R,mu,EI=src[:,:3].T
        self.hub=R[0];mu=mu*c['scale5']
        self.grav=float(gravity)*c['gravity_m_s2']
        r=np.r_[(R[:-1,None]+np.diff(R)[:,None]*np.arange(div)/div).ravel(),R[-1]]

        xi,wt=leggauss(9);t=(1+xi)/2
        dr=np.diff(R)[:,None]
        q=R[:-1,None]+t*dr
        mass=dr*np.interp(q,R,mu)*(wt/2)
        self.Xm=np.sum(mass*(q-self.hub))
        h=r[1]-r[0];x=h*t;dm=(mu[1]-mu[0])/(R[1]-R[0])
        m=mu[0]+dm*x
        flex=np.interp(x+R[0],R,EI)
        A=mu[0]*x+.5*dm*x**2
        B=self.hub*A+.5*mu[0]*x**2+dm*x**3/3
        T=np.sum(q*mass)-B
        G=self.grav*(np.sum(mass)-A)
        N0=h*t*(1-t)**2;D0=1-4*t+3*t*t;B0=(6*t-4)/h
        N1=np.array([t*t*(3-2*t),h*t*t*(t-1)])
        D1=np.array([6*t*(1-t)/h,3*t*t-2*t])
        B1=np.array([(6-12*t)/h**2,(6*t-2)/h])
        W=h*wt/2
        self.hm=np.sum(N0*W*m)
        self.rm=N1@(N0*W*m)
        self.rk=B1@(B0*W*flex)+om**2*(D1@(D0*W*T)-self.rm)
        self.rg=-.5*(D1@(D0*W*G))
        rigid=np.c_[r[1:]-R[0],np.ones_like(r[1:])].ravel()
        self.X=b['M']@rigid
        self.X[:2]+=self.rm
        self.hcheck=abs((b['H']@rigid+self.hm)/self.Xm-1)
        assert self.hcheck<1e-12
    def observe(self,w):
        v=w+self.om*self.n
        z=v*v-1j*self.b['alpha']*v
        a=self.pre.reshape(2*self.bw+1,self.nd,self.ns)-self.mass.reshape(2*self.bw+1,self.nd,self.ns)*z
        q=solve_banded((self.bw,self.bw),a.reshape(self.pre.shape),self.rhs,
                       check_finite=False,overwrite_ab=True).reshape(self.nd,self.ns,-1)

        h=np.einsum('d,dni->ni',self.b['H'],q)
        x=np.einsum('d,dni->ni',self.X,q)
        y=np.einsum('d,dni->ni',self.rk,q[:2])-z[:,None]*np.einsum('d,dni->ni',self.rm,q[:2])
        g=np.einsum('d,dni->ni',self.rg,q[:2])
        y[1:]+=g[:-1];y[:-1]+=g[1:]
        return np.stack([q[-2],q[-1],h,x,y],axis=0)
    def towers(self,W,w,r):
        keep=(self.n+r)%3==0
        adj=(abs(self.n[:,None]-self.n)==1.)[:,keep].astype(float)
        v=w[:,None]+self.om*self.n[keep]
        R=.75*v**4/(c['K_T_N_m']-c['M_T_kg']*v*v+1j*c['C_T_N_s_m']*v)
        U=adj.T@W[:,2]
        S=U[...,2::3]@adj
        T=adj@np.linalg.solve(np.eye(keep.sum())-R[...,None]*S,R[...,None]*U)
        B=W+W[:,:,:,2::3]@T[:,None]
        B[:,4]-=self.hm*T
        return np.concatenate([B,T[:,None]],axis=1)
    def design(self,xs,params):
        k,d=params[:,1]*1000,params[:,2]*1000
        self.cases={}
        for x in np.unique(xs):
            ids=np.where(xs==x)[0]
            tip=beta*(1-x) if x>=0 else 0.
            slope=beta*x/self.b['rest_slope'] if x>=0 else 0.
            self.cases[x]=(ids,tip,slope,params[ids,0]*c['mi_kg'],k[ids],d[ids])
    def apply(self,B,w):
        h=self.N
        nu=w[:,None,None]+self.om*self.n
        N=nu**2
        Z=-N+1j*self.b['alpha']*nu
        fields=sum(len(p[0])for p in self.cases.values())
        out=np.zeros((len(w),fields,len(labels)))
        err=0.;force_err=0.;scale=0.;force_scale=0.
        for x,(ids,a,b,m,k,d) in self.cases.items():
            T=B[:,:,:,0::3]*a+B[:,:,:,1::3]*b
            V=a*T[:,0]+b*T[:,1]
            F=B[:,:,:,3*h]
            Y=a*F[:,0]+b*F[:,1]
            for j in range(0,len(ids),48):
                s=slice(j,j+48)
                it=ids[s];U=m[None,s,None];K=k[None,s,None];Damp=d[None,s,None]
                Q=act(nu,U,K,Damp) if x>=0 else np.zeros_like(N)
                p=np.linalg.solve(np.eye(self.ns)+Q[:,:,:,None]*V[:,None],(Q*Y[:,None])[...,None])[...,0]
                response=F[:,:,None,:]-np.einsum('binj,bqj->biqn',T,p,optimize=True)
                tip,angle,H,X,Rm,Rt=response.transpose(1,0,2,3)
                ell=a*tip+b*angle
                y=(kc+mc*N)*ell/(kc+K-(U+2*mc)*N+1j*Damp*nu)
                p0=(kc-2*mc*N)*ell-(kc+mc*N)*y
                root=Z*X+self.om**2*self.hub*H-self.Xm*Rt
                root[:,:,1:]-=.5*self.grav*H[:,:,:-1]
                root[:,:,:-1]-=.5*self.grav*H[:,:,1:]
                root[:,:,h]-=L

                term=(L*a+b)*p
                beam=root+term
                norm=lambda z:np.linalg.norm(z,axis=-1)
                err=max(err,norm(beam-Rm).max())
                scale=max(scale,norm(root).max())
                force_err=max(force_err,norm(p-p0).max())
                force_scale=max(force_scale,norm(p).max())
                data=[1e6*norm(tip),norm(root),norm(beam),1e6*norm(y),kc*norm(ell-y),
                      norm(U*N*y),.5*Damp[...,0]*norm(nu*y)**2,norm(p),norm(term)]
                out[:,it,:]=np.stack(data,axis=-1)
        return out,np.array([err,scale,force_err,force_scale])
    def evaluate_all(self,w):
        n=sum(len(z[0]) for z in self.cases.values())
        out=np.zeros((len(w),n,3,len(labels)))
        checks=np.zeros(4)
        for i in range(0,len(w),12):
            sl=slice(i,i+12)
            W=np.stack([self.observe(x)for x in w[sl]])
            for j,r in enumerate([0,1,-1]):
                X,q=self.apply(self.towers(W,w[sl],r),w[sl])
                checks=np.maximum(checks,q)
                out[sl,:,j,:]=X
        return out,checks
def test():
    rows=[]
    s=Recover(2,0.,3,False)
    s.design(np.array([-1.]),np.array([[0.,0.,0.]]))
    z,e=s.evaluate_all(np.array([0.]))
    assert np.max(abs(z[...,1]-L))<1e-10
    static=abs(z[0,0,0,1]/L-1)
    assert e[0]/L<1e-4
    print('Static',z[0,0,0],e)
    for div,om,N in [(2,1.27,3),(4,.75,4),(8,1.27,6)]:
        s=Recover(div,om,N)
        s.design(np.array([-1.,1.,0.,.5]),np.array([[0.,0.,0.],[1.07,1010,101.7],[1.07,65,131],[1.,200,135]]))
        x,e=s.evaluate_all(np.array([6.4,6.85,7.325]))
        print('Cross',div,e,e[0]/e[1],e[2]/e[3])
        print(x[2,:,2,:3])
        y=Bare(s.b,om,N)
        z=y.evaluate([6.4,6.85,7.325],np.array([[1.07*c['mi_kg'],1010000,101700],[1.07*c['mi_kg'],65000,131000]]))
        tip=max(np.max(abs(z[:,0,:,0]/x[:,1,:,0]-1)),np.max(abs(z[:,1,:,1]/x[:,2,:,0]-1)))
        assert tip<1e-9 and e[0]/e[1]<1e-4 and e[2]/e[3]<1e-10
        rows.append([div,om,N,static,tip,s.hcheck,*e])
    return pd.DataFrame(rows,columns='subdivision Omega N static tip rigid root_error root_peak port_error port_peak'.split())

def read(p):return pd.read_csv(p,dtype=str).astype(float)
def save(d,p):d.to_csv(p,index=False,float_format='%.17g',lineterminator='\n')
def settings(root,pilot=False):

    lib=np.loadtxt(wide.BASE/'input'/'candidates.csv',delimiter=',',skiprows=1)
    loc=root/'results'
    u=read(loc/'path'/'joint_candidates.csv')
    v=read(loc/'enclosure'/'design_bounds.csv')
    rows=[[0,-1,0,0,0,0]]
    for x in [0.,.5,1.]:
        for r in wide.conf['ratios']:
            for j,k,d in lib:
                if pilot and (r!=1.07 or j not in [19,53,60]):continue
                rows.append([1,x,r,j,k/1000,d/1000])
    for s in u.itertuples():
        if pilot and (s.fraction not in [0,1]or s.ratio!=1.07 or s.method not in [2,5]):continue
        rows.append([2,s.fraction,s.ratio,s.method,s.k_kNm,s.d_kNsm])
    for s in v.itertuples():
        if s.fraction>=0 and (not pilot or s.ratio==1.07):
            rows.append([3,s.fraction,s.ratio,0,s.new_k_kNm,s.new_d_kNsm])
        if not pilot and s.fraction<0:
            for x in np.linspace(0,1,21):rows.append([3,x,s.ratio,9,s.new_k_kNm,s.new_d_kNsm])
    if not pilot:assert len(rows)==1035
    return np.asarray(rows)
def scan(root,dest,div,N,om,nm,pilot=False):
    z=settings(root,pilot)
    s=Recover(div,om,N)
    s.design(z[:,1],z[:,[2,4,5]])
    grid=np.linspace(5.,9.,81 if pilot else 801)
    a,d=s.evaluate_all(grid)
    assert d[0]/d[1]<1e-4 and d[2]/d[3]<1e-10 and np.isfinite(a).all()
    rows=[]
    for stride in (1,2):
        sel=grid[::stride]
        heights,peaks=parabolic(sel,a[::stride])
        j=np.argmax(heights,axis=1)
        for i,item in enumerate(z):
            for col in range(len(labels)):
                channel=j[i,col]
                rows.append([div,N,om,stride,*item,col+1,channel+1,peaks[i,channel,col],heights[i,channel,col]])
    header='subdivision N Omega stride family fraction ratio id k_kNm d_kNsm output mode omega peak'
    data=pd.DataFrame(rows,columns=header.split())
    save(data,dest/(nm+'.csv'))
    save(pd.DataFrame([[div,N,om,s.hcheck,*d]],columns='subdivision N Omega rigid root_error root_peak port_error port_peak'.split()),dest/(nm+'_check.csv'))

    extra=[]
    if div==8 or pilot:
        for i,(group,x,r,idx,k,damping) in enumerate(z):
            if group and (r!=1.07 or x not in [0.,.5,1.]or group!=2 or idx not in [2,5,7,9]):continue
            for j in range(3):
                extra.append(np.c_[np.tile([om,group,x,r,idx,k,damping,j+1],(len(grid),1)),grid,a[:,i,j,:]])
        items=pd.DataFrame(np.vstack(extra),columns='Omega family fraction ratio id k_kNm d_kNsm mode omega'.split()+labels)
        save(items,dest/(nm+'_curves.csv'))
    if div==8 or pilot:


        refinements=[]
        for col in range(3):
            X=a[:,0,:,col]
            for j in range(3):
                z0=X[:,j]
                ids=np.where((z0[1:-1]>z0[:-2])&(z0[1:-1]>=z0[2:])&(z0[1:-1]>.90*X.max()))[0]+1
                refinements.extend(ids.tolist())
        ids=np.unique(refinements).astype(int)
        assert len(ids)>0
        s.design(np.array([-1.]),np.array([[0.,0.,0.]]))
        rows=[]
        for idx in ids:
            w=grid[idx]+np.arange(-20,21)*((grid[1]-grid[0])/20)
            small,balance=s.evaluate_all(w)
            assert balance[0]/balance[1]<1e-4
            for step in [1,2]:
                h,v=parabolic(w[::step],small[::step,0,:,:3])
                for col in range(3):
                    j=np.argmax(h[:,col])
                    rows.append([div,N,om,grid[idx],step,step*(w[1]-w[0]),col+1,j+1,v[j,col],h[j,col]])
        save(pd.DataFrame(rows,columns='subdivision N Omega centre stride step output mode omega peak'.split()),dest/(nm+'_bare.csv'))
    if pilot:
        assert len(data)==len(z)*18 and len(z)==16
        assert data.query('family == 0 and output == 1').peak.min()>0
        assert data.query('family > 0').peak.min()>0
    print('Root check',nm,len(data),d[0]/d[1],d[2]/d[3],flush=True)
def tag(div,om):return 'control_%d_%03d'%(div,round(100*om))
speeds=(.75,1.,1.27)
def block(root,div,om):
    label='pilot' if div==2 else tag(div,om)
    logs=root/'logs'/'root'
    dest=logs/'pilot' if div==2 else root/'results'/'root'
    for d in [logs,dest]:d.mkdir(parents=True,exist_ok=True)
    files=[Path(__file__).resolve(),root/'results'/'path'/'joint_candidates.csv',root/'results'/'enclosure'/'design_bounds.csv']
    key=hashlib.sha256((wide.key(files)+pd.__version__).encode()).hexdigest()
    done=logs/(label+'.json')
    if done.exists():
        v=json.loads(done.read_text(encoding='utf8'))
        if v['fingerprint']==key and all((dest/k).exists()and wide.digest(dest/k)==sha for k,sha in v['outputs'].items()):
            print('Verified root check',label,flush=True);return
    t0=time.perf_counter()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    outputs=[label,label+'_check']
    if div==2:
        save(test(),dest/'benchmark.csv');outputs.append('benchmark')
    if div in [2,8]:outputs.extend([label+'_curves',label+'_bare'])
    scan(root,dest,div,{2:3,4:4,8:6}[div],om,label,div==2)
    record=dict(fingerprint=key,started=start,seconds=time.perf_counter()-t0,outputs={n+'.csv':wide.digest(dest/(n+'.csv')) for n in outputs})
    tmp=done.with_suffix('.pending');tmp.write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    os.replace(tmp,done)
    print('Saved root check',label,round(record['seconds'],2),flush=True)
def main(home,trial=False):
    from concurrent.futures import ProcessPoolExecutor
    home=Path(home)
    block(home,2,1.27)
    if trial:return
    tasks=[(d,om) for d in [4,8]for om in speeds]
    n=max(1,min(3,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or all((home/'logs'/'root'/(tag(d,om)+'.json')).exists()for d,om in tasks):
        for d,om in tasks:block(home,d,om)
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            jobs=[pool.submit(block,home,d,om)for d,om in tasks]
            for job in jobs:job.result()
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)

