from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from port_basis import D,C,N,load,save,need,systems,jobs
import os,numpy as np,tempfile
from scipy.linalg import solve,eigh,norm
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import pi
class Rotation:
    def __init__(self,y,p,r,k,d,M,modulated=True):
        shape=np.zeros((len(y.full_mu),M+3))
        shape[:M,:M]=np.eye(M)
        shape[M:,M:]=np.linalg.qr(y.full_P[M:,:],mode='reduced')[0]
        A=shape.T@(y.full_mu[:,None]*shape)
        mu,Q=eigh(A)
        Q=shape@Q
        self.omega=y.om
        tip,wire,hub=(Q.T@y.full_P).T
        self.hub=hub
        self.g=Q.T@y.full_G@Q
        self.b=len(mu)
        self.n=n=3*(self.b+1)+1
        self.m=np.zeros((n,n));self.c=np.zeros_like(self.m);self.k=np.zeros_like(self.m)
        self.p=np.zeros((n,3));self.ee=np.zeros((2,n))
        self.m[-1,-1]=p.MT;self.c[-1,-1]=p.CT;self.k[-1,-1]=p.KT
        self.index=[]
        for j in range(3):
            lo=j*(self.b+1)
            hi=lo+self.b
            x=slice(lo,hi)
            self.index.append(x)
            self.m[x,x]=np.diag(mu)+2*p.mc*np.outer(wire,wire)
            self.m[x,hi]=self.m[hi,x]=p.mc*wire
            self.m[hi,hi]=p.mi*r+2*p.mc
            self.k[x,x]=np.eye(self.b)+p.kc*np.outer(wire,wire)
            self.k[x,hi]=self.k[hi,x]=-p.kc*wire
            self.k[hi,hi]=p.kc+k
            self.c[x,x]=y.alpha*np.diag(mu)
            self.c[hi,hi]=d
            self.p[x,j]=tip
            if not j:
                self.ee[0,x]=p.kc*wire
                self.ee[0,hi]=-p.kc
                self.ee[1,hi]=1.e6
        self.scale=np.sqrt(np.r_[self.k.diagonal(),self.m.diagonal()])
        self.modulated=modulated
        self.offset=np.arange(3)*2.*pi/3.
    def blocks(self,azimuth,external):
        m,k,c,p=self.m.copy(),self.k.copy(),self.c.copy(),self.p.copy()
        om=self.omega
        co=np.cos(azimuth+self.offset)
        si=np.sin(azimuth+self.offset)
        for j,b in enumerate(self.index):
            if self.modulated:
                k[b,b]-=co[j]*self.g
                m[b,-1]=m[-1,b]=co[j]*self.hub
                c[-1,b]=-2.*om*si[j]*self.hub
                k[-1,b]=-om**2*co[j]*self.hub
                p[-1,j]=external*co[j]
        return m,c,k,p
    def field(self,theta,external):
        m,c,k,p=self.blocks(theta,external)
        x=solve(m,np.hstack((-k,-c,p)),assume_a='pos',check_finite=False)
        B=np.zeros((2*self.n,2*self.n+3))
        B[:self.n,self.n:2*self.n]=np.eye(self.n)
        B[self.n:]=x
        B*=self.scale[:,None]
        B[:,:2*self.n]/=self.scale[None,:]
        return B[:,:2*self.n],B[:,2*self.n:]
    def shoot(self,psi,w,external,steps):
        duration=2*pi/self.omega
        dt=duration/steps
        R=np.sqrt(15.)
        times=np.array([.5-R/10,.5,.5+R/10])
        A=np.array([[5/36,2/9-R/15,5/36-R/30],
                    [5/36+R/24,2/9,5/36-R/24],
                    [5/36+R/30,2/9+R/15,5/36]])
        wts=np.array([5.,8.,5.])/18
        n=2*self.n
        Y=np.eye(n,n+6)
        eye=np.eye(3*n)
        for i in range(steps):
            system=eye.copy()
            rhs=np.empty((3*n,n+6))
            for j,X in enumerate(times):
                t=(i+X)*dt
                a,b=self.field(psi+self.omega*t,external)
                place=slice(n*j,n*(j+1))
                rhs[place]=a@Y
                rhs[place,-6:-3]+=b*np.cos(w*t)
                rhs[place,-3:]+=b*np.sin(w*t)
                for j2 in range(3):
                    system[place,j2*n:(j2+1)*n]-=dt*A[j,j2]*a
            increments=solve(system,rhs,assume_a='gen',check_finite=False)
            Y+=dt*(wts@increments.reshape(3,-1)).reshape(n,-1)
        right=Y[:,n:n+3]+1j*Y[:,n+3:]
        left=np.exp(1j*w*duration)*np.eye(n)-Y[:,:n]
        z=solve(left,right,assume_a='gen')
        error=norm(left@z-right)/norm(right)
        result=self.ee@(z[:self.n]/self.scale[:self.n,None])
        return result,error
    def fixed(self,w):
        m,c,k,p=self.blocks(.0,0)
        return self.ee@solve(k+1j*w*c-w**2*m,p)
def response(rec):
    loc,nmode=rec
    with tempfile.TemporaryDirectory(dir=D)as td:
        _,obj,r=systems(N,Path(td),576,500,(6,8,10))
    k,d,w,psi,om=[float(loc[t])for t in ('k_kNm','d_kNsm','omega','azimuth','Omega')]
    i='PQ'.index(loc['path'])
    j=int(loc['quantity']=='stroke');b=int(loc['external'])
    y=obj.system[i][om]
    p=obj.sets[i]
    rotation=Rotation(y,p,r,k*1.e3,d*1.e3,nmode)
    load_vector=np.array([complex(float(loc['blade'+str(n)+'_re']),float(loc['blade'+str(n)+'_im']))for n in [1,2,3]])
    target=np.array([complex(float(loc['response_'+n+'_re']),float(loc['response_'+n+'_im']))for n in 'CLU'])
    transform=np.exp(1j*np.outer([0.,1.,2.],[0.,1.,-1.])*2*pi/3)/np.sqrt(3.)
    small=[]
    prior=None
    for steps in (96,192,384,768):
        rows,err=rotation.shoot(psi,w,b,steps)
        f=rows[j]
        rel=norm(f@transform-target)/norm(target)
        peak=norm(f)
        reach=f@load_vector
        small.append(dict(id=loc['id'],quantity=loc['quantity'],external=b,modes=nmode,steps=steps,carrier=w,azimuth=psi,
             reference=norm(target),gain=peak,applied_re=reach.real,applied_im=reach.imag,gain_change=abs(peak/norm(target)-1),
             row_error=rel,closure=err,**{t+str(z+1):val for z,g in enumerate(f)for t,val in [('re',g.real),('im',g.imag)]}))
        need(err<1e-8 and np.isfinite(rel),'Periodic closure')
        if prior is not None:
            step=norm(f-prior)/norm(f)
        prior=f.copy()
    print(loc['id'],loc['quantity'],nmode,'error',[round(t0['row_error'],12) for t0 in small],'step',step,flush=True)
    return small
def exact():
    with tempfile.TemporaryDirectory(dir=D)as td:
        _,obj,r=systems(N,Path(td),576,500,(6,8,10))
    ring=Rotation(obj.system[0][1.27],obj.sets[0],r,570000.,115000.,6,False)
    ref=ring.fixed(7.23)
    record=[]
    for steps in (24,48,96,192,384,768):
        z,defect=ring.shoot(.71,7.23,0,steps)
        rel=np.max(norm(z-ref,axis=1)/norm(ref,axis=1))
        print('Constant system',steps,rel,defect,flush=True)
        record.append(dict(steps=steps,error=rel,closure=defect))
    need(rel<1.e-8,'Constant harmonic reference')
    save('constant.csv',record)
def run(source,small=False):
    exact()
    p=source
    items=load(p/'combined_peaks.csv')
    checks=[q for q in load(p/'combined_limits.csv')if q['case']=='n576_H8_T500'and q['command']=='retain']
    tests=[]
    for q in checks:
        for key in ('elastic','stroke'):
            rec,=[v for v in items if v['quantity']==key and v['id']==q[key+'_id']]
            tests.append(rec)
    if small:tests=tests[:1]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        runs=list(pool.map(response,product(tests,(8,16))))
    save('integrations.csv',[q for group in runs for q in group])
if __name__=='__main__':run(Path(sys.argv[1]).resolve(),'--small'in sys.argv)
