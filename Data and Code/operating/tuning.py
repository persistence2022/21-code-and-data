from port_basis import *
from model import limits,sr
from operator_check import iterative
from setting_limits import Mapped,replay
class Speed:
    def __init__(self,tr,sect):
        self.t=tr;self.s=sect;self.p=tr.p;self.om=tr.Om
    @lru_cache(None)
    def pick(self,w):
        return self.t.kernel(w,self.s)
class CutSet:
    def __init__(self,keys):
        self.keys=keys
        self.c=np.array([a.p.kc for a,w in keys])[:,None]
        self.m=np.array([a.p.mc for a,w in keys])[:,None]
        self.inertia=np.array([a.t.inert for a,w in keys])[:,None]
        self.u,self.v,self.nu=map(np.array,zip(*(a.pick(w)for a,w in keys)))
        self.sq=self.nu**2
        self.coupl=(self.c+self.m*self.sq)**2
        self.un=self.c-2*self.m*self.sq
        self.id=np.eye(self.u.shape[1])
    def g(self,kd,mode,gradient=False,mass=0.):
        k,d=kd
        B=1000*(k+1j*d*self.nu)+self.c-(self.inertia*(1.+1.e-6*mass)+2*self.m)*self.sq
        Z=self.un-self.coupl/B
        L=self.id+Z[:,:,None]*self.v[:,:,2:]
        force=np.linalg.solve(L,-Z[:,:,None]*self.v[:,:,mode:mode+1])
        tip=self.u[:,:,mode:mode+1]+self.u[:,:,2:]@force
        g=np.linalg.norm(tip,axis=(1,2))
        if not gradient:return g
        slope=1000*self.coupl/B**2
        dv=self.v[:,:,mode:mode+1]+self.v[:,:,2:]@force
        ds=slope[:,:,None]*dv
        df=np.linalg.solve(L,-np.concatenate([ds,ds*(1j*self.nu)[:,:,None]],axis=2))
        dg=(tip.conj()*(self.u[:,:,2:]@df)).real.sum(axis=1)/g[:,None]
        return g,dg
class Case:
    def __init__(self,l,count):
        self.L=l
        self.w=np.linspace(5.,9.,count)
        self.cuts=CutSet([(s,w)for s in l for w in self.w])
    def peaks(self,kd,mode):
        g=self.cuts.g(kd,mode).reshape(len(self.L),-1)
        peaks=[]
        for s,r in zip(self.L,g):
            local=np.flatnonzero((r[1:-1]>=r[2:])&(r[1:-1]>r[:-2]))+1
            hits=[(r[ix],s,self.w[ix])for ix in (0,-1)]
            for ix in local:
                if r[ix]<.94*np.max(g):continue
                hit=minimize_scalar(lambda w:-CutSet([(s,w)]).g(kd,mode)[0],bounds=(self.w[ix-1],self.w[ix+1]),method='bounded',options={'xatol':1e-10})
                hits.append((-hit.fun,s,hit.x))
            peaks+=hits
        return sorted(peaks,reverse=True,key=lambda t:t[0])
def optimise(cases,den,mode,init,lab):
    x=np.array(init)
    samples=[]
    ratios=[]
    for step in range(25):
        outcomes=[c.peaks(x,mode)for c in cases]
        active=[r[0][0]/b for r,b in zip(outcomes,den)]
        for out,b in zip(outcomes,den):
            for g,s,w in out:
                if g/b>=max(active)*.983:
                    samples.append((s,w));ratios.append(b)
        cut=CutSet(samples)
        scale=np.array(ratios)
        cur=max(active)
        def cons(zz):
            f=cut.g(zz[:2],mode)
            return (zz[2]-1000*(f/scale-1))
        def jac(zz):
            f,dg=cut.g(zz[:2],mode,True)
            return np.column_stack([-1000*dg/scale[:,None],np.ones(len(f))])
        sol=minimize(lambda z:z[2],[*x,1000*(cur-1)],jac=lambda z:np.array([0.,0.,1.]),method='SLSQP',bounds=[(0,2000),(80,210),(-100.,500.)],constraints={'type':'ineq','fun':cons,'jac':jac},options={'maxiter':60,'ftol':1e-12})
        gap=cur-(1+sol.fun*.001)
        if abs(gap)<3.e-10 or step==24:break
        x=sol.x[:2].copy()
    need(abs(gap)<1.e-8,("Exchange gap",gap))
    return x,cur,outcomes,gap,step+1

class Port(limits.Point):

    def __init__(self,y,p,U,w,j,r,external):
        ks=ds=1.
        n=y.orders;v=w+y.om*n
        self.eye=np.eye(y.L);self.n=y.L
        A=(abs(n[:,None]-n)==1).astype(float)[:,(n+[0,1,-1][j])%3==0]
        R=sr.rfac(p,v[(n+[0,1,-1][j])%3==0])
        T=U[:,2::3]@A
        W=U+T@np.linalg.solve(np.eye(len(R))-R[:,None]*(A.T@T[2::3]),R[:,None]*(A.T@U[2::3]))
        J=np.kron(self.eye,[0.,limits.beta/y.b["rest_slope"],0.])
        f=np.zeros(3*y.L,complex)
        f[3*y.N]=1.
        if j and external:
            nu=w-(1 if j==1 else -1)*y.om
            target=-1 if j==1 else 1
            f[2::3]=.75*nu**2*(abs(n-target)==1)/(p.KT-p.MT*nu**2+1j*p.CT*nu)
        g=J@W@f
        b=W[::3]@f
        A=J@W@J.T;B=W[::3]@J.T
        h=p.kc-2*p.mc*v**2;s=p.kc+p.mc*v**2
        to=np.linalg.solve(self.eye+A*h,np.column_stack([g,A*s]))
        t=to[:,0];q=to[:,1:]
        self.a=1e6*(b-B@(h*t))
        self.H=1e6*(B*s-(B*h)@q)
        self.h=s*t/(1000*ks)
        self.B=(np.diag(p.kc-(r*p.mi+2*p.mc)*v**2)-s[:,None]*q)/(1000*ks)
        self.v=v*ds/ks

