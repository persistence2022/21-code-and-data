from pathlib import Path
import sys
import numpy as np
from scipy.optimize import root
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'resolution'))
from model import basis,table,records,save,mm,NS,mechanics
from locked import Locked
from pairs import beta,TIP,Library,profile,quadrature

class Family:
    def __init__(self,home,n,integral=True,sp=None):
        self.n=n
        self.s=s=basis(5,n)if sp is None else sp
        self.integral=integral
        self.tag='integral'if integral else 'discrete'
        self.old=table(home/'anchor_results'/'selection','winner')[0]
        self.core=z=Locked(s,self.old,integral)
        self.x=z.z
        self.lengths=np.diff(z.z)

        self.B=z.B
        self.R=z.R
        self.K=.5*(z.K+z.K.T)
        self.J=s.t@s.a['M']@z.P
        self.eta=z.H[:,0]
        self.T=z.tip
        self.Q=z.Q
        self.V=z.H[:,1:]
        self.D=np.diff(np.eye(8),axis=0)/self.lengths[:,None]
        self.sc=np.array([50.,64.,3.e6,6.4e7,1.])
        self.cut=np.unique(np.r_[self.x,z.lib.full])
        self.chord=mechanics.routes.chord(self.cut)
        self.target=beta
        self.U=self.Q@self.V
        self.q=self.Q@self.eta
        self.pt=self.Q@self.T
        self.dx=np.zeros((7,5))
        self.dx[-1,0]=-1./self.lengths[-1]
        self.dx[:,1:]=self.D@self.V
        self.dm=np.zeros((14,5));self.dm[:,0]=self.q
        self.dv=np.zeros((14,5));self.dv[:,1:]=self.U
        self.seed=np.array([.755,-.59,.61,-.46,.26])
    def state(self,y,a):
        h=y[0];u=y[1:]
        W=self.dx.copy();W[:,1:]*=a
        t=(W@y+self.D@self.T).repeat(2)
        c=(1.+t*t)**(-.5)
        m=h*self.q+self.pt;v=self.U@u
        w=c*m;r=c*v
        dc=-(t*c**3)[:,None]*W.repeat(2,axis=0)
        wm=c[:,None]*self.dm+m[:,None]*dc
        rv=c[:,None]*self.dv+v[:,None]*dc
        f=np.array([self.B@w-beta,self.B@r,self.R@r,w@self.K@r,u@u-1.])
        jl=np.stack([self.B@wm,self.B@rv,self.R@rv,
           r@self.K@wm+w@self.K@rv,np.r_[0.,2*u]])
        return f*self.sc,jl*self.sc[:,None],w,r
    def point(self,a):
        sol=root(lambda z:self.state(z,a)[:2],self.seed,jac=True,tol=1.e-12)
        y=sol.x
        f,j,m,r=self.state(y,a)
        if max(abs(f))>1.e-11 or y[2]<=0.:raise ArithmeticError((a,sol.message,f))
        offsets=self.eta[None,:]*y[0]+self.T[None,:]+(self.V@y[1:])[None,:]*np.array([a,-a])[:,None]
        length=np.hypot(np.diff(offsets),self.lengths)
        frac=max((np.interp(self.cut,self.x,e)/self.chord).max()for e in offsets)
        angle=np.rad2deg(np.arctan(abs(np.diff(offsets)/self.lengths).max()))
        assert offsets.min()>0 and frac<.5 and angle<15 and max(abs(length[0]-length[1]))<1.e-12
        sv=np.linalg.svd(j,compute_uv=False)
        A=m@self.K@m+a*a*(r@self.K@r)
        dist=2.*a*np.sqrt(r@self.K@r/A)
        stat=dict(metric=self.tag,n_el=48*self.n,amplitude_m=a,mean_m=y[0],
                 **{f'u{i}':y[i]for i in range(1,5)},beta=self.B@m,self_nm_N=A*1.e9,
                 cross_nm_N=self.R@m*1.e9,dist=dist,scaled_residual=max(abs(f)),
                 length_m=length[0].sum(),min_m=offsets.min(),max_fraction=frac,max_angle_deg=angle,
                 singular_min=sv[-1],condition=sv[0]/sv[-1],
                 moment_per_m_nm_s2_per_N_m=2.e9*(self.J@r),
                 moment_nm_s2_N=2.e9*a*(self.J@r))
        return NS(y=y,a=a,e=offsets,m=m,r=r,j=j,f=f,stat=stat)
    def assemble(self,a):
        q=self.point(a);s=self.s;stage='refined'if self.n==12 else'primary'
        paths=[profile(s,self.core,v,i,stage)for i,v in enumerate(q.e)]
        q.stat.update(gauss12_vs_48=0.,gauss24_vs_48=0.)
        x=np.unique(np.r_[s.st,self.x])
        zg,wg=np.polynomial.legendre.leggauss(48)
        span=.5*np.diff(x)
        xi=x[:-1,None]+span[:,None]*(1+zg)
        weight=wg*span[:,None]/np.interp(xi,s.st,s.EI)
        for i,u in enumerate(paths):
            r=u['record']
            assert abs(r['beta']/beta-1)<1.e-10
            assert abs(r['path_m']-q.stat['length_m'])<1.e-10
            ph=self.core.P@(q.m+(1-2*i)*a*q.r)
            assert np.linalg.norm(u['coord']-ph)<1.e-11*np.linalg.norm(ph)
            xx,yy=quadrature(s,self.x,q.e[i])
            arm=np.interp(xi,self.x,q.e[i])/np.hypot(1.,(np.diff(q.e[i])/self.lengths)[np.searchsorted(self.x,xi)-1])
            zz=np.array([np.sum(weight*arm**2),np.sum(weight*arm*(s.L-xi))])
            for order,obs in [(12,xx),(24,yy)]:
                key='gauss%d_vs_48'%order
                q.stat[key]=max(q.stat[key],max(abs(obs/zz-1)))
            assert q.stat['gauss24_vs_48']<1.e-10
            check=yy if self.integral else np.array([r['Caa'],r['Cta']])
            assert max(abs(check*1.e9/np.array([q.stat['self_nm_N'],q.stat['cross_nm_N']])-1))<1.e-10
        return NS(s=s,x=self.x,name='paired_%04d'%round(a*1000),variant=stage,div=s.div,b=s.b,paths=paths),q
    def verify(self,a):
        point,q=self.assemble(a)
        y=q.y

        cs=np.array([self.state(y+1j*1.e-11*z,a)[0].imag/1.e-11 for z in np.eye(5)]).T
        jacerr=np.max(abs(cs-q.j))
        assert jacerr<5.e-11
        s=self.s

        g=point.paths[0]['coord']-point.paths[1]['coord']
        mass=1.e9*((s.U@s.t)@(s.b['M']@(s.U@g)))

        delta=1.e-6
        resp=np.linalg.solve(np.eye(len(g))+1j*delta*s.a['M'],g)
        cs_m=-1.e9*(s.t@resp).imag/delta
        delta1=abs(mass-q.stat['moment_nm_s2_N'])
        delta2=abs(cs_m-mass)
        assert max(delta1,delta2)<1.e-9,(mass,cs_m)
        return dict(**q.stat,jacobian_error=jacerr,nodal_moment_nm_s2_N=mass,
                    complex_step_nm_s2_N=cs_m,nodal_error=delta1,derivative_error=delta2)

def test(home,dest):
    rows=[]
    for n in [8,12]:
        s=basis(5,n)
        for kind in (True,False):
            model=Family(home,n,kind,s)
            for a in [0.,.60,1.2]:
                r=model.verify(a);rows.append(r)
                if a==1.2 and (kind or n==12):
                    stage='primary'if n==8 else'refined'
                    sub=home/'anchor_results'/('locked'if kind else'discrete')/stage
                    e=np.array([float(u['e_m'])for u in records(sub/'geometry.csv')]).reshape(2,8)
                    assert np.max(abs(e-model.point(a).e))<1.e-10
    save(dest,'module_checks',rows)
    print('Derivative, independent mass, geometry and contact checks',len(rows),
          max(r['derivative_error']for r in rows),max(r['jacobian_error']for r in rows),flush=True)
if __name__=='__main__':
    test(Path(sys.argv[1]),Path(sys.argv[2]))
