from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import root
from cycle_check import BASE,independent_projection
CONFIG=json.loads((BASE/'config'/'study.json').read_text(encoding='utf-8'))

class Branch:
    def __init__(self):
        self.M,self.K,self.S,self.G,self.H,self.C=independent_projection()
        p=CONFIG['model']
        area=np.pi*(p['diameter_m']/2)**2
        self.b=p['beta_in']*p['beta_out']
        self.mc=p['cable_density']*area*61.5/6
        self.kc=p['E_Pa']*area/61.5
        self.MT=p['M_T_kg']; self.KT=p['K_T_N_m']; self.CT=p['C_T_N_s_m']
        self.mi=p['mi_kg']
        self.A=self.M+2*self.b*self.mc
    def loggain(self,r,x,y,w,om,side):

        v=np.asarray([w,w+2*om*side] if side else [w])
        B=self.mi*r+2*self.mc
        a=self.kc+self.mc*v*v
        Y=self.kc+1e5*x-B*v*v+1j*(1e5*y)*v
        Z=self.K+self.S*om**2+self.b*self.kc-self.A*v*v+1j*self.C*v-self.b*a*a/Y
        t=self.b*(a/Y)**2
        dZ=np.array([1e5*t,1e5*1j*v*t,-2*self.A*v+1j*self.C-4*v*self.b*self.mc*a/Y+t*(-2*B*v+1j*1e5*y)])
        if not side:
            g=1e6/abs(Z[0])
            grad=-(dZ[:,0]/Z[0]).real
        else:
            f=w+om*side
            T=self.KT-self.MT*f*f+1j*self.CT*f
            R=.75*self.H**2*f**4/T
            dR=R*(4/f+(2*self.MT*f-1j*self.CT)/T)
            L=np.diag(Z)-R
            u=np.linalg.solve(L,[1.,0.])
            tmp=dZ*u
            tmp[2,:]-=dR*u.sum()
            du=-np.linalg.solve(L,tmp.T)
            g=1e6*np.linalg.norm(u)
            grad=(u.conj()@du).real/(np.linalg.norm(u)**2)
        return np.log(g),grad
    def eq(self,a,side,kind):
        r,x,y,w1,w2=a
        g,j=self.loggain(r,x,y,w1,.75,0)
        h,k=self.loggain(r,x,y,w2,1.27,side)
        pair=j[0]*k[1]-j[1]*k[0]
        if kind=='contact':return np.array([j[1],j[2],k[2],g-h])
        if kind=='edge': return np.array([j[2],k[2],g-h])
        if kind=='release' or kind=='interior':return np.array([j[2],k[2],g-h,10*pair])
        return np.array([j[1],j[2]])
    def solve(self,side,name,r,x0):
        if name in ('contact','release'): full=lambda u: [u[0],0,*u[1:]]
        if name=='edge':full=lambda u:[r,0,*u]
        if name=='interior':full=lambda u:[r,*u]
        if name=='solo':full=lambda u:[r,0,*u,7.4]
        fit=root(lambda u:self.eq(full(u),side,name),x0,tol=1e-11)
        err=max(abs(fit.fun))
        if not np.isfinite(err) or err>1e-7:raise RuntimeError((side,name,r,fit.x,err))
        return np.array(full(fit.x)),err
    def branch(self,side,ratios):
        a,ea=self.solve(side,'contact',0,[1.04,1.32,6.58,7.43])
        b,eb=self.solve(side,'release',0,[1.05,1.30,6.56,7.44])
        assert a[0]<=b[0] and a[-1]-a[-2]>.1 and b[-1]-b[-2]>.1
        critical=[]
        for kind,v,err in [(1,a,ea),(2,b,eb)]:
            gain,j=self.loggain(*v[:4],.75,0)
            critical.append([side+1,kind,*v,np.exp(gain),err])
        out=[]
        for r in ratios:
            if r<a[0]:
                v,err=self.solve(side,'solo',r,[1.4,6.6])
                seg=1
            elif r<b[0]:
                v,err=self.solve(side,'edge',r,((a+b)*.5)[2:])
                seg=2
            else:
                guess=b[1:].copy()
                guess[0]=(r-b[0])*40.8;guess[1]+=(r-b[0])*.6
                v,err=self.solve(side,'interior',r,guess)
                seg=3
            r,x,y,w,z=v
            g,j=self.loggain(r,x,y,w,.75,0)
            h,k=self.loggain(r,x,y,z,1.27,side)
            if seg==1:
                weight=1.
            elif seg==2:
                weight=k[1]/(k[1]-j[1])
            else:
                weight=k[0]/(k[0]-j[0])
            J=weight*j+(1-weight)*k
            assert 0<=x<=5 and .8<=y<=2.1 and -1e-7<=weight<=1+1e-7 and J[0]>-1e-6
            out.append([side+1,r,seg,x*1e5,y*1e5,w,z if seg>1 else np.nan,np.exp(g),np.exp(h) if seg>1 else np.nan,weight,J[0],J[1],err])
        return critical,out
def run(folder,smoke=False):
    folder=Path(folder)
    mdl=Branch()
    ls=CONFIG['nonprimary']['continuation']
    vals=np.linspace(ls[0],ls[1],round((ls[1]-ls[0])/ls[2])+1)
    if not smoke:
        vals=np.unique(np.round(np.r_[vals,np.linspace(1.035,1.052,69)],10))
    critical=[];output=[]
    for h in [0,1]:
        a,b=mdl.branch(h,vals[::38] if smoke else vals)
        print('active transitions',h,np.asarray(a)[:,2:7],flush=True)
        critical.extend(a);output.extend(b)
    np.savetxt(folder/'transition.csv',critical,fmt='%.17g',delimiter=',',comments='',header='method,transition,ratio,k_scaled,d_scaled,omega1,omega2,gain,residual')
    np.savetxt(folder/'stationary.csv',output,fmt='%.17g',delimiter=',',comments='',header='method,ratio,region,k,d,omega1,omega2,peak1,peak2,weight,k_slope,d_slope,residual')
if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else BASE/'results','--smoke' in sys.argv)

