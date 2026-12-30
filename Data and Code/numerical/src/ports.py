import sys,time
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,solve_banded
from scipy.integrate import quad
from scipy.sparse import diags
from modal_check import assemble,BASE,c,ref,cfg

beta=np.sqrt(c['beta_in']*c['beta_out'])
area=np.pi*(c['diameter_m']/2)**2
mc=c['cable_density']*area*61.5/6
kc=c['E_Pa']*area/61.5
def assemble_rotor(div):
    M,K,S,G,H,L,poly=assemble(div,raw_output=True)
    raw,U=eigh(M.toarray(),K.toarray(),subset_by_index=[M.shape[0]-1,M.shape[0]-1])

    tipder=U[-1,0]/U[-2,0]
    return dict(div=div,M=M,K=K,S=S,G=G,H=H,L=L,rest_slope=tipder,poly=poly,alpha=2*c['zeta5']/np.sqrt(raw[0]),bare=1/np.sqrt(raw[0]))
def ports(b,path):
    e=np.zeros_like(b['H']);e[-2]=1
    a=np.zeros_like(e)
    if path in (1,3):
        arm=beta/b['rest_slope' if path==1 else 'poly']
        a[-1]=arm
    elif path==2:
        arm=beta*b['L']
        a[-2]=beta
    else:raise ValueError(path)
    return np.column_stack([e,a,b['H']]),arm

def band(A):

    n=len(A)
    ab=np.zeros((7,n))
    for k in range(-3,4):
        x=A.diagonal(k)
        ab[3-k,max(k,0):max(k,0)+len(x)]=x
    return ab

class Dynamic:
    def __init__(self,blade,om):
        self.b=blade;self.om=om
        self.M=blade['M'].toarray()
        self.K=(blade['K']+om**2*blade['S']).toarray()
        mu,U=eigh(self.M,self.K,driver='gvd')
        assert mu.min()>0
        self.lam=1/mu[::-1]
        self.U=U[:,::-1]*np.sqrt(self.lam)
        self.alpha=blade['alpha']
        self.Kb=band(self.K); self.Mb=band(self.M)
    def make(self,path):
        L,arm=ports(self.b,path)
        self.L=L
        self.arm=arm
        self.P=self.U.T@L
        self.prod=np.einsum('ij,ik->ijk',self.P,self.P).reshape(len(self.P),9)
        self.F0=(self.prod[1:].T@(1/self.lam[1:])).reshape(3,3)
        self.F1=(self.prod[1:].T@(1/self.lam[1:]**2)).reshape(3,3)
        self.static=(self.prod.T@(1/self.lam)).reshape(3,3)
        return self
    def freq(self,v,method):
        v=np.asarray(v,dtype=float).ravel()
        z=v*v-1j*self.alpha*v
        n={1:1,2:8,3:1,4:1,5:len(self.lam)}[method]
        F=((1/(self.lam[None,:n]-z[:,None]))@self.prod[:n]).reshape(len(z),3,3)
        if method in (3,4):F+=self.F0
        if method==4:F+=z[:,None,None]*self.F1
        return F
    def direct(self,v):
        z=v*v-1j*self.alpha*v
        return self.L.T@solve_banded((3,3),self.Kb-z*self.Mb,self.L,check_finite=False)
    def checks(self,method,grid):

        z=grid**2-1j*grid*self.alpha
        eta=abs(z)/self.lam[1]
        assert max(eta)<1
        scale=np.sqrt(np.outer(self.F0.diagonal(),self.F0.diagonal()))
        err=abs(self.freq(grid,method)-self.freq(grid,5))/scale
        th=(eta**(method-2)/(1-eta))[:,None,None]
        mask=eta>.002
        return [max(eta),err.max(),th.max(),np.max((err/th)[mask])]
    def carrier(self,w,method):

        w=np.atleast_1d(w)
        z=np.array([w,w-2*self.om,w+2*self.om])
        b=self.freq(z,method).reshape(3,len(w),3,3)
        t=w[:,None]+self.om*np.array([-1.,1.])
        R=.75*t**4/(c['K_T_N_m']-c['M_T_kg']*t*t+1j*c['C_T_N_s_m']*t)
        return z,b,R

def act(v,mi,k,d):
    return kc-2*mc*v**2-(kc+mc*v**2)**2/(kc+k-(mi+2*mc)*v**2+1j*d*v)
def channel(pre,mi,k,d):

    z,B,R=pre
    k=np.asarray(k);d=np.asarray(d)
    if k.ndim==2:
        B=B[:,:,None,:,:];R=R[:,None,:]
        z=z[:,:,None]
    a=act(z,mi,k,d)
    fac=a/(1+a*B[...,1,1])
    u=B[...,0,0]-fac*B[...,0,1]**2
    x=B[...,0,2]-fac*B[...,0,1]*B[...,1,2]
    h=B[...,2,2]-fac*B[...,1,2]**2
    yy=R*x[0][...,None]/(1-R*(h[0][...,None]+np.moveaxis(h[1:],0,-1)))
    a0=u[0][...,None]+x[0][...,None]*yy
    a2=np.moveaxis(x[1:],0,-1)*yy
    return 1e6*np.concatenate([abs(u[0])[...,None],np.sqrt(abs(a0)**2+abs(a2)**2)],axis=-1)

def refine(fun,w,D,g):
    nv,nc=g.shape[1:]
    g2=g.reshape(len(w),-1)
    peak=np.max(g2,axis=0);at=w[np.argmax(g2,axis=0)]
    i,j=np.where((g2[1:-1]>g2[:-2])&(g2[1:-1]>=g2[2:]))
    m=j//nc;t=j%nc
    k,d=D[m].T
    sub=lambda x:fun(x,k,d)[np.arange(len(t)),t]
    x=w[i]; y=w[i+2]

    r=(np.sqrt(5)-1)/2
    u=y-r*(y-x);v=x+r*(y-x)
    a=sub(u);b=sub(v)
    for _ in range(16):
        go=a<b;x=np.where(go,u,x);y=np.where(go,y,v)
        u=y-r*(y-x);v=x+r*(y-x)
        value=sub(np.where(go,v,u))
        a,b=np.where(go,b,value),np.where(go,value,a)
    z=(x+y)/2;val=sub(z)
    for jj,q,h in zip(j,val,z):
        if q>peak[jj]:peak[jj]=q;at[jj]=h
    return peak.reshape(nv,nc),at.reshape(nv,nc)

def scan(F,method,ratio,D,step):
    mi=c['mi_kg']*ratio
    w=np.linspace(5.,9.,round(4/step)+1)
    fun=lambda v,k,d:channel(F.carrier(v,method),mi,k,d)
    g=fun(w,D[:,0][None,:],D[:,1][None,:])
    return refine(fun,w,D,g)

def physical(blade,path,om,mi,k,d,w,r):

    L,_=ports(blade,path); m=len(L); e,a,h=L.T
    freq=[w] if r==0 else [w,w+2*om*r]
    n=m+1
    size=n*len(freq)+int(r!=0)
    A=np.zeros((size,size),dtype=complex)
    v0=w+om*r
    if r:A[-1,-1]=c['K_T_N_m']-c['M_T_kg']*v0*v0+1j*c['C_T_N_s_m']*v0
    for ix,v in enumerate(freq):
        b=slice(ix*n,ix*n+m);q=ix*n+m
        A[b,b]=(blade['K']+om**2*blade['S']-(v*v-1j*v*blade['alpha'])*blade['M']).toarray()+(kc-2*mc*v*v)*np.outer(a,a)
        A[b,q]=A[q,b]=-(kc+mc*v*v)*a
        A[q,q]=kc+k-(mi+2*mc)*v*v+1j*d*v
        if r:A[b,-1]=A[-1,b]=-np.sqrt(3)*v0*v0/2*h
    rhs=np.zeros(size);rhs[:m]=e
    u=np.linalg.solve(A,rhs)
    return 1e6*np.linalg.norm([e@u[j*n:j*n+m] for j in range(len(freq))])
def static_integral(blade,path):
    p=np.loadtxt(BASE/'input'/'blade5.csv',delimiter=',',skiprows=1)
    x=p[:,0];EI=p[:,2];arm=ports(blade,path)[1]
    def g(r):
        l=x[-1]-r
        return (arm*l/blade['L'] if path==2 else arm)**2/np.interp(r,x,EI)
    return quad(g,x[0],x[-1],points=x[1:-1],limit=180,epsabs=1e-19,epsrel=5e-12)[0]

def test():
    b=assemble_rotor(2)
    f=Dynamic(b,1.27)
    for path in [1,2]:
        f.make(path)
        om=f.om;mi=c['mi_kg']*1.07;k=127740.;d=130492.;w=7.45
        a=channel(f.carrier([w],5),mi,k,d)[0]
        ans=np.array([physical(b,path,om,mi,k,d,w,r) for r in (0,-1,1)])
        print('complete vs direct',path,a,ans,'err',max(abs(a/ans-1)),flush=True)
        assert max(abs(a/ans-1))<1e-5
        assert f.checks(3,np.linspace(2.46,11.54,241))[-1]<1.000001
        assert f.checks(4,np.linspace(2.46,11.54,241))[-1]<1.000001
    ff=Dynamic(b,0)
    for path in [1,2]:
        ff.make(path)
        assert abs(ff.P[0,1]/ff.P[0,0]-beta)<1e-8
        print('static',path,ff.static[1,1],static_integral(b,path),flush=True)

def write(folder,name,headers,values):
    np.savetxt(folder/(name+'.csv'),values,fmt='%.17g',delimiter=',',comments='',header=headers)

def run(folder,smoke=False):
    folder=Path(folder)
    library=np.loadtxt(BASE/'input'/'candidates.csv',delimiter=',',skiprows=1)
    R=ref['inertance_ratio'];S=ref['speeds_rad_s']
    if smoke:
        library=library[[18,43,59]];R=[1.07];S=[1.27]
    D=library[:,1:]
    output=[];diag=[];bounds=[];check=[];curves=[];physical_check=[];basis=[]
    for div in ([2] if smoke else [2,4,8]):
        blade=assemble_rotor(div)
        for om in [0,*S]:
            t0=time.perf_counter()
            F=Dynamic(blade,om)
            for path in ([1,2,3] if not smoke else [1,2]):
                F.make(path)
                b1=F.P[0,1]/F.P[0,0]
                stat=F.static[1,1]
                first=stat-F.F0[1,1]
                analytic=static_integral(blade,path) if om==0 else np.nan
                diag.append([div,om,path,F.arm,b1,F.alpha,np.sqrt(F.lam[0]),np.sqrt(F.lam[1]),stat,first,F.F0[1,1],kc*F.F0[1,1],F.F1[1,1],analytic])
                if om==0 and path in (1,2):
                    frac=np.cumsum(F.P[:,1]**2/F.lam)/stat
                    for j in range(len(frac)):
                        basis.append([div,path,j+1,np.sqrt(F.lam[j]),frac[j],F.P[j,1]**2/F.lam[j]/stat])
                if om==0: continue
                for w in [2.46,5.,6.55,6.9,7.,7.45,9.,11.54]:
                    y=F.freq([w],5)[0];z=F.direct(w)
                    scale=np.sqrt(np.outer(F.static.diagonal(),F.static.diagonal()))
                    check.append([div,om,path,w,np.linalg.norm(y-z)/np.linalg.norm(z),np.max(abs(y-z)/scale)])
                for method in [3,4]:
                    bounds.append([div,om,path,method,*F.checks(method,np.linspace(2.46,11.54,909))])
                if path==3 and div!=4: continue
                if div==2 and not smoke:methods=[5]
                elif div==8:methods=[5]
                else:methods=[1,2,3,4,5]
                for method in methods:
                    steps=[.005]
                    if method==5 and div==4 and path!=3:steps=[.005,.0025]
                    for step in steps:
                        for ratio in R:
                            z,at=scan(F,method,ratio,D,step)
                            modes=z.argmax(axis=1)
                            for j,yy in enumerate(z):
                                output.append([div,om,path,method,ratio,step,*library[j],*yy,*at[j],max(yy),modes[j]+1])
                            if div==4 and path in (1,2) and step==.005 and method==5 and ratio in (1.,1.07,1.14):
                                idx=z.max(axis=1).argmin();r=modes[idx]
                                mi=ratio*c['mi_kg'];k,d=D[idx]
                                direct=physical(blade,path,om,mi,k,d,at[idx,r],[0,-1,1][r])
                                physical_check.append([div,om,path,ratio,library[idx,0],r+1,at[idx,r],z[idx,r],direct,abs(z[idx,r]/direct-1)])
                    if om==1.27 and div==4 and path in (1,2):
                        w=np.linspace(5,9,801)
                        k,d=127740.,130492.
                        g=channel(F.carrier(w,method),1.07*c['mi_kg'],k,d)
                        curves.extend(np.c_[np.tile([div,om,path,method,1.07,k,d],(len(w),1)),w,g,g.max(axis=1)])
            print('ports',div,om,'rows',len(output),'s',round(time.perf_counter()-t0,2),flush=True)
    write(folder,'ports_grid','subdivision,Omega,path,model,ratio,step,id,k,d,collective,lower,upper,omega_C,omega_L,omega_U,worst,mode',output)
    write(folder,'ports_static','subdivision,Omega,path,arm,beta,alpha,w1,w2,total,first,residual,loading,moment,integral',diag)
    write(folder,'ports_basis','subdivision,path,modes,omega,fraction,weight',basis)
    write(folder,'ports_bounds','subdivision,Omega,path,model,eta,scaled_remainder,envelope,max_bound_ratio',bounds)
    write(folder,'ports_direct','subdivision,Omega,path,omega,rel_norm,scaled_abs',check)
    if physical_check:write(folder,'ports_physical','subdivision,Omega,path,ratio,id,mode,omega,condensed,direct,relative_error',physical_check)
    if curves:write(folder,'ports_curves','subdivision,Omega,path,model,ratio,k,d,omega,collective,lower,upper,worst',curves)
    assert np.max(np.asarray(bounds)[:,-1])<1.000001
    assert np.max(np.asarray(check)[:,4])<5e-4
    if physical_check:assert np.max(np.asarray(physical_check)[:,-1])<1e-4
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:run(sys.argv[1] if len(sys.argv)>1 else BASE/'results','--smoke' in sys.argv)
