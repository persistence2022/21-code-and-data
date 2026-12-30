from pathlib import Path
import sys, csv
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import PPoly
from scipy.linalg import eigvals
from scipy.linalg import solve
from numpy.polynomial import Polynomial

BASE = Path(__file__).resolve().parents[1]
def independent_projection():
    radius,mu,ei,_,_=np.loadtxt(BASE/'input'/'blade5.csv',delimiter=',',skiprows=1).T
    L=radius[-1]-radius[0]
    mu=mu*1.04536
    pp=Polynomial([0.,0.,.3627,2.5337,-3.5772,2.3760,-.6952])
    phi=pp(Polynomial([-radius[0]/L,1/L]))
    slope,curv=phi.deriv(),phi.deriv(2)
    rho=PPoly(np.array([np.diff(mu)/np.diff(radius),mu[:-1]]),radius)
    weight=PPoly(np.array([rho.c[0],mu[:-1]+rho.c[0]*radius[:-1],mu[:-1]*radius[:-1]]),radius)
    def integral(fun):
        return quad(fun,radius[0],radius[-1],points=radius[1:-1],epsrel=1e-11,limit=200)[0]
    H=integral(lambda x:rho(x)*phi(x))
    M=integral(lambda x:rho(x)*phi(x)**2)
    K=integral(lambda x:np.interp(x,radius,ei)*curv(x)**2)
    R=integral(lambda x:slope(x)**2*weight.integrate(x,radius[-1]))
    G=9.81*integral(lambda x:slope(x)**2*rho.integrate(x,radius[-1]))
    return M,K,R-M,G,H,0.00954930*np.sqrt(M*K)

def matrices(p,Omega,mi,k,d,theta,offset=(0,0,0),hetero=(0,0,0)):
    M,K,S,G,H,C=p
    beta1,beta2=.047291655534648,.009559727689317
    mc=7850*np.pi*.02**2*61.5/6
    kc=210e9*np.pi*.02**2/61.5
    psi=theta+np.arange(3)*2*np.pi/3
    mm=np.zeros((7,7));cc=mm.copy();kk=mm.copy()
    for j in range(3):
        i=4+j
        mm[j,j]=M+2*beta1*beta2*mc
        mm[j,i]=beta2*mc
        mm[i,j]=beta1*mc
        mm[i,i]=2*mc+mi
        mm[3,j]=mm[j,3]=H*np.cos(psi[j])
        cc[j,j]=C
        cc[i,i]=d
        cc[3,j]=-2*H*Omega*np.sin(psi[j])
        kk[j,j]=K*(1+hetero[j])+S*Omega**2-G*np.cos(psi[j])+beta1*beta2*kc
        kk[j,i]=-beta2*kc
        kk[i,j]=-beta1*kc
        kk[i,i]=kc+k*(1+offset[j])
        kk[3,j]=-H*Omega**2*np.cos(psi[j])
    mm[3,3],cc[3,3],kk[3,3]=403748.,17238.2,1839990.
    return mm,cc,kk

def cycle(p,Omega,mi,k,d,w,sector,ns=512,rtol=2e-10,change=(0,0,0),direction=None):
    T=2*np.pi/Omega
    force=np.zeros(7,dtype=complex)
    force[:3]=1e5*np.exp(2j*np.pi/3*sector*np.arange(3))/np.sqrt(3)
    if direction is not None: force[:3]=1e5*np.asarray(direction)
    raw=np.hstack((np.eye(14,dtype=complex),np.zeros((14,1))))
    def rhs(t,x):
        mm,cc,kk=matrices(p,Omega,mi,k,d,t*Omega,hetero=change)
        z=x.reshape(14,-1)
        b=-kk@z[:7]-cc@z[7:]
        b[:,-1]+=force*np.exp(1j*w*t)
        return np.vstack((z[7:],np.linalg.solve(mm,b))).ravel()
    out=solve_ivp(rhs,(0,T),raw.ravel(),rtol=rtol,atol=rtol*1e-2,method='DOP853',t_eval=np.linspace(0,T,ns+1))
    assert out.success
    sol=out.y.T.reshape(-1,14,15)
    phi=sol[-1,:,:14]
    A=np.eye(14)*np.exp(1j*w*T)-phi
    x0=np.linalg.solve(A,sol[-1,:,-1])
    z=sol[:,:,:14]@x0+sol[:,:,-1]
    residual=np.linalg.norm(z[-1]-np.exp(1j*w*T)*z[0])/np.linalg.norm(z[0])
    q=z[:-1,:3]/1e5
    gain=np.sqrt(np.mean(np.sum(abs(q)**2,axis=1)))*1e6
    spectrum=np.fft.fft(q*np.exp(-1j*w*out.t[:-1,None]),axis=0)/ns
    tail=np.linalg.norm(spectrum[9:-8])/np.linalg.norm(spectrum)
    return gain,max(abs(eigvals(phi))),np.linalg.cond(A),residual,tail,out.nfev

def direct(p,Omega,mi,k,d,w,N=6,hetero=(0,0,0),matrix=False,derivative=None):
    h=2*N+1
    bands=np.arange(-N,N+1)
    M,C,K=np.fft.fft(np.array([matrices(p,Omega,mi,k,d,2*np.pi*j/5,hetero=hetero) for j in range(5)]),axis=0).transpose(1,0,2,3)/5
    A=np.zeros((h*7,h*7),complex)
    rhs=np.zeros((h*7,3),complex)
    rhs[7*N:7*N+3,:]=np.eye(3)
    for l,v in enumerate(w+Omega*bands):
        for n in (-1,0,1):
            r=l+n
            if 0<=r<h:
                A[r*7:r*7+7,l*7:l*7+7]=-v*v*M[n]+1j*v*C[n]+K[n]
    sol=solve(A,rhs)
    q=sol.reshape(h,7,3)[:,:3,:].reshape(-1,3)
    F=np.exp(2j*np.pi/3*np.outer(np.arange(3),[0,1,-1]))/np.sqrt(3)
    if derivative is not None:
        A1=np.tile(np.r_[np.asarray(derivative)*p[1],np.zeros(4)],h)
        dx=solve(A,-A1[:,None]*sol)
        return q*1e6,dx.reshape(h,7,3)[:,:3,:].reshape(-1,3)*1e6
    if matrix: return q*1e6
    T=q@F
    gram=T.conj().T@T
    cross=np.linalg.norm(gram-np.diag(gram.diagonal()))/np.linalg.norm(gram)
    gains=np.linalg.norm(T,axis=0)*1e6
    return np.linalg.norm(q,2)*1e6,max(gains),cross,gains

def run(folder):
    p=independent_projection()
    folder=Path(folder)
    rows=list(csv.DictReader((folder/'grid_fine.csv').open(encoding='utf8')))
    tests=[]
    asym=[]
    for ratio,ids in [(.95,[61]),(1,[60,27]),(1.07,[19,20,28]),(1.14,[43,44,52])]:
        for idx in ids:
            batch=[v for v in rows if float(v['ratio'])==ratio and int(v['id'])==idx]
            for v in batch:
                Omega,mi,k,d,w,ref=(float(v[s]) for s in ('Omega','inertance','k','d','omega_worst','worst'))
                sector=[0,1,-1][int(v['mode'])-1]
                v1=direct(p,Omega,mi,k,d,w,8)
                a=cycle(p,Omega,mi,k,d,w,sector)
                tests.append([ratio,idx,Omega,k,d,w,sector,ref,v1[0],v1[2],*a,abs(a[0]/ref-1),abs(v1[0]/ref-1)])
                if idx in (60,19,44):
                    for change in (0,.005,.01,.02,.05,-.02):
                        amp,local,error,gains=direct(p,Omega,mi,k,d,w,8,hetero=(change,0,0))
                        asym.append([ratio,idx,Omega,w,change,amp,local,100*(amp/local-1),error,*gains])
    for sector,key in zip((0,1,-1),('collective','lower','upper')):
        for v in rows:
            if not (float(v['ratio'])==1.07 and int(v['id'])==19):continue
            Omega,mi,k,d,w,ref=(float(v[s]) for s in ('Omega','inertance','k','d','omega_'+key,key))
            v1=direct(p,Omega,mi,k,d,w,8)
            a=cycle(p,Omega,mi,k,d,w,sector,ns=1024,rtol=2e-11)
            f=v1[3][[0,1,-1].index(sector)]
            tests.append([1.07,19,Omega,k,d,w,sector,ref,f,v1[2],*a,abs(a[0]/ref-1),abs(f/ref-1)])
    np.savetxt(folder/'cycle_checks.csv',tests,delimiter=',',fmt='%.17g',comments='',header='ratio,id,Omega,k,d,omega,sector,matlab,direct,gram_cross,time_gain,spectral_radius,condition,cycle_residual,tail8,nfev,time_error,direct_error')
    np.savetxt(folder/'broken_symmetry.csv',asym,delimiter=',',fmt='%.17g',comments='',header='ratio,id,Omega,omega,K_change,operator_max,max_sector,miss_pct,gram_cross,collective,lower,upper')
    a=np.array(tests)
    print(p,'cycles',len(tests),'maximum radius, time error, direct error',a[:,11].max(),a[:,-2:].max(axis=0))
    assert np.all(a[:,11]<1) and np.max(a[:,-2:])<1e-4

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE/'results')

