from pathlib import Path
import math,sys,csv
from types import SimpleNamespace
import numpy as np
from numpy.linalg import norm
from scipy.optimize import brentq
from scipy.linalg import eigh
from demand_bound import Band,enclosure,harmonic_bound,transform,need,BASE,NAMES
from demand_direct import solve_one,port_reference

def unit():
    result=[]
    def log(name,level,target,value,lower='',upper='',observed='',threshold=''):
        result.append(dict(test=name,level=level,exact=target,estimate=value,
            abs_error=abs(target-value),lower=lower,upper=upper,observed=observed,screen=threshold))
    last=0.
    for m in (32,64,128,256):

        th=2*np.pi/3
        lo,hi=harmonic_bound(np.array([1.,.55*np.exp(1j*th)]),[0,1],m)
        exact=1.55
        err=exact-lo
        target=np.sqrt(1+.55**2+1.1*np.cos(th/m))
        need(0<err and exact<=hi and abs(target-lo)<2e-14,'Time sampled peak and curvature')
        p=math.log2(last/err) if last else ''
        need(p=='' or p>=1.8,'Phase refinement')
        log('phase',m,exact,lo,lo,hi,p,1.8)
        last=err


    sys.path.insert(0,str(BASE))
    from balance_rotor import decompose
    root=brentq(lambda t:np.cosh(t)*np.cos(t)+1,1.,2.,xtol=1e-14)
    last=0.
    for count in (4,8,16,32):
        a=1./count
        K=np.zeros((2*count+2,2*count+2))
        M=np.zeros_like(K)
        B=np.diag([1.,a,1.,a])
        ke=B@np.array([[12.,6,-12,6],[6,4,-6,2],[-12,-6,12,-6],[6,2,-6,4]])@B/a**3
        me=B@np.array([[156.,22,54,-13],[22,4,13,-3],[54,13,156,-22],[-13,-3,-22,4]])@B*(a/420)
        for start in range(0,2*count,2):
            idx=slice(start,start+4)
            K[idx,idx]+=ke
            M[idx,idx]+=me
        K=K[2:,2:]
        M=M[2:,2:]
        mu,v,stats=decompose(M,K,None)
        w=1/np.sqrt(mu[0])
        val=np.linalg.solve(K,np.eye(len(K))[:,-2])
        need(abs(val[-2]-1/3)<2.e-10 and abs(val[-1]-.5)<2.e-10,'Static tip check')
        err=abs(w-root**2)
        p=math.log2(last/err) if last else ''
        need(p=='' or p>=3.6,'Beam refinement')
        log('cantilever',count,root**2,w,observed=p,threshold=3.6)
        last=err
    for wn in (3.,6.97,12.):

        c=.13
        class Oscillator:
            def coefficient(self,w):
                return tuple(np.array([[j]],complex) for j in (wn**2-w**2+1j*c*w,-2*w+1j*c,-1))
            def err(self,X,w,order=0):return np.zeros((1,1,X.shape[1]),complex)
        oscillator=Band.__new__(Band)
        oscillator.s=Oscillator()
        oscillator.C=np.ones((1,3))
        oscillator.b=np.ones(1)
        oscillator.L=1
        oscillator.y=SimpleNamespace(orders=np.zeros(1,dtype=int),ed=0.,om=0.,alpha=0.,Ed=np.zeros((1,1)),
                                     estimate=lambda w:(1.,0.))
        oscillator.degree=7
        oscillator.norms=np.ones(3)
        oscillator.mode='reference'
        oscillator.phases=32
        x=np.clip(np.sqrt(wn*wn-.5*c*c),5.,9.)
        analytic=1/abs(wn**2-x**2+1j*c*x)
        leaves,L,U=enclosure(oscillator,tolerance=5e-6)
        need((L.max(0)<=analytic*(1+2e-13)).all()and (U.max(0)>=analytic*(1-2e-13)).all(),'Boundary and interior extrema')
        log('oscillator',wn,analytic,L[:,0].max(),L[:,0].max(),U[:,0].max())

    grid=np.arange(-3,4)
    truth=(1+1j*grid)/(1.+grid**2)
    for w in (5.,6.97,9.):
        T=np.diag(110.-(w+grid*.75)**2+.2j*(w+grid*.75))
        load=T@truth
        T+=np.diag(-1.*np.ones(6),1)+np.diag(-1.*np.ones(6),-1)
        load[1:]-=truth[:-1]
        load[:-1]-=truth[1:]
        out=np.linalg.solve(T,load)
        err=float(norm(out-truth)/norm(truth))
        need(max(abs(out-truth))<1e-12 and err<1.e-12,'Manufactured response')
        log('manufactured',w,0.,err)
    rng=np.random.default_rng(215021)
    for degree in (1,3,7,9):
        c=rng.normal(size=(degree+1,7))+1j*rng.normal(size=(degree+1,7))
        vals=norm(np.polynomial.polynomial.polyval(np.linspace(-1,1,1025),c),axis=0)
        limit=norm(transform(degree)@c,axis=1).max()
        need(vals.max()<=limit*(1+1e-13),'Bernstein controls')
        log('control_envelope',degree,0.,max(0.,vals.max()-limit),vals.max(),limit)
    return result
if __name__=='__main__':
    rows=unit()
    with Path(sys.argv[1]).open('x',encoding='utf8',newline='')as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Verified',len(rows),'analytical and manufactured checks')

