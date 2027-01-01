from pathlib import Path
import sys, math
from functools import lru_cache
import numpy as np
from numpy.linalg import norm
from scipy import linalg
from scipy.sparse import csr_matrix
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'numerical'
NAMES=('tip','elastic','stroke','centre_force','centre_stroke','energy_force','energy_stroke')
ROOT3=np.sqrt(3.)
def need(value,msg):
    if not value:raise ArithmeticError(msg)
def op(A):
    u=abs(A)
    return min(norm(u),np.sqrt(u.sum(0).max()*u.sum(1).max()))
@lru_cache(None)
def transform(n):

    V=np.array([[math.comb(i,j)/math.comb(n,j) for j in range(n+1)] for i in range(n+1)])
    return np.r_[V,V[1:]*(-1.)**np.arange(n+1)]
def harmonic_bound(coef,order,count):

    z=np.asarray(coef)
    idx=np.asarray(order,dtype=int)
    need(z.shape[-1]==len(idx) and count>2*max(abs(idx)) and
         len(set(idx))==len(idx) and np.all(idx==order),'Unexpected harmonic orders')
    f=np.zeros(z.shape[:-1]+(count,),complex)
    f[...,idx%count]=z
    v=abs(np.fft.fft(f,axis=-1)).max(axis=-1)

    gap=(.5*(np.pi/count)**2)*(abs(z)@(idx**2))
    u=np.minimum(v+gap,abs(z).sum(-1))
    return v,np.maximum(v,u)
def measure(c,orders,phase_count):


    A=np.asarray(c)
    n=A.shape[0]
    m=A.shape[-1]//2
    lengths=norm(A,axis=2)
    centre=abs(A[:,1:,m])
    down,up=harmonic_bound(A[:,1:].reshape(2*n,-1),orders,phase_count)
    def pack(v):return np.c_[lengths[:,0],v.reshape(n,2),centre,lengths[:,1:]]
    return pack(down),pack(up)
def spread(v,L):

    return np.r_[v[0],v[1:]*np.sqrt(L),v[1:],v[1:]]
def mat_input(y,p,s):

    m,n,L=y.m,y.orders,y.L
    sz=m+1
    indices=np.arange(L)*sz+m
    trans=np.zeros((s.dim,L))
    trans[indices,np.arange(L)]=1/np.sqrt(p.kc)
    cable=np.zeros_like(trans)
    cable[:L*sz]=np.kron(np.eye(L),np.r_[y.Qa[:,1],0][:,None])
    return np.ascontiguousarray(np.column_stack((1.e6*s.R,p.kc*(cable-trans)/ROOT3,1.e6*trans/ROOT3)))
class Band:
    def __init__(self,y,p,k,d,sector,mode='structured',degree=7,phases=2048):
        from model import mm,limits
        need(mode in ('reference','structured'),'Invalid kernel')
        self.mode,self.degree,self.phases=mode,degree,phases
        self.y=y
        self.s=s=limits.System(y,p,1.,mm.rv,k,d,sector)
        self.C=mat_input(y,p,s)
        self.b=s.R[:,s.center]
        self.L=y.L
        self.norms=np.array([norm(self.C[:,i*self.L]) for i in range(3)])
        need(max(y.port_defect,y.gram)<1.e-10 and min(self.norms)>0,'Port or basis defect')
        A=self.C
        need(max(norm(A[:,i*self.L:(i+1)*self.L].T@A[:,i*self.L:(i+1)*self.L]/
                      self.norms[i]**2-np.eye(self.L))for i in range(3))<1.e-11,'Output normalization')
        if self.mode=='structured':
            self.K1t=csr_matrix(s.A1.T)
            self.K2t=csr_matrix(s.A2.T)
            self.Ct=csr_matrix(self.C.T)
    def inverse(self,w,h):
        s=self.s
        if self.mode=='reference':
            A,A1,A2=s.coefficient(w)
            M=np.linalg.inv(A)
            return M,h*(M@A1),h*h*(M@A2)
        A=s.A0+w*(s.A1+w*s.A2)

        M=linalg.inv(A,assume_a='sym',overwrite_a=True,check_finite=False)
        B=(self.K2t@M.T).T
        return M,h*((self.K1t@M.T).T+2*w*B),h*h*B
    def data(self,w,M):
        s,y,L=self.s,self.y,self.L
        center=M@self.b
        dual=M@self.C if self.mode=='reference'else (self.Ct@M.T).T
        residual=s.err(np.column_stack((center,dual)),w)
        z=norm(residual[:,:,:1])
        dual0=np.array([norm(c)for c in np.split(dual,3,axis=1)])
        eta=np.array([norm(c)for c in np.split(residual[:,:,1:],3,axis=2)])
        return center,z,dual0,eta
    def local(self,w,h,controls=False):
        s,y,L=self.s,self.y,self.L
        M,F,G=self.inverse(w,h)
        gamma=op(F)+op(G)
        if not gamma<.95:return None
        a,e=y.estimate(w+h)
        a0,e0=y.estimate(w)
        d=a-e*e*op(M)/(1-gamma)
        d0=a0-e0*e0*op(M)
        if not min(d,d0)>0:return None
        z0,r0,D0,q0=self.data(w,M)

        echange=y.ed*h*(max(abs(-2.*(w+y.om*y.orders)+1j*y.alpha))+h)
        q=q0+D0*(echange+e*gamma/(1-gamma))
        X=[z0,-F@z0]
        for i in range(2,self.degree+1):X.append(-F@X[-1]-G@X[-2])
        tail=(norm(F@X[-1]+G@X[-2])+norm(G@X[-1]))/(1-gamma)


        X=np.stack(X,axis=1)
        residuals=np.zeros((L,y.Ed.shape[0],X.shape[1]+2),complex)
        for j in range(3):residuals[:,:,j:j+X.shape[1]]+=h**j*s.err(X,w,j)
        r=norm(residuals,axis=(0,1)).sum()+tail*e
        er0=spread(r0*q0/d0,L)
        proj=spread(r*q/d,L)
        rem=spread(tail*self.norms,L)
        Y=self.C.T@X if self.mode=='reference'else self.Ct@X
        trial=(transform(self.degree)@Y.T).reshape(-1,3,L)
        if controls:return trial,er0,proj+rem,gamma,d
        lo,hi=measure(trial,y.orders,self.phases)
        lower=np.maximum(lo[0]-er0,0.)
        upper=hi.max(axis=0)+proj+rem
        need(np.all(np.isfinite(upper)) and np.all(upper>=lower*(1-1e-12)),'Invalid response interval')
        return lower,np.maximum(lower,upper),gamma,d,er0,rem,proj,lo[0],hi[0],trial[0]

def enclosure(s,spec=tuple(range(len(NAMES))),tolerance=4.e-6,depth_limit=23):







    initial=[(i,0) for i in range(16)]
    todo=initial
    best=np.zeros(len(NAMES))
    leaves=[]
    count=0
    def new(item):
        n,k=item
        need(k<depth_limit,'Unresolved leaf '+repr(item))
        return [(2*n,k+1),(2*n+1,k+1)]
    while todo:
        nextset=[]
        for (i,k) in todo:
            h=math.ldexp(.125,-k)
            w=5.+(2*i+1)*h
            count+=1
            val=s.local(w,h)
            if val is None:
                nextset.extend(new((i,k)))
            else:
                leaves.append((i,k,w,h,val))
        best=np.maximum.reduce([v[0]for i,k,w,h,v in leaves]) if leaves else np.zeros(len(NAMES))

        out=[]
        for item in leaves:
            i,k,w,h,val=item
            if any(val[1][q]>best[q]*(1+tolerance) for q in spec):
                nextset.extend(new((i,k)))
            else:out.append(item)
        leaves=out
        todo=nextset
    leaves.sort(key=lambda x:x[2])
    ends=[(w-h,w+h) for i,k,w,h,v in leaves]
    need(ends[0][0]==5 and ends[-1][1]==9 and all(a[1]==b[0] for a,b in zip(ends,ends[1:])),'Frequency coverage')
    need(count==2*len(leaves)-16,'Unexpected leaf count')
    low=np.stack([v[0] for i,k,w,h,v in leaves])
    high=np.stack([v[1] for i,k,w,h,v in leaves])
    cap=high.max(0)
    need(all(0<best[q]<=cap[q]<=best[q]*(1+tolerance)*(1+2e-14) for q in spec),'Unresolved frequency margin')
    return leaves,low,high

