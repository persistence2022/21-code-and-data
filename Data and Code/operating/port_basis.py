from pathlib import Path
import sys,csv,math,numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import minimize_scalar
from functools import lru_cache
from types import SimpleNamespace
D=Path.cwd()
C=Path(__file__).resolve().parents[1]
N=C/'numerical'
sys.path[:0]=[str(C/'checks'),str(N)]
from channel_review import components,factor,Factored,mm
from blade_solver import solve_physical
def load(f):
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def save(f,seq):
    if (D/f).resolve().is_relative_to(C):raise ValueError("Use a separate calculation directory")
    with (D/f).open('w',encoding='utf-8-sig',newline='')as out:
        w=csv.DictWriter(out,list(seq[0]));w.writeheader();w.writerows(seq)
class Trial:
    def __init__(self,y,p,ratio,k,d,nm=8):
        self.p=p
        self.H=H=y.N
        self.q=np.arange(-H,H+1)
        self.Om=y.om
        self.k=k*1000;self.d=d*1000;self.inert=p.mi*ratio
        self.alpha=y.alpha

        Q=np.zeros((len(y.full_mu),nm+3))
        Q[:nm,:nm]=np.eye(nm)
        Q[nm:,nm:]=np.linalg.qr(y.full_P[nm:])[0]
        self.M=Q.T@(y.full_mu[:,None]*Q)
        self.t,self.a,self.h=(Q.T@y.full_P).T
        self.grav=Q.T@y.full_G@Q
        self.A=np.outer(self.a,self.a)
        self.II=np.eye(len(self.a))
        self.r=len(self.a)+1
        self.l=len(self.q)
        self.m=len(self.q)*self.r
        self.cols=np.arange(self.m)
        self.conn=np.arange(self.r-1)[None,:]+self.r*np.arange(self.l)[:,None]
        self.block=self.conn[:,:,None],self.conn[:,None,:]
        self.tow=np.arange(self.r-1,self.m,self.r)
        self.bs=np.sqrt(.75/p.KT)
        self.const=np.zeros((self.m,self.m),complex)
        self.const[self.conn[1:,:,None],self.conn[:-1,None,:]]=-.5*self.grav
        self.const[self.conn[:-1,:,None],self.conn[1:,None,:]]=-.5*self.grav
        self.bw=2*self.r-1
        self.Ib=np.arange(-self.bw,self.bw+1)[:,None]+self.cols[None,:]
        self.Ib=np.clip(self.Ib,0,self.m-1)
        self.Iin=self.conn[H]
    def assemble(self,w,s,attached):
        nu=w+self.q*self.Om
        sq=nu**2
        p=self.p
        z=(p.kc+p.mc*sq)/(p.kc+self.k+1j*nu*self.d-(self.inert+2*p.mc)*sq)
        imp=p.kc-2*p.mc*sq-(p.kc+p.mc*sq)*z
        B=self.const.copy()
        B[self.block]=self.II+(1j*nu*self.alpha-sq)[:,None,None]*self.M
        if attached:B[self.block]+=imp[:,None,None]*self.A
        B[self.tow,self.tow]=1.
        ell=(0,1,-1)[s]
        take=(self.q+ell)%3==0
        B[self.tow[take],self.tow[take]]=1+(1j*nu[take]*p.CT-sq[take]*p.MT)/p.KT
        for offs in (-1,1):
            ix=np.where(take & (abs(self.q+offs)<=self.H))[0]
            rows=self.conn[ix+offs]
            cols=self.tow[ix,None]
            B[rows,cols]=B[cols,rows]=-self.bs*sq[ix,None]*self.h[None,:]
        f=np.zeros((self.m,2),complex)
        f[self.Iin,:]=self.t[:,None]
        if ell:f[self.tow[self.H-ell],1]=self.bs
        return B,f,z,nu
    def kernel(self,w,s):
        B,f,z,nu=self.assemble(w,s,False)
        f=np.column_stack((f,np.zeros((self.m,self.l),complex)))
        f[self.conn,np.arange(self.l)[:,None]+2]=self.a
        ans=solve_banded((self.bw,self.bw),B[self.Ib,self.cols],f,check_finite=False)
        q=ans[self.conn,:]
        return np.einsum('lma,m->la',q,self.t)*1e6,np.einsum('lma,m->la',q,self.a),nu
    def coefficients(self,w,s):
        p=self.p
        B,f,z,nu=self.assemble(w,s,True)
        ans=solve_banded((self.bw,self.bw),B[self.Ib,self.cols],f,check_finite=False)
        q=ans[self.conn,:]
        delta=np.einsum('lma,m->al',q,self.a)/np.sqrt(3)
        return np.array([np.einsum('lma,m->al',q,self.t)*1e6,
                p.kc*(1-z)*delta,1e6*z*delta])
    def gains(self,w,s):
        return np.linalg.norm(self.coefficients(w,s)[0],axis=1)
    def scan(self,s,count=81):
        grid=np.linspace(5,9,count)
        @lru_cache(None)
        def f(w):return self.gains(w,s)
        g=np.array([f(w) for w in grid])
        out=[]
        for b in (0,1):
            inds=np.flatnonzero((g[1:-1,b]>g[:-2,b])&(g[1:-1,b]>=g[2:,b]))+1
            choices=[(g[a,b],grid[a])for a in (0,-1)]
            for j in inds:
                z=minimize_scalar(lambda w:-f(w)[b],bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':2e-10})
                choices.append((-z.fun,z.x))
            out.append(max(choices))
        return out

from demand_bound import Band,need,enclosure
from demand_scan import systems,change_order
from concurrent.futures import ProcessPoolExecutor
import os,tempfile,itertools
from numpy.linalg import norm
from scipy.optimize import minimize
def jobs():
    return max(1,int(os.environ.get('ROTOR_JOBS','1')))
def unloaded(div,H,speeds,keep=6):
    geom,pars,pt=components(N,div)
    yy={}
    for om in speeds:
        fac=factor(geom.s,om,geom.paths[0]['base'])
        for i,path in enumerate(geom.paths):
            yy[i,om]=Factored(geom.s.b,om,keep,H,path['base'],fac)
    return yy,pars,pt
def cap_input(ker,p,j,external):
    if j and external:
        y=ker.y
        ell=(0,1,-1)[j]
        tower=y.orders[(y.orders+ell)%3==0]
        pos=np.flatnonzero(tower==-ell)
        need(len(pos)==1,'Input projection')
        ker.b=ker.b.copy()
        ker.b[ker.s.dim-len(tower)+pos[0]]+=np.sqrt(.75/p.KT)
    return ker
def peak_bounds(y,p,k,d,j,external=False,tol=2.e-7):
    band=cap_input(Band(y,p,k,d,j,phases=64),p,j,external)
    leaves,lo,hi=enclosure(band,spec=(0,),tolerance=tol)
    return lo[:,0].max(),hi[:,0].max(),len(leaves),leaves[lo[:,0].argmax()][2]
def sectorname(s):return ('C','L','U')[s]
def denoms():
    path=N/'peak_results/n576_H8_load0'
    obj=load(path/'denominators.csv')
    den=np.array([[float(r[t])for t in ('low','high')]for r in obj])
    theta=np.array([[float(r[t])for t in ('k_kNm','d_kNsm')]for r in obj])
    sel=next(r for r in load(path/'weights.csv')if float(r['share'])==1)
    common=np.array([float(sel[t])for t in ('k_kNm','d_kNsm')])
    return den,theta,common
