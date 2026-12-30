from pathlib import Path
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from numpy.linalg import norm
from demand_bound import need,ROOT3

def solve_one(y,p,k,d,j,w,tol=4.e-13,steps=18):
    from model import limits,mm
    omega=y.om
    n=y.orders
    L=len(n)
    nu=w+omega*n
    tower=((n+(0,1,-1)[j])%3)==0
    link=-(abs(n[:,None]-n[tower])==1).astype(float)*np.sqrt(.75/p.KT)*nu[tower]**2
    tip,a,h=y.full_P.T

    root=np.sqrt(p.kc)
    b11=p.kc-2*p.mc*nu**2
    b12=-(p.kc+p.mc*nu**2)/root
    b22=(p.kc+1000*k-(mm.rv*p.mi+2*p.mc)*nu**2+1j*1000*d*nu)/p.kc
    TT=1+(1j*p.CT*nu[tower]-p.MT*nu[tower]**2)/p.KT
    B=1-(nu**2-1j*y.alpha*nu)[:,None]*y.full_mu
    G=np.ascontiguousarray(y.full_G)
    unit=y.U
    s=limits.System(y,p,1.,mm.rv,k,d,j)
    A,_,_=s.coefficient(w)
    LU=lu_factor(A,check_finite=False)
    def forward(q,z,t):

        coupled=-.5*(q.real@G+1j*(q.imag@G))
        lhs=q*B
        lhs[1:]+=coupled[:-1]
        lhs[:-1]+=coupled[1:]
        line=q@a
        lhs+=np.outer(b11*line+b12*z,a)
        lhs+=np.outer(link@t,h)
        return lhs,b12*line+b22*z,TT*t+link.T@(q@h)
    def apply(r,v,x):
        b=r@unit
        data=np.r_[np.c_[b,v].ravel(),x]
        sol=lu_solve(LU,data,check_finite=False)
        z0=sol[:L*(y.m+1)].reshape(L,y.m+1)
        return r+(z0[:,:-1]-b)@unit.T,z0[:,-1],sol[L*(y.m+1):]
    src=np.zeros((L,len(a)),complex)
    src[y.N]=tip
    q=np.zeros_like(src)
    z=np.zeros(L,complex)
    t=np.zeros(tower.sum(),complex)
    r,v,x=src,z.copy(),t.copy()
    gain=norm(tip)
    for it in range(1,steps+1):
        dq,dz,dt=apply(r,v,x)
        q+=dq
        z+=dz
        t+=dt
        l,g,b=forward(q,z,t)
        r,v,x=src-l,-g,-b
        defect=float(np.sqrt(norm(r)**2+norm(v)**2+norm(x)**2)/gain)
        if defect<tol:break
    need(np.isfinite(defect) and defect<tol,('Full residual',defect,w))
    u=z/root
    e=(q@a)-u
    load=p.kc*e

    nodal=(1000*k+1j*1000*d*nu-(mm.rv*p.mi+3*p.mc)*nu**2)*u/(1+p.mc*nu**2/p.kc)
    balance=norm(load-nodal)/norm(load)
    need(balance<2e-10,('Terminal discrepancy',balance))
    return np.array([(q@tip)*1.e6,load/ROOT3,u*(1.e6/ROOT3)]),defect,it,balance

def port_reference(y,p,k,d,j,w):
    from balance_rotor import iterative,ports_at,check_force
    U,e,sym,it=iterative(y,w,r=8)
    base=ports_at(y,w,j,p,U,k,d)
    info,f,u=check_force(y,w,p,k,d,base)
    need(max(e,sym)<1.e-10 and info['reaction_error']<1.e-9,'Port solver')
    return np.array([base.response,f/ROOT3,u*(1.e6/ROOT3)]),e,it,info['reaction_error']

