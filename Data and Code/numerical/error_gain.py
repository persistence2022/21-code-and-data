import numpy as np
import scipy.linalg as la
from numpy.linalg import norm
from itertools import product
from setpoint_check import need
from error_metric import INTERIOR, EPS, CORNERS
REFINE_PPM=1.5
def trace_values(s,k,d,kc,w,h):
    n=s.y.L;m=s.y.m
    port=np.arange(n)*(m+1)+m
    coeff=np.sqrt(1000*EPS*np.hypot(k,d*(abs(s.v0+w)+h))/kc)
    B=np.zeros((s.dim,n));B[port,np.arange(n)]=coeff
    return B,coeff

def scalar_band(s,k,d,kc,w,h,deg=7):

    from bandcover import op
    n=s.y.L
    need(s.y.port_defect<1.e-10 and s.y.gram<1.e-10,"Port projection")
    K,K1,K2=s.coefficient(w)
    M=np.linalg.inv(K)
    F=h*(M@K1);G=h*h*(M@K2)
    gamma=op(F)+op(G)
    if gamma>=.95:return
    margin,cross=s.y.estimate(w+h)
    reduced=margin-cross**2*op(M)/(1-gamma)
    if reduced<=0:return
    B,wt=trace_values(s,k,d,kc,w,h)

    p=np.max(norm(s.R,axis=0));b=np.max(wt)
    X0=M@np.column_stack([B,s.R])
    X=[X0,-F@X0]
    for j in range(2,deg+1):X.append(-F@X[-1]-G@X[-2])
    def sizes(U):
        return np.array([norm(U[...,:n]),norm(U[...,n:]),norm(U[...,n+s.center])])
    tail=(sizes(F@X[-1]+G@X[-2])+sizes(G@X[-1]))/(1-gamma)
    residual=cross*tail
    projected=np.zeros(3)
    for x in X:
        H=B.T@x[:,:n]
        Z=s.R.T@x[:,:n]
        projected+=np.array([la.svdvals(H,check_finite=False)[0],la.svdvals(Z,check_finite=False)[0],norm(Z[s.center])])
        for q in range(3):
            residual+=h**q*sizes(s.err(x,w,q))
    correction=residual[0]*residual/reduced
    truncation=tail[0]*np.array([b,p,p])

    a,z,x=projected+truncation+correction
    if a>=1:return
    inc=1.e6*a*z*x/(1-a)**3
    return dict(h_norm=a,z_norm=z,input_norm=x,increment=inc,gamma=gamma,schur=reduced,
                tail_h=truncation[0],tail_z=truncation[1],high_h=correction[0],high_z=correction[1],
                high_input=correction[2])
def cover(s,k,d,kc,allow,levels=24):
    jobs=[(5+.25*q,5.25+.25*q,0) for q in range(16)]
    accepted=[]
    while jobs:
        a,b,level=jobs.pop()
        w=.5*(a+b)
        slab=scalar_band(s,k,d,kc,w,.5*(b-a))
        if slab and slab['increment']<=allow:
            accepted.append(dict(left=a,right=b,depth=level,**slab))
            continue
        if level>=levels:
            raise RuntimeError((a,b,level,allow,slab))
        jobs.extend([(a,w,level+1),(w,b,level+1)])
    accepted=sorted(accepted,key=lambda x:x['left'])
    assert accepted[0]['left']==5. and accepted[-1]['right']==9.
    assert all(x['right']==y['left']for x,y in zip(accepted,accepted[1:]))
    return accepted

def check_identity(A,B,R,weight,u,v):
    m=B.shape[1];s=R.shape[1]
    base=np.linalg.solve(A,B)
    H=B.T@base;Z=R.T@base
    normH=la.svdvals(H)[0]
    assert normH<1
    vec=np.diag(weight.real*u+1j*weight.imag*v)
    g=A+B@vec@B.T
    X=np.linalg.solve(g,B)
    P=R.T@X
    y0=R.T@np.linalg.solve(g,R[:,s//2])
    approx=0.;avg=0.
    for a,b in product((-1,1),repeat=2):
        t=(1+a*u)*(1+b*v)/4
        vv=np.diag(weight.real*a+1j*weight.imag*b)
        D=vv-vec
        E=A+B@vv@B.T
        yc=R.T@np.linalg.solve(E,R[:,s//2])
        Hc=B.T@np.linalg.solve(E,B)
        rem=P@D@Hc@D@P[s//2]
        assert norm(yc-y0+P@D@P[s//2]-rem)<1.e-10*max(1e-12,norm(y0))
        avg+=t*yc
        approx+=t*rem
    bound=normH*la.svdvals(Z)[0]*norm(Z[s//2])/(1-normH)**3
    assert norm(avg-y0-approx)<=1e-10*max(norm(y0),1.e-12)
    assert norm(avg-y0)<=bound+1.e-12*norm(y0)
    return norm(avg-y0),bound
def unit():
    rg=np.random.default_rng(215021)
    for n in (2,6,11):
        A=rg.normal(size=(n,n))+.2j*rg.normal(size=(n,n));A=A.T@A+np.eye(n)*3
        B=rg.normal(size=(n,3))*.25
        R=rg.normal(size=(n,5))
        for u,v in rg.uniform(-1.,1.,(20,2)):
            check_identity(A,B,R,np.exp(1j*np.arange(3)),u,v)
    err,bound=check_identity(np.ones((1,1)),np.full((1,1),.5),np.ones((1,1)),np.array([1j]),0.,0.)
    need(0<err<=bound and abs(err-(1-1/1.0625))<1.e-15,'Interior peak')
    print('Checked resolvent identities for 60 complex cases and a scalar interior maximum',flush=True)

def interior(y,p,system,k,d,omega,j,slab):



    import limits
    from operator_check import iterative
    from model import ports_at
    import peak_budget as api
    from bandcover import interval
    U,res,skew,its=iterative(y,omega,8)
    def gain(a,b):
        return ports_at(y,omega,j-1,p,U,k*(1+EPS*a),d*(1+EPS*b)).response
    u,v=INTERIOR
    value=gain(u,v)
    vertex=[gain(a,b)for a,b in CORNERS]
    weights=[(1+a*u)*(1+b*v)/4 for a,b in CORNERS]
    diff=norm(value-sum(t*x for x,t in zip(vertex,weights)))
    high=max(norm(x)for x in vertex)

    alt=limits.System(y,p,1.,api.mm.rv,k*(1+EPS*u),d*(1+EPS*v),j-1)
    B,c=trace_values(system,k,d,p.kc,omega,0.)
    T=1000*EPS*(u*k+1j*(omega+system.v0)*v*d)/(p.kc*c*c)
    defect=norm(alt.coefficient(omega)[0]-system.coefficient(omega)[0]-(B*T)@B.T)
    ok,raw=interval(alt,omega,0.)
    observed=norm(value)
    need(ok and abs(raw[0]-observed)<=raw[-1]+1.e-10*observed,'Interior gain')
    need(max(res,skew,defect)<1.e-9 and diff<=slab['increment']+1.e-10,'Interior remainder')
    return dict(u=u,v=v,omega=omega,iterations=its,residual=res,symmetry=skew,diagonal=defect,
                iterated_gain=observed,projected=raw[0],projected_error=raw[-1],
                corner_gain=high,actual_remainder=diff,bound=slab['increment'])

