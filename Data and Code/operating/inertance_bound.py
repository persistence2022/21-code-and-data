import numpy as np
import scipy.linalg as la
from numpy.linalg import norm
from setpoint_check import need
def trace_values(s,kc,w,h,radii):
    n=s.y.L;m=s.y.m
    port=np.arange(n)*(m+1)+m
    dk,dd,dm=radii
    v=abs(s.v0+w)+h
    coeff=np.sqrt(np.hypot(1000*dk+dm*v*v,1000*dd*v)/kc)
    B=np.zeros((s.dim,n));B[port,np.arange(n)]=coeff
    return B,coeff

def scalar_band(s,kc,w,h,radii,deg=7):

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
    B,wt=trace_values(s,kc,w,h,radii)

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
def cover(s,kc,allow,radii,levels=24):
    jobs=[(5+.25*q,5.25+.25*q,0) for q in range(16)]
    accepted=[]
    while jobs:
        a,b,level=jobs.pop()
        w=.5*(a+b)
        slab=scalar_band(s,kc,w,.5*(b-a),radii=radii)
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

