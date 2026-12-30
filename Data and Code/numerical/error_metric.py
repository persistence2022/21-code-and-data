import itertools
import numpy as np
import scipy.linalg as la
from numpy.linalg import norm
from setpoint_check import need

CORNERS=tuple(itertools.product((-1,1),repeat=2))
INTERIOR=(.37,-.19)
EPS=.001
def op(A):return la.svdvals(A,check_finite=False)[0]
def gram(A,P):return A.T@P+P@A
def symmetric(A):return .5*(A+A.T)
def small(A):return la.eigvalsh(symmetric(A),check_finite=False,subset_by_index=[0,0])[0]
def lift(A,C,S,w):
    eye=np.eye(len(A))
    P=symmetric(-la.solve_continuous_lyapunov(A.T,eye))
    H=C-1j*S

    T=symmetric(la.solve_sylvester(A.T+1j*w*eye,A.astype(complex),-gram(H,P)))
    r0=norm(gram(A,P)+eye)
    r1=norm(gram(A,T)+1j*w*T+gram(H,P))
    need(max(r0,r1)<1.e-4 and np.isfinite(r0+r1),'Matrix equation residual')
    return P,T,r0,r1
def coefficients(A,C,S,w,P,T):

    H=C-1j*S
    r0=gram(A,P)+.5*gram(H.conj(),T).real
    r1=gram(A,T)+1j*w*T+gram(H,P)
    r2=.5*gram(H,T)
    return [symmetric(x)for x in (r0,r1,r2)]
def evaluate(L,t):
    return sum((x*np.exp(1j*j*t)).real for j,x in enumerate(L))
def derivative(A,C,S,w,P,T,t):
    return gram(A+C*np.cos(t)+S*np.sin(t),evaluate([P,T],t))+w*(1j*T*np.exp(1j*t)).real
def assess(A,C,S,w,corners):
    P,T,r0,r1=lift(A,C,S,w)
    alpha=small(P);beta=op(P);h=op(T)
    rows=[]
    for (u,v),M in zip(CORNERS,corners,strict=True):
        L=coefficients(M,C,S,w,P,T)
        b0=small(-L[0]);b1=op(L[1]);b2=op(L[2])

        err=max(norm(derivative(M,C,S,w,P,T,t)-evaluate(L,t))for t in (.47,1.65,3.08,5.22))
        baseline=small(-gram(M+C,P))
        rows.append(dict(u=u,v=v,constant=b0,first=b1,second=b2,decay=b0-b1-b2,
                         frozen_phase_zero=baseline,phase_error=err))
    margin=min(row['decay']for row in rows)
    return dict(lam_min=alpha,lam_max=beta,harmonic=h,metric_low=alpha-h,metric_high=beta+h,
                decay=margin,lyapunov_residual=r0,sylvester_residual=r1,
                frozen_min=min(row['frozen_phase_zero']for row in rows),
                phase_error=max(row['phase_error']for row in rows)),rows

def solve(z,i,om,k,d,dev,keep):
    from model import dyn
    from switches import mb
    F=z.model.alternative(i,om)
    Y,rank,err=mb.build(F,z.rotor.geom.paths[i]['load'],keep)
    def actual(u,v):return dyn.system(Y,om,dev,k*(1+EPS*u),d*(1+EPS*v))
    center=actual(0,0)
    m=center.dim
    scale=center.s;eye=np.eye(m);o=np.zeros((m,m))

    lu=la.lu_factor(center.M)
    def state(K,C,I=o):
        bottom=-la.lu_solve(lu,np.column_stack([K,C]))
        return np.vstack([np.column_stack([o,I]),bottom])*scale[:,None]/scale[None,:]
    def change(x):
        need(all(np.array_equal(getattr(x,f),getattr(center,f))for f in ('M','cos','sin')),'Parameter affine mass')
        return state(x.K-center.K,x.C-center.C)
    A=state(center.K,center.C,eye)
    C=state(center.cos,o);S=state(center.sin,o)
    B=change(actual(1,0));D=change(actual(0,1))
    inside=actual(*INTERIOR)
    affine=0.;corner=[]
    for u,v in (*CORNERS,INTERIOR):
        x=actual(u,v)
        affine=max(affine,norm(change(x)-u*B-v*D))
        if (u,v) in CORNERS:corner.append(state(x.K,x.C,eye))
    need(affine<1.e-9,'Affine identity')
    b,rows=assess(A,C,S,3*om,corner)
    need(b['metric_low']>0 and b['decay']>0 and b['phase_error']<1.e-6,'Undecided stability')

    cap=np.exp(-np.pi*b['decay']/(om*b['metric_high']))
    rho=inside.period([128,256])
    need(rho[1]<cap<1 and abs(rho[0]-rho[1])<=1.e-6,'Interior multiplier')
    return dict(retained=keep,additional=rank,dim=len(A),static_error=err,affine_error=affine,
                **b,rho_ceiling=cap,u_inside=INTERIOR[0],v_inside=INTERIOR[1],
                rho128=rho[0],rho256=rho[1]),rows
def unit():
    for sign in (-1,1):
        A=np.diag([float(sign),-2.])
        C=np.diag([.1,.03]);S=np.diag([.12,.04])
        b,r=assess(A,C,S,3.,[A+np.eye(2)*(.1*u+.2*v)for u,v in CORNERS])
        need((b['metric_low']>0 and b['decay']>0)==(sign==-1),'Stable and unstable controls')
    A=np.diag([-2.,-3.]);C=np.zeros_like(A)
    P,T,*_=lift(A,C,C,2.)
    need(norm(P-np.diag([.25,1/6]))<1.e-15 and norm(T)==0,'Constant system')
    rng=np.random.default_rng(215021)
    for m in [1,3,7]:
        A,C,S=[rng.uniform(-.22,.22,(m,m))for _ in range(3)]
        A-=3*np.eye(m)
        w=2.15
        P,T,*_=lift(A,C,S,w)
        L=coefficients(A,C,S,w,P,T)
        for t in np.linspace(0,6.27,17):
            need(norm(derivative(A,C,S,w,P,T,t)-evaluate(L,t))<1.e-12,'Harmonic identity')
    print('Checked stable, unstable and constant systems and 51 independent phase identities',flush=True)

