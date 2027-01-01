from port_basis import *
from model import dyn
import error_metric as em
from itertools import product
from scipy.linalg import solve,svdvals
def mixed(D,P,A):
    Z=D.T@P@A
    return Z+Z.T
def blocks(D,A,H,P,T,w):
    c=mixed(D,P,A)+.5*mixed(D,T,H.conj()).real
    h=mixed(D,T,A)+1j*w*D.T@T@D+mixed(D,P,H)
    z=.5*mixed(D,T,H)
    return np.array([c,h,z])
def test(D,A,H,P,T,w,cf):
    err=[]
    for t in (.27,1.76,3.85):
        e=np.exp(1j*t)
        mat=D.T@(1j*w*T*e).real@D+mixed(D,P+(T*e).real,A+(H*e).real)
        err.append(norm(mat-em.evaluate(cf,t))/max(1.,norm(mat)))
    need(max(err)<1.e-7,'Metric identity')
    return max(err)
def metric(Y,om,par,box,period=True):
    k0,k1,d0,d1,mass=box
    k=.5*(k0+k1)
    d=.5*(d0+d1)
    def model(u,v,t):
        p={**par,'mi_kg':float(par['mi_kg'])*(1.+mass*t*1.e-6)}
        return dyn.system(Y,om,p,u,v)
    x=model(k,d,0)
    n=x.dim;S=x.s
    eye=np.eye(n);O=np.zeros_like(eye)
    def scale(block):return block*S[:,None]/S[None,:]
    def normalized(phi):return solve(x.M,phi,assume_a='pos',check_finite=False)
    def matrices(r):
        D=scale(np.block([[eye,O],[O,eye+normalized(r.M-x.M)]]))
        A=scale(np.vstack([np.hstack([O,eye]),-normalized(np.hstack([r.K,r.C]))]))
        return D,A
    H=scale(np.block([[O,O],[-normalized(x.cos-1j*x.sin),O]]))
    I,A=matrices(x)
    need(norm(I-np.eye(2*n))<1.e-9,'Nominal transformation')
    P,T,r0,r1=em.lift(A,H.real,-H.imag,3*om)
    lower=em.small(P)-em.op(T)
    upper=em.op(P)+em.op(T)
    need(lower>0,'Storage positivity')
    worst=1.e6
    defect=0.;min_mass=np.inf
    identity=np.eye(2*n)
    tail=0.
    gap=0.
    for u,v in product((k0,k1),(d0,d1)):
        D0,A0=matrices(model(u,v,0))
        D,A=matrices(model(u,v,1))
        D1=D-D0
        A1=(A-A0)-D1@A0
        H1=-D1@H
        eta=em.op(D1)
        need(eta<1.,'Mass perturbation')
        extra=eta*(norm(A1)+norm(H1))/(1-eta)
        tail=max(tail,2.*upper*extra)
        for t in (-1,1):
            r=model(u,v,t)
            min_mass=min(min_mass,em.small(r.M))
            D,A=matrices(r)
            At=A0+t*A1
            Ht=H+t*H1
            cf=blocks(identity,At,Ht,P,T,3*om)
            defect=max(defect,test(identity,At,Ht,P,T,3*om,cf))
            meas=norm(solve(D,A,check_finite=False)-At)+norm(solve(D,H,check_finite=False)-Ht)
            gap=max(gap,meas/extra)
            need(meas<extra+1.e-7,('Generator residual',om,len(D),meas,extra,eta,norm(At),norm(D-np.eye(2*n)-t*D1),norm(D0-np.eye(2*n))))
            vv=em.small(-cf[0].real)-em.op(cf[1])-em.op(cf[2])
            worst=min(worst,vv)
    worst-=tail
    ratios=np.exp(-np.pi*worst/(om*upper))
    rho=x.period((128,256))if period else [0.,0.]
    need(min_mass>0 and (worst<=0 or max(rho)<ratios<1.),'Monodromy')
    return dict(k_min=k0,k_max=k1,d_min=d0,d_max=d1,ppm=mass,dim=2*n,storage=lower,storage_max=upper,
                tail=tail,ratio=gap,mass_min=min_mass,decay=worst,ceiling=ratios,residual=max(r0,r1),identity=defect,
                rho128=rho[0],rho256=rho[1])
def check(cfg):
    div,i,om,keep=cfg
    path=N/'cross_results/n576_H8_load0'/('C'if div==12 else'F')
    p=load(path/'device.csv')[i]
    g,v=dyn.torque(path,i)
    need(div==v,'Modes')
    from preload import nodal_svd
    F=nodal_svd(dyn.blade(div)[0],om)
    Y,r,err=dyn.mb.build(F,g,keep)
    rows=[]
    todo=[(562.,573.,114.,116.,125)]
    while todo:
        box=todo.pop()
        t=metric(Y,om,p,box)
        if t['decay']>0:
            rows.append(dict(n=div*48,path='PQ'[i],Omega=om,modes=keep,rank=r,static=err,**t))
        else:
            a,b,c,d,ppm=box
            need(b-a>.3,('Metric',t))
            mid=(a+b)*.5;cm=(c+d)*.5
            todo.extend([(u,v,s,h,ppm)for u,v in ((a,mid),(mid,b))for s,h in ((c,cm),(cm,d))])
    need(abs(sum((v['k_max']-v['k_min'])*(v['d_max']-v['d_min'])for v in rows)-22)<1e-10,'Area')
    print(cfg,len(rows),min(r['decay']for r in rows),max(r['ceiling']for r in rows),flush=True)
    return rows
def run(small=False):
    cfg=list(product((12,16),(0,1),(.75,1.,1.27),(24,48)))
    if small:cfg=cfg[:1]
    with ProcessPoolExecutor(max_workers=min(jobs(),len(cfg)))as pool:
        rr=list(itertools.chain.from_iterable(pool.map(check,cfg)))
    save('stability.csv',rr)
if __name__=='__main__':run('--small'in sys.argv)
