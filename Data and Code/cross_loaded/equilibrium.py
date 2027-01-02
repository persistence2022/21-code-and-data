from pathlib import Path
import numpy as np
import scipy.linalg as la
from loaded import load, emit, need, mm, dyn, metric, STAB

def projection(tr,i,om):
    s=tr.geom.s
    K=tr.match.sides[i].K+om**2*s.a['S']
    M=s.a['M']
    g=tr.geom.paths[i]['load']
    h=s.b['H']
    tip=np.zeros_like(h)
    tip[-2]=1
    P=s.U.T@np.column_stack([tip,g,h])
    A=la.cholesky(K,lower=True)
    Z=la.solve_triangular(A,P,lower=True)
    B=la.solve_triangular(A,M,lower=True)
    B=la.solve_triangular(A,B.T,lower=True)
    B=(B+B.T)*.5
    mu,V=la.eigh(B,subset_by_index=(len(K)-48,len(K)-1),driver='evr')
    mu,V=mu[::-1],V[:,::-1]
    need(mu[-1]>0,'Modal frequencies')
    def project(keep):
        basis=V[:,:keep]
        D=Z-basis@(basis.T@Z)
        Q=la.qr(np.column_stack([basis,D]),mode='economic')[0]
        need(la.norm(Z-Q@(Q.T@Z))/la.norm(Z)<1.e-10,'Static projection')
        U=s.U@la.solve_triangular(A.T,Q,lower=False)
        M1=Q.T@B@Q
        R=Q.T@Z
        J=U.T@(s.b['G']@U)
        return dict(M=M1,K=np.eye(len(M1)),C=s.b['alpha']*M1,H=R[:,2],a=R[:,1],tip=R[:,0],G=(J+J.T)*.5)
    return [project(n)for n in (24,48)]

def compare(root,which,construct):
    tr,rot,rv=construct(which,None)
    d=root/'tip'
    out=[]
    storage=[]
    for i,path in enumerate('PQ'):
        p=rot.sets[i]
        for om in (.75,1.,1.27):
            a,b=projection(tr,i,om)
            for rec in load(d/'responses.csv'):
                if rec['path']!=path or float(rec['Omega'])!=om:continue
                w=float(rec['carrier'])
                k,u=(float(rec[t])for t in ('k','d'))
                f=(0,1,-1)['CLU'.index(rec['sector'])]
                dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=float(rec['mi_kg']))
                gain=float(rec['gain'])
                q,r=[dyn.system(y,om,dev,k,u).harmonic(w,f,4)for y in (a,b)]
                fine=dyn.system(b,om,dev,k,u).harmonic(w,f,5)
                out.append(dict(path=path,Omega=om,sector=rec['sector'],case=rec['case'],carrier=w,physical=gain,
                            nodal48=float(rec['mb48']),projected24=q,projected48=r,extra_layer=fine,
                            rel_nodal48=float(rec['rel48']),rel_24=abs(q/gain-1),rel_48=abs(r/gain-1),
                            layer_effect=abs(fine/r-1)))
            print(path,om,max(v['rel_48']for v in out),flush=True)
            for keep,Y in ((24,a),(48,b)):
                dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*rv)
                diag=metric(Y,om,dev,STAB)
                need(diag['ceiling']<1. and diag['decay']>0 and diag['storage']>0,'Storage')
                storage.append(dict(path=path,Omega=om,modes=keep,**diag))
    emit(d,'projection',out)
    emit(d,'projected_stability',storage)
    need(len(out)==36 and max(r['rel_48']for r in out)<1.e-5,'Projected comparison')

