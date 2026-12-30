from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'continuation'))
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from numpy.linalg import norm
from branch import Family,profile,beta
from model import NS,actions,values,save,sr,records
from preload import hessian,slope_gram,updates,csr_matrix
from math import pi

A=1.2
STEPS=(100,500)
N_VAR=5
def top(a):return float(np.max(np.abs(a)))
def geometry(fam,e):
    paths=[profile(fam.s,fam.core,u,i,'balanced')for i,u in enumerate(e)]
    return NS(s=fam.s,b=fam.s.b,div=fam.n,variant='balanced',name='balanced',x=fam.x,paths=paths)

def restrictions(fam,e):
    q,r=[actions(fam.x,v)for v in e]
    ends=[0,-1]
    dl=top(q.lengths-r.lengths)
    angle=np.rad2deg(np.arctan(top(np.diff(e,axis=1)/fam.lengths)))
    frac=max(np.max(np.interp(fam.cut,fam.x,v)/fam.chord) for v in e)
    err=max(top(e[0,ends]-e[1,ends]),top(q.M[ends]-r.M[ends]),top(q.F[ends]-r.F[ends]))
    if max(dl,err)>1.e-11 or frac>.5 or angle>=15. or e.min()<=0.:
        raise ArithmeticError(('envelope',dl,err,angle,frac,e.min()))
    assert abs(norm(e[0]-e[1])-2*A)<=1.e-10
    return dict(length_m=q.total,max_span_error_m=dl,max_end_error=err,max_angle_deg=angle,
                max_fraction=frac,min_m=e.min(),separation_m=norm(e[0]-e[1]))

class OffsetMatch:
    def __init__(self,home,n,s=None):
        self.home=home
        self.f=f=Family(home,n,False,s)
        self.s=s=f.s
        self.init=f.point(A)
        self.EA=sr.params(home,5).kc*s.L
        u,v=values(s.mesh,f.x)
        self.U=u@s.U;self.V=v@s.U
        self.delta=np.diff(self.U,axis=0)

        self.C=[]
        for weight in np.eye(len(f.x)-1):
            G=csr_matrix(slope_gram(s.mesh,f.x,weight))
            gram=s.U.T@(G@s.U)
            self.C.append((gram+gram.T)*.5)
        self.D=[np.column_stack([f.eta,sign*A*f.V])for sign in [1.,-1.]]
        self.mass=s.a['M']
        self.reg=np.outer(s.t,s.t)/(s.t@s.t)
    def side(self,y,i,T,derive):
        f=self.f;s=self.s;t=s.t
        E=self.D[i];e=f.T+E@y
        dx=f.lengths;de=np.diff(e)
        L=np.hypot(dx,de);c=dx/L;b=de/L
        W=np.diff(e[:,None]*self.V,axis=0)
        g=W.T@c-self.delta.T@b
        J=c[:,None]*self.delta+b[:,None]*W
        H=J.T@(J/L[:,None])
        H+=self.V.T@((np.diff(np.r_[0.,b,0.])*e)[:,None]*self.V)
        for ck,Ck in zip(c,self.C): H-=ck*Ck
        H=(H+H.T)*.5
        K=T*H
        K.flat[::len(g)+1]+=1.
        F=cho_factor(K)
        xt,xg=cho_solve(F,np.column_stack([t,g])).T

        p=s.mode.copy()
        for k in range(32):
            a=cho_solve(F,self.mass@p)
            p=a/(t@a)
            w=K@p;v=self.mass@p
            lam=(w@p)/(v@p)
            ev=norm(w-lam*v)/norm(w)
            if ev<5e-14:break
        if ev>5e-13:raise ArithmeticError(('first eigenpair',ev))
        obs=np.array([p@g,t@xg,g@xg])
        result=NS(e=e,g=g,K=K,H=H,p=p,omega=np.sqrt(lam),obs=obs,eigen_error=ev,iterations=k+1)
        if not derive:return result


        z=cho_solve(cho_factor(K-lam*self.mass+self.reg),g-obs[0]*t)
        z-=p*((v@z)/(v@p))
        err=norm(K@z-lam*(self.mass@z)-g+obs[0]*t)/norm(g)
        if err>1e-10:raise ArithmeticError(('adjoint',err))
        d=np.diff(E,axis=0)
        dc=(-c*b/L)[:,None]*d
        db=(c*c/L)[:,None]*d
        dl=b[:,None]*d
        dg=W.T@dc-self.delta.T@db+self.V.T@(-np.diff(np.r_[0.,c,0.])[:,None]*E)
        def dH(a,v):

            def normal(q):
                return (dc*(self.delta@q)[:,None]+db*(W@q)[:,None]+
                        b[:,None]*np.diff((self.V@q)[:,None]*E,axis=0))
            na=J@a;nv=J@v
            normpart=(na/L)@normal(v)+(nv/L)@normal(a)-(na*nv/L**2)@dl
            bend=np.array([a@(M@v) for M in self.C])
            end=(self.V@a)*(self.V@v)
            return normpart-bend@dc-np.diff(e*end)@db-b@np.diff(end[:,None]*E,axis=0)
        fac=np.array([z@H@p,xt@H@xg,xg@H@xg])
        result.dy=np.stack([p@dg-T*dH(z,p),xt@dg-T*dH(xt,xg),2.*xg@dg-T*dH(xg,xg)])
        result.dT=-fac
        result.adj_error=err
        return result
    def evaluate(self,y,T,derive=True):
        r,s=[self.side(y,i,T,derive)for i in range(2)]
        def combine(u,v,l):
            return np.stack([.5*(u[0]+v[0]),(u[0]-v[0])/(2*A),
                         (u[1]-v[1])/(2*A),(u[2]-v[2])/(4*A),l])
        g=combine(r.obs,s.obs,y[1:]@y[1:]-1.)
        g[0]-=beta
        sc=self.f.sc
        res=NS(f=g*sc,y=y,e=np.array([r.e,s.e]),sides=(r,s),T=T)
        if derive:
            res.j=combine(r.dy,s.dy,np.r_[0.,2*y[1:]])*sc[:,None]
            ft=combine(r.dT,s.dT,0.)*sc
            res.dy_dT=np.linalg.solve(res.j,-ft)
            res.ft=ft
        return res
    def solve(self,micro,archive=None):
        y=self.init.y
        history=[]
        for k in (0,*[v for v in STEPS if v<=micro]):
            T=self.EA*(1e-6*k)
            if k:y=y+previous.dy_dT*(T-previous.T)
            for j in range(12):
                cur=self.evaluate(y,T)
                sv=np.linalg.svd(cur.j,compute_uv=False)
                history.append(dict(step_micro=k,iteration=j,residual=top(cur.f),singular_min=sv[-1],
                    condition=sv[0]/sv[-1],height_m=y[0],**{'u%d'%p:y[p]for p in range(1,5)}))
                if top(cur.f)<1.e-12:break
                y=y-np.linalg.solve(cur.j,cur.f)
            if k==0:
                assert top(cur.j-self.init.j)<1e-9 and top(cur.e-self.init.e)<1e-12
                self.zero_delta=top(cur.j-self.init.j)
            if top(cur.f)>1e-10 or sv[-1]<1e-10:raise ArithmeticError(('matching',k,sv[-1],cur.f))
            previous=cur
        if micro!=k:raise ValueError(micro)
        if archive is not None:save(archive,'newton',history)
        return cur
    def differences(self,q):
        rows=[];y=q.y
        for h in (1e-5,1e-6):
            def val(z,T):return self.evaluate(z,T,False).f
            M=np.column_stack([val(y+h*v,q.T)-val(y-h*v,q.T)for v in np.eye(N_VAR)])/(2*h)

            scale=self.EA*1.e-3
            v=(val(y,q.T+h*scale)-val(y,q.T-h*scale))/(2*h)
            err=top(M-q.j)
            ef=top(v-scale*q.ft)
            rows.append(dict(step=h,geometry_error=err,scaled_tension_error=ef,zero_error=self.zero_delta))
            if max(err,ef)>2e-6:raise ArithmeticError(rows)
        return rows
    def checked(self,micro,archive):
        q=self.solve(micro,archive)
        save(archive,'jacobian',self.differences(q))

        frozen=self.evaluate(self.init.y,q.T,False)
        data=restrictions(self.f,q.e)
        geom=geometry(self.f,q.e)
        par,nodes,cal,tests=updates(self.home,geometry(self.f,q.e),micro*1.e-6)
        save(archive,'length_checks',tests)
        save(archive,'reassembled',cal)
        save(archive,'geometry',[r for p in geom.paths for r in p['points']])
        obs=[];dev=0.;herr=0.
        for i,(u,r)in enumerate(zip(q.sides,cal)):
            g=geom.paths[i]['coord']
            H=self.s.U.T@hessian(self.s.mesh,self.f.x,u.e)@self.s.U
            rel_g=norm(u.g-g)/norm(g)
            rel_H=norm(u.H-H)/norm(H)
            a,b,c=[float(r[k])for k in ('beta','Cta','Caa')]
            dev=max(dev,top(u.obs/[a,b,c]-1.),abs(u.omega/r['rest_frequency']-1.))
            herr=max(herr,rel_H)
            if max(rel_H,dev,rel_g,abs(q.T-r['tension_N']))>1.e-9:
                raise ArithmeticError((i,dev,rel_g,rel_H,q.T-r['tension_N']))
            v=frozen.sides[i]
            obs.append(dict(role=i,beta=u.obs[0],Cta=u.obs[1],Caa=u.obs[2],
                pre_adjustment_beta=v.obs[0],pre_adjustment_Cta=v.obs[1],pre_adjustment_Caa=v.obs[2],
                frequency=u.omega,relative_H=rel_H,relative_g=rel_g,first_error=u.eigen_error,
                adjoint_error=u.adj_error,stiffness_ratio=r['stiffness_min_ratio']))
        save(archive,'observations',obs)
        saved=dict(n_el=self.f.n*48,micro=micro,tension_N=q.T,
              height_m=q.y[0],scaled_residual=top(q.f),u1=q.y[1],u2=q.y[2],u3=q.y[3],u4=q.y[4],
              jacobian_min=np.linalg.svd(q.j,compute_uv=False)[-1],max_H= herr,max_independent=dev,
              shift_m=top(self.init.e-q.e),max_sensitivity_m_per_N=max(top(d@q.dy_dT)for d in self.D),
              min_stiffness=min(v['stiffness_ratio']for v in obs),**data)
        for k in ['beta','Cta','Caa']:
            f='pre_adjustment_'+k
            saved['frozen_'+k]=abs(obs[0][f]/obs[1][f]-1.)
            saved['matched_'+k]=abs(obs[0][k]/obs[1][k]-1.)
            if saved['matched_'+k]>1.e-9:raise ArithmeticError((k,saved))
        save(archive,'match',[saved])
        return NS(match=q,geom=geom,parameters=par,alternative=nodes,report=saved)

def check_fixed(home,base,folder,n=16):

    rows=records(base/'geometry.csv')
    e=np.array([[float(r['e_m'])for r in rows if int(r['profile'])==i]for i in [0,1]])
    src=records(base/'match.csv')[0]
    fam=Family(home,n,False)
    assert top(fam.x-np.array([float(v['x_m'])for v in rows if v['profile']=='0']))<1.e-12
    restrictions(fam,e)
    geo=geometry(fam,e)
    _,_,cl,tests=updates(home,geo,1.e-6*float(src['micro']))
    assert abs(cl[0]['tension_N']-float(src['tension_N']))<1.e-9
    out=dict(source_el=src['n_el'],target_el=n*48,micro=src['micro'],max_length_error=max(t['scaled_error']for t in tests))
    for k in ['beta','Cta','Caa']:
        out[k+'_P'],out[k+'_Q']=[r[k]for r in cl]
        out[k+'_relative']=abs(cl[0][k]/cl[1][k]-1.)
    save(folder,'transfer_static',cl)
    save(folder,'mesh_change',[out])
    return out

