from pathlib import Path
import sys
import numpy as np
from scipy.optimize import least_squares
from pairs import (CFG,ROOT,JOIN,TIP,Library,NS,profile,beta,rank,quadrature,actions,values,save,table,basis)
from evaluate import execute,stability
sys.path.insert(0,str(ROOT/'distinction'))
import station as st

class Locked:
    def __init__(self,s,lookup,integral):
        self.s=s
        self.lib=lib=Library(s)
        self.amp=float(lookup['amplitude_m'])
        self.start=np.r_[float(lookup['mean_m']),[float(lookup[f'v{j}_m']) for j in range(1,5)]]
        positions=[float(lookup[f'x{i}_m'])for i in range(1,5)]
        self.z=x=np.r_[0.,lib.inside[0],positions,JOIN,s.L]
        assert min(np.diff(x))>0.
        n=len(x)
        self.Q=np.eye(n)[np.arange(n-1)[:,None]+np.arange(2)].reshape(-1,n)
        self.D=np.diff(np.eye(n),axis=0)/np.diff(x)[:,None]
        u,y=values(s.mesh,x);d=np.diff(u,axis=0)/np.diff(x)[:,None]
        self.P=P=s.U.T@np.stack([v for i in range(n-1)for v in (d[i]-y[i],y[i+1]-d[i])],axis=1)
        self.B=s.mode@P
        self.R=s.t@P
        self.K=P.T@P
        self.integral=integral
        if integral:
            self.K=np.zeros_like(self.K)
            ids=[int(np.argmin(abs(lib.x-v))) for v in x]
            assert max(abs(lib.x[ids]-x))<1.e-10
            for i,(a,b) in enumerate(zip(ids,ids[1:])):
                _,r,k=lib.block(a,b)
                sl=slice(2*i,2*i+2)
                self.R[sl]=r
                self.K[sl,sl]=k
        self.H=np.zeros((n,5))
        self.H[:-1,0]=1.;self.H[2:6,1:]=np.eye(4)
        self.tip=np.zeros(n);self.tip[-1]=TIP
        self.R0=float(lookup['R_nmN'])*1.e-9
        self.A0=float(lookup['A_nmN'])*1.e-9
    def offset(self,x,sign):
        h=self.H.copy();h[:,1:]*=sign
        return self.tip+h@x,h
    def quantities(self,x,sign):
        e,h=self.offset(x,sign)
        t=self.D@e
        c=1./np.hypot(1.,t)
        w=(self.Q@e)*c.repeat(2)
        J=(self.Q*c.repeat(2)[:,None]-((self.Q@e)*(t*c**3).repeat(2))[:,None]*self.D.repeat(2,axis=0))@h
        q=np.r_[self.B@w,self.R@w,w@self.K@w]
        return q,np.stack([self.B,self.R,2.*self.K@w])@J
    def system(self,x):
        a,da=self.quantities(x,1.)
        b,db=self.quantities(x,-1.)
        scale=np.array([beta,beta,self.R0,self.A0,self.amp**2])
        val=np.r_[a[0]-beta,b[0]-beta,a[1:]-b[1:],x[1:]@x[1:]-self.amp**2]
        J=np.vstack([da[0],db[0],da[1:]-db[1:],np.r_[0.,2.*x[1:]]])
        return val/scale,J/scale[:,None]
    def solve(self):
        res=least_squares(lambda y:self.system(y)[0],self.start,
                   jac=lambda y:self.system(y)[1],xtol=2.e-14,ftol=2.e-14,gtol=2.e-14,max_nfev=100)
        x=res.x
        a,j=self.system(x)
        eps=1.e-5
        derivative=np.stack([(self.system(x+d)[0]-self.system(x-d)[0])/(2.*eps) for d in np.eye(5)*eps],axis=1)
        jac_error=np.max(abs(j-derivative))
        assert jac_error<1.e-7
        e=np.stack([self.offset(x,k)[0]for k in (1.,-1.)])
        result=dict(equality='integral'if self.integral else'discrete',mean_m=x[0],amplitude_m=self.amp,
                    **{f'v{i+1}_m':v for i,v in enumerate(x[1:])},
                    residual=max(abs(a)),rank=rank(j),jac_error=jac_error,calls=res.nfev,solver_code=res.status)
        assert result['residual']<=CFG['max_residual'] and result['rank']>CFG['min_rank']
        assert e.min()>=0. and np.array_equal(e[0,[0,1,-2,-1]],e[1,[0,1,-2,-1]])
        return e,result

def pairdata(s,lookup,integral,stage):
    model=Locked(s,lookup,integral)
    e,row=model.solve()
    paths=[profile(s,model,z,i,stage)for i,z in enumerate(e)]
    for part in paths:
        part['record']['case']='locked'
        for point in part['points']:point['case']='locked'
    geom=NS(s=s,x=model.z,name='locked',variant=stage,div=s.div,b=s.b,paths=paths)
    paths=geom.paths
    acts=[actions(geom.x,q)for q in e]
    a,b=acts
    check=[]
    endpoint=max(abs(a.F[[0,-1],:]-b.F[[0,-1],:]).max(),abs(a.M[[0,-1]]-b.M[[0,-1]]).max())
    assert endpoint<1.e-12 and max(abs(a.lengths-b.lengths))<1.e-12
    data=[g['record']for g in paths]
    qd=[p['coord']for p in paths]
    row.update(end_error=endpoint,segment_error_m=max(abs(a.lengths-b.lengths)),length_m=a.total,
               FE_distance=np.linalg.norm(qd[0]-qd[1])/np.sqrt(.5*sum(q@q for q in qd)))
    for name in ['beta','exact_aa','exact_ta','Caa','Cta']:
        row['difference_'+name]=abs(data[0][name]/data[1][name]-1.)
    cols=['exact_aa','exact_ta']if integral else['Caa','Cta']
    assert max(row['difference_'+k]for k in cols+['beta'])<=CFG['max_residual']
    assert max(abs(r['beta']/beta-1.)for r in data)<=CFG['max_residual']
    for i,r in enumerate(data):
        assert r['max_chord_fraction']<=CFG['chord_fraction'] and r['max_angle_deg']<=CFG['max_deg']
        qa,qb=quadrature(s,geom.x,e[i])
        qref=[r['exact_aa'],r['exact_ta']]
        assert max(abs(qb/qref-1))<1.e-10
        x=geom.x
        U,V=values(s.mesh,x)
        u=U@s.physical;phi=V@s.physical
        def gamma(t):
            return np.hypot(np.diff(x-e[i]*np.sin(t*phi)),np.diff(t*u+e[i]*np.cos(t*phi)))
        def fd(t):return np.sum(gamma(-t)-gamma(t))/(2*t)
        err=abs((4*fd(.001)-fd(.002))/(3.*r['beta'])-1)
        assert err<2.e-7
        A=acts[i]
        check.append(dict(stage=stage,profile=i,beta_rel_target=abs(r['beta']/beta-1),beta_fd_rel=err,
            max_segment_m=max(abs(a.lengths-b.lengths)),gauss12_rel=max(abs(qa/qref-1)),gauss24_rel=max(abs(qb/qref-1)),
            force_xy=max(abs(np.sum(A.F,axis=0))),moment_m=abs(x@A.F[:,1]+A.M.sum()),
            FE_self_rel=r['rel_aa'],FE_cross_rel=r['rel_ta']))
    return geom,row,check

def station_test(pair,out):
    s=pair.s
    curves=[[st.curve(s,r)for r in pair.paths]]
    grid=np.linspace(0.,s.L,CFG['grid_points'])
    res=[]
    for eps in CFG['force_error']:
        best=st.solve(curves,eps,grid)
        x=best['position_m']
        exact=np.array([st.curve_exact(s,p,x)for p in pair.paths])
        interior=max(exact)/(1+eps)-min(exact)/(1-eps)
        assert abs(interior-best['min_gap_nmN'])<1.e-3
        res.append(dict(**best,plus_integral_nmN=exact[0],minus_integral_nmN=exact[1],
                      direct_half_nmN=.5*interior))
    save(out,'station',res)

def check_end(home,where,mode):
    early=mode!='full'
    row=table(where/('pilot'if early else'selection'),'winner')[0]
    tests=[('pilot',True),('pilot',False)]if early else [('primary',True),('refined',True),('refined',False)]
    for stage,integral in tests:
        dest=where/('locked'if integral else'discrete')
        s=basis(5,CFG['mesh'][stage][0])
        data=pairdata(s,row,integral,stage)
        print(stage,integral,'functional residual',data[1]['residual'],'Jacobian FD',data[1]['jac_error'],flush=True)
        if mode=='tests':continue
        station_test(data[0],dest/stage)
        lo,up=execute(home,dest,stage,row,prepared=data)
        stability(dest,stage)
        if not early and lo<=CFG['level_pct']<up:
            execute(home,dest,stage,row,True,prepared=data)
            stability(dest,stage+'_tight')
if __name__=='__main__':
    check_end(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])

