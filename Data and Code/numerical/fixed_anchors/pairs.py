from pathlib import Path
import itertools,sys,json,time
import numpy as np
from scipy.optimize import root,brentq
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'equal'))
from construction import basis,beta,product,values,actions,trace,routes,NS,table,save,stations,rank,mm,sr
CFG=json.loads((HERE/'settings.json').read_text('utf8'))
JOIN=CFG['plateau_m']
TIP=CFG['tip_m']
def grid5():
    z=stations()
    inside=z[z<JOIN-1.e-8]
    assert len(inside)==CFG['station_count']
    return inside

class Library:






    def __init__(self,s):
        self.s=s
        self.inside=grid5()
        self.x=x=np.r_[0.,self.inside,JOIN,s.L]
        self.full=np.unique(np.r_[x,stations()])
        self.width=routes.chord(self.full)
        U,V=values(s.mesh,x)
        u=U@s.physical;v=V@s.physical
        self.cache={}
        self.u=u;self.v=v
        self.tail=self.block(len(x)-2,len(x)-1)
    def block(self,j,k):
        if (j,k) in self.cache:return self.cache[j,k]
        s=self.s;l,r=self.x[[j,k]]
        zz=np.r_[l,s.st[(s.st>l)&(s.st<r)],r]
        EI=np.interp(zz,s.st,s.EI)
        S=(self.u[k]-self.u[j])/(r-l)
        B=np.array([S-self.v[j],self.v[k]-S])
        w=(zz-l)/(r-l)
        vals=[1-w,w]
        R=np.array([product(zz,a,s.L-zz,EI) for a in vals])
        K=np.array([[product(zz,a,b,EI) for a in vals]for b in vals])
        assert np.max(abs(K-K.T))<1.e-20 and np.linalg.det(K)>0
        self.cache[j,k]=B,R,K
        return self.cache[j,k]
    def case(self,index):
        return Section(self,index)

class Section:
    def __init__(self,lib,index):
        self.lib=lib
        ends=[0]+[j+1 for j in index]+[len(lib.x)-2]
        self.x=x=lib.x[ends]
        self.z=z=np.r_[x,lib.s.L]
        self.index=index
        BB,RR,KK=[np.array(a)for a in zip(*(lib.block(j,k)for j,k in zip(ends,ends[1:])))]
        self.BB=BB;self.RR=RR;self.KK=KK
        self.taper=lib.s.L-JOIN
        self.H=np.eye(6)[:,1:5]
        self.D=np.diff(self.H,axis=0)/np.diff(x)[:,None]
        self.W=W=np.stack([self.H[:-1],self.H[1:]],axis=1)
        raw=np.einsum('sji,jik->sjk',np.stack([BB,RR,KK.sum(axis=1)],axis=0),W)
        self.scale=np.linalg.norm(raw.sum(axis=1),axis=1)
        self.G=raw/self.scale[:,None,None]
        _,sv,v=np.linalg.svd(self.G.sum(axis=1),full_matrices=True)
        self.tangratio=sv[-1]/sv[0]
        vv=v[-1]
        self.tangent=vv if vv[np.argmax(abs(vv))]>0 else -vv
    def f(self,y,amp):
        t=self.D@y
        c=1./np.hypot(1.,t)
        vec=np.array([c,c,c*c])
        dc=np.array([-t*c**3,-t*c**3,-2.*t*c**4])
        mul=self.G@y
        fun=(vec*mul).sum(axis=1)
        J=(vec[:,:,None]*self.G).sum(axis=1)+(dc*mul)@self.D
        return np.r_[fun/amp,y@y/amp**2-1.],np.vstack([J/amp,2*y/amp**2])
    def setup(self,v):
        slope=self.D@v
        c=1./np.hypot(1.,slope)
        b,r,K=self.lib.tail
        mass=c@self.BB.sum(axis=1)
        def residual(h):
            return h*mass+(b[0]*h+b[1]*TIP)/np.hypot(1.,(TIP-h)/self.taper)-beta
        h=brentq(residual,0.,3.,xtol=3.e-15,rtol=2.e-15)
        e0=np.r_[h+ self.H@v,TIP]
        e1=np.r_[h- self.H@v,TIP]
        d=np.diff(self.z)
        vals=np.stack([e0,e1])
        coeff=(vals[:,:-1,None]*np.array([1.,0.])+vals[:,1:,None]*np.array([0.,1.]))/np.hypot(1.,np.diff(vals)/d)[:,:,None]
        KK=np.concatenate([self.KK,[K]])
        aa=np.einsum('rij,ijk,rik->r',coeff,KK,coeff)
        ta=np.einsum('rij,ij->r',coeff,np.vstack([self.RR,r]))
        betas=np.einsum('rij,ij->r',coeff,np.vstack([self.BB,b]))
        diff=coeff[0]-coeff[1]
        dist=np.sqrt(np.einsum('ij,ijk,ik',diff,KK,diff)/aa.mean())
        length=np.hypot(d,np.diff(vals))
        maxangle=np.rad2deg(np.arctan(np.abs(np.diff(vals)/d).max()))
        maxfrac=max((np.interp(self.lib.full,self.z,u)/self.lib.width).max()for u in vals)
        err=max(abs(betas/beta-1.).max(),abs(aa[0]/aa[1]-1.),abs(ta[0]/ta[1]-1.))
        return dict(mean_m=h,min_m=vals.min(),max_fraction=maxfrac,angle_deg=maxangle,
                    length_m=length[0].sum(),segment_rel=max(abs(length[0]/length[1]-1.)),
                    beta=betas[0],R_nmN=ta[0]*1.e9,A_nmN=aa[0]*1.e9,obs_rel=err,distance=dist),vals
    def solve(self,a,seed=None):
        ini=a*self.tangent if seed is None else seed
        ret=root(self.f,ini,args=(a,),jac=True,tol=1.e-12)
        y=ret.x
        if np.dot(y,self.tangent)<0:y=-y
        val,j=self.f(y,a)
        stats,e=self.setup(y)
        row=dict(**{f'x{i+1}_m':t for i,t in enumerate(self.x[1:-1])},amplitude_m=a,
            **{f'v{i+1}_m':t for i,t in enumerate(y)},**stats,rank0=self.tangratio,rank=rank(j),
            residual=max(abs(val)),solver_code=int(ret.status),calls=ret.nfev)
        valid=[('residual',max(row['residual'],row['obs_rel'],row['segment_rel'])<=CFG['max_residual']),
               ('rank',min(row['rank0'],row['rank'])>CFG['min_rank']),('side',row['min_m']>=0),
               ('chord',row['max_fraction']<=CFG['chord_fraction']),('angle',row['angle_deg']<=CFG['max_deg'])]
        row['rejected_by']='|'.join(k for k,ok in valid if not ok)
        row['eligible']=int(not row['rejected_by'])
        return row,e

def search(out,small=False):
    t=time.monotonic()
    s=basis(5,CFG['mesh']['pilot'if small else 'primary'][0])
    lib=Library(s)
    results=[];best=None
    choices=itertools.combinations(range(len(lib.inside)),4)
    if small:choices=itertools.islice(choices,0,None,137)
    for index in choices:
        case=lib.case(index)
        for amp in CFG['amplitude_m']:
            row,e=case.solve(amp)
            row['attempt']=len(results)+1
            results.append(row)
            if row['eligible'] and (best is None or row['distance']>best['distance']):best=row
    assert best is not None
    if not small:assert len(results)==7280
    save(out,'trials',results)
    save(out,'winner',[best])
    print('Static trials',len(results),'eligible',sum(a['eligible']for a in results),
          'selected',best['attempt'],'distance',best['distance'],'seconds',time.monotonic()-t,flush=True)
    return best

def quadrature(s,x,e):

    cuts=np.unique(np.r_[s.st,x]);interval=np.diff(cuts)
    left=cuts[:-1];right=cuts[1:]
    ans=[]
    for order in (12,24):
        u,w=np.polynomial.legendre.leggauss(order)
        p=(left+right)[:,None]/2+interval[:,None]*u/2.
        j=np.searchsorted(x,p)-1
        c=1./np.hypot(1.,np.diff(e)/np.diff(x))
        a=np.interp(p,x,e)*c[j]
        h=interval[:,None]*w/2./np.interp(p,s.st,s.EI)
        ans.append(np.array([(a*a*h).sum(),(a*(s.L-p)*h).sum()]))
    return ans

def profile(s,section,e,role,stage):


    z=trace(s,'matched',section.z,e,stage,0)
    z['record']['profile']=role
    for w in z['points']:w['profile']=role
    return z

def assemble(lookup,stage,frozen=None):
    div,N=CFG['mesh'][stage]
    s=basis(5,div)
    lib=Library(s)
    index=[int(np.argmin(abs(lib.inside-float(lookup[f'x{i}_m']))))for i in range(1,5)]
    group=lib.case(index)
    assert np.max(abs(group.x[1:-1]-np.array([float(lookup[f'x{i}_m'])for i in range(1,5)])))<1.e-10
    y=np.array([float(lookup[f'v{i}_m'])for i in range(1,5)])
    amp=float(lookup['amplitude_m'])
    if frozen is None:
        row,e=group.solve(amp,y)
        assert row['eligible']
    else:
        e=np.array(frozen);row={}
    paths=[profile(s,group,arm,i,stage if frozen is None else 'frozen')for i,arm in enumerate(e)]
    pair=NS(s=s,x=group.z,name='matched',variant=stage,div=s.div,b=s.b,paths=paths)
    sat=[p['record']for p in paths]
    check=[]
    lens=np.hypot(np.diff(pair.x),np.diff(e))
    assert max(abs(lens[0]-lens[1]))<1.e-12 and np.array_equal(e[0,[0,-1]],e[1,[0,-1]])
    for i,r in enumerate(sat):
        assert r['max_chord_fraction']<=CFG['chord_fraction'] and r['max_angle_deg']<=CFG['max_deg']
        qa,qb=quadrature(s,pair.x,e[i])
        qref=[r['exact_aa'],r['exact_ta']]
        new=actions(pair.x,e[i])

        A,B=values(s.mesh,pair.x)
        u=A@s.physical
        phi=B@s.physical
        def cross(t):
            disp=pair.x-e[i]*np.sin(t*phi)
            height=t*u+e[i]*np.cos(t*phi)
            return np.hypot(np.diff(disp),np.diff(height))
        def fd(t):return np.sum(cross(-t)-cross(t))/(2*t)
        a0=fd(.002);a1=fd(.001)
        accel=(4.*a1-a0)/3.
        check.append(dict(stage=stage,profile=i,rank_tested=int(frozen is None),beta_rel_target=abs(r['beta']/beta-1),
                beta_fd_rel=abs(accel/r['beta']-1),max_segment_m=max(abs(lens[0]-lens[1])),
                gauss12_rel=max(abs(qa/qref-1)),gauss24_rel=max(abs(qb/qref-1)),
                gauss_diff=max(abs(qa/qb-1)),force_xy=max(abs(np.sum(new.F,axis=0))),
                moment_m=abs(pair.x@new.F[:,1]+new.M.sum()),FE_self_rel=r['rel_aa'],FE_cross_rel=r['rel_ta']))
        assert max(abs(qb/qref-1))<1.e-10 and check[-1]['beta_fd_rel']<2.e-7
        if frozen is None:
            assert abs(r['beta']/beta-1.)<=CFG['max_residual']
    assert max(abs(sat[0][k]/sat[1][k]-1.)for k in ['exact_aa','exact_ta','path_m'])<=CFG['max_residual']
    if frozen is None:assert max(abs(sat[0]['beta']/sat[1]['beta']-1.),row['residual'])<=CFG['max_residual']
    return pair,row,check

def modules(out):
    s=basis(5,2);lib=Library(s)
    sub=lib.case([2,7,11,14])
    y=np.array([.13,-.16,.17,-.11])
    f,j=sub.f(y,.30)
    assert max(abs(f[:3]+sub.f(-y,.30)[0][:3]))<1.e-14
    FD=np.stack([(sub.f(y+u,.30)[0]-sub.f(y-u,.30)[0])/2.e-6 for u in np.eye(4)*1.e-6],axis=1)
    assert np.max(abs(j-FD))<1.e-8
    row,e=sub.solve(.30)
    assert row['eligible'],row
    pair,q,test=assemble(row,'pilot')
    gap=0.
    for i,v in enumerate(pair.paths):
        d=v['record']
        gap=max(gap,abs(d['exact_aa']*1.e9/q['A_nmN']-1.),abs(d['exact_ta']*1.e9/q['R_nmN']-1.))
    assert gap<1.e-11

    sigma=e.copy()
    sigma[0,3]+=.003
    assert np.max(abs(np.diff(np.hypot(np.diff(sub.z),np.diff(sigma)),axis=0)))>1.e-7
    save(out,'checks',test)
    print('Odd residual and finite difference passed. Max Jacobian and statics error',np.max(abs(j-FD)),gap)

if __name__=='__main__':
    mode=sys.argv[1];out=Path(sys.argv[2])
    if mode=='tests':modules(out)
    elif mode in ('smoke','full'):search(out,mode=='smoke')
    else:raise ValueError(mode)

