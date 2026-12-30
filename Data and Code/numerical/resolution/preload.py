from switches import *
from scipy.linalg import solve_triangular,eigh
from scipy.sparse import csr_matrix
from factorized import nodal as nodal_svd
from numpy.linalg import norm
from functools import lru_cache

def slope_gram(mesh,x,c):

    t,w=np.polynomial.legendre.leggauss(3);t=(t+1.)/2
    mat=np.zeros((2*len(mesh),2*len(mesh)))
    cuts=np.unique(np.r_[mesh,x])
    for left,right in zip(cuts[:-1],cuts[1:]):
        j=np.searchsorted(x,(left+right)/2.)-1
        i=np.searchsorted(mesh,(left+right)/2.)-1
        l,r=mesh[i:i+2];h=r-l
        a=(left-l+t*(right-left))/h
        V=np.array([6*a*(a-1)/h,(1-a)*(1-3*a),6*a*(1-a)/h,a*(3*a-2)])
        mat[2*i:2*i+4,2*i:2*i+4]+=(V*(w*(right-left)*c[j]*.5))@V.T
    return mat[2:,2:]

def hessian(mesh,x,e):

    u,v=values(mesh,x)
    geo=actions(x,e);c,s=geo.dirs.T
    diff=np.diff(e[:,None]*v,axis=0)
    normal=c[:,None]*np.diff(u,axis=0)+s[:,None]*diff
    J=normal.T@(normal/geo.lengths[:,None])
    J-=slope_gram(mesh,x,c)
    J+=v.T@((geo.F[:,1]*e)[:,None]*v)
    assert norm(J-J.T)<1.e-12*norm(J)
    return .5*(J+J.T)

def unit():


    ell=2.0;de=.35;c,s=np.array([ell,de])/np.hypot(ell,de)
    assert abs((c*ell+s*de)**2/np.hypot(ell,de)-ell*c-s*de)<1.e-12
    x=np.array([0.,ell]);e=np.array([.8,.8])

    a=np.array([ell**2/2.,ell])
    assert abs(a@hessian(x,x,e)@a+ell**3/12)<1.e-13

def check(s,x,path,H,i):


    cuts=np.unique(np.r_[s.mesh,x])
    ends=np.searchsorted(cuts,x)
    ug,vg=values(s.mesh,x)
    zz,weights=np.polynomial.legendre.leggauss(10)
    dx=np.diff(cuts)
    xq=cuts[:-1,None]+dx[:,None]*(zz+1.)*.5
    e=path['arm'];length=actions(x,e).lengths
    c,b=actions(x,e).dirs.T
    q=s.mesh/s.L
    lines=[]
    for wave in [0.,.5,2.5]:
        if wave==0.:
            displacement=s.L*q*q/2.;theta=q
        else:
            phase=wave*np.pi
            displacement=s.L*(1.-np.cos(phase*q))/phase;theta=np.sin(phase*q)
        u=np.column_stack([displacement,theta]).ravel()[2:]
        from scipy.interpolate import CubicHermiteSpline
        slopes=CubicHermiteSpline(s.mesh,displacement,theta)(xq,nu=1)
        angle=vg@u
        avg=dx[:,None]*weights/2.
        def add(y):
            prefix=np.r_[0.,np.cumsum((y*avg).sum(axis=1))]
            return np.diff(prefix[ends])
        psi=(c*np.diff(ug@u)+b*np.diff(e*angle))/length
        def variance(offset):
            out=[]
            for j in range(len(psi)):
                m=psi[j]+offset
                group=slice(ends[j],ends[j+1])
                out.append(-c[j]*np.sum(((slopes[group]+offset)-m)**2*avg[group])-
                       b[j]*np.diff(e[j:j+2]*(angle[j:j+2]+offset-m)**2)[0])
            return sum(out)

        def increments(h):
            X=np.diff(x)+add(-2.*np.sin(.5*h*slopes)**2)-np.diff(e*np.sin(h*angle))
            Y=add(np.sin(h*slopes))+np.diff(e*np.cos(h*angle))
            return np.hypot(X,Y)-length
        exact=u@H@u;first=-path['load']@u
        assert max(abs(variance(0.)-exact),abs(variance(.8)-exact))<1e-8
        def fd(h):
            p,q=integrals(h)
            return (p-q)/(2*h),(p+q)/h**2
        def integrals(h):return sum(increments(h)),sum(increments(-h))
        v0=np.array(fd(.005));v1=np.array(fd(.0025));v2=np.array(fd(.00125))
        a=(4.*v1-v0)/3.;b0=(4.*v2-v1)/3.
        err=abs(b0[1]-exact)/max(1.,abs(exact))
        e1=abs(b0[0]-first)/max(1.,abs(first))
        assert err<2e-7 and e1<1e-8
        lines.append(dict(route=i,wave=wave,virtual_work=first,first_difference=b0[0],first_error=e1,
             second_variation=exact,weighted_form=variance(0.),rotated_form=variance(.8),
             h_005=v0[1],h_0025=v1[1],h_00125=v2[1],coarse_extrapolation=a[1],
             fine_extrapolation=b0[1],scaled_error=err))
    return lines

def updates(home,geom,strain):
    p=sr.params(home,5);s=geom.s;L0=geom.paths[0]['record']['path_m']
    EA=L0*params(p,geom,'length')[0].kc
    tension=EA*strain
    bmodels=[];details=[];test=[]
    for i,path in enumerate(geom.paths):
        H=hessian(s.mesh,geom.x,path['arm'])
        test.extend(check(s,geom.x,path,H,i))
        Z=s.U.T@H@s.U
        Z=.5*(Z+Z.T)
        a=np.linalg.eigvalsh(Z)
        K=np.eye(len(Z))+tension*Z
        minK=1.+tension*a.min()
        if minK<=0.:raise ArithmeticError(('reference stiffness',strain,minK))
        R=solve_triangular(np.linalg.cholesky(K).T,np.eye(len(Z)))
        B=path['base']
        for key in ['M','S','G']:
            Y=R.T@B[key]@R;B[key]=.5*(Y+Y.T)
        B['Q']=R.T@B['Q']
        b=s.b.copy();b['K']=s.b['K']+csr_matrix(tension*H)
        bmodels.append(b)

        mu,V=eigh(B['M'],subset_by_index=[len(Z)-1,len(Z)-1])
        tip,g=B['Q'][:,:2].T
        beta=(g@V[:,-1])/(tip@V[:,-1])
        R0=path['record']
        details.append(dict(role=i,strain=strain,EA_N=EA,tension_N=tension,
             min_eigen_m_N=a[0],max_eigen_m_N=a[-1],stiffness_min_ratio=minK,
             stiffness_max_ratio=1.+tension*a[-1],congruence_defect=norm(R.T@K@R-np.eye(len(Z)),ord=np.inf),
             initial_beta=R0['beta'],initial_Caa=R0['Caa'],initial_Cta=R0['Cta'],
             beta=beta,Caa=g@g,Cta=tip@g,rest_frequency=1/np.sqrt(mu[0])))
        if not strain:
            for key in ('beta','Caa','Cta'):assert abs(details[-1][key]/R0[key]-1.)<1.e-9
    @lru_cache(None)
    def nodal(i,om):return nodal_svd(bmodels[i],om)
    return p,nodal,details,test

def testonly(home,dest):
    unit()
    for n in [8,12]:
        geom=locked(home,n)
        par,fun,cal,checkrows=updates(home,geom,0.)
        save(dest,'zero_'+str(n),cal);save(dest,'fd_'+str(n),checkrows)
        print(n,'max',max(r['scaled_error']for r in checkrows),flush=True)

def run_case(job):
    home,dest,div,h,micro=job
    start=tic();condition='n%d_e%d'%(48*div,micro)
    output=dest/condition
    geom=locked(home,div)
    p,modes,cal,testrows=updates(home,geom,micro*1.e-6)
    save(output,'initial_balance',cal);save(output,'length_checks',testrows)
    print(condition,'tension',cal[0]['tension_N'],'minimum stiffness',min(v['stiffness_min_ratio']for v in cal),flush=True)
    seeds,frozen,_=design_input(home,div)
    z=Design(p,geom,h,4)
    save(output,'starts',[dict(owner=i,k_kNm=k,d_kNsm=d)for i,(k,d)in seeds.items()])
    for i in range(3):z.bound(i,seeds[i])
    for i in range(3):
        for j in range(2):z.register(0,i,j,z.winners[i])
    for j in range(2):z.register(1,2,j,frozen[2])
    dump_analysis(z,output)
    rho,err=periodic(z,output,1,1,modes)
    save(output,'nodal_svd',[dict(route=i,Omega=om,**modes(i,om).stats) for i in (0,1)for om in mm.speeds])
    L,U=[100.*(q-1)for q in z.estimates[2]]
    data=[r for r in records(output/'transfer.csv')if int(r['method'])==1]
    lo,hi=[max(float(r['loss_'+k+'_pct'])for r in data)for k in ('low','high')]
    assert L<=hi+1e-7
    out=dict(condition=condition,div=div,H=h,strain=micro*1.e-6,tension_N=cal[0]['tension_N'],
            k_kNm=z.winners[2][0],d_kNsm=z.winners[2][1],joint_low_pct=L,joint_high_pct=U,
            preset_low_pct=lo,preset_high_pct=hi,rho_max=rho,max_error=err,
            min_stiffness_ratio=min(r['stiffness_min_ratio']for r in cal))
    for k in ['beta','Caa','Cta']:
        a,b=[v[k]for v in cal]
        out[k+'_signed_pct']=100.*(a/b-1.)
        out[k+'_half_relative_pct']=100.*abs(a-b)/(a+b)
    save(output,'decision',[out])
    print('Done',condition,round(tic()-start,3),L,U,lo,hi,flush=True)
    return out

def run(home,dest,small,workers):
    unit()
    tasks=[(home,dest,8,6,100)]if small else [(home,dest,n,h,k)for n,h in [(8,6),(12,8)]for k in [100,500]]
    if small or workers==1:out=list(map(run_case,tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(workers,len(tasks)))as pool:out=list(pool.map(run_case,tasks))
    save(dest,'preload',out)

if __name__=='__main__':
    if '--tests'in sys.argv:testonly(Path(sys.argv[1]),Path(sys.argv[2]))
    else:run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv,int(sys.argv[3]))

