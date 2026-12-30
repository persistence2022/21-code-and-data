from setpoint_check import need,read,write,stamp,nearest,D
from setting_limits import Mapped,replay
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from math import floor,ceil
from itertools import product
SIGNS=((-1,1,0),(1,-1,1))
CORNERS=tuple(product((-1,1),repeat=2))
TARGET=1.0010000003
def transform(r,t):
    u,v=r[:2]
    return np.array([1+u*t*1.e-6,1+v*t*1.e-6])
def realized(pair,key,ppm):
    return tuple(float(D(str(x))*D(1000000+d*int(ppm))/1000000)for x,d in zip(pair,key[:2],strict=True))
def rounded(pt):return tuple(str(nearest(str(v),4))for v in pt[:2])
def endpoints(value):return floor(float(value)-.6),ceil(float(value)+3.5)
def local(raw,cap,start):
    scale=np.array([1.,.1,100.])
    def gap(x):
        v=start+scale*x
        return np.array([1.e6*(1.-M.gain((v[:2]*transform(key,v[2]))[None,:])[0]/cap)
                         for key,M in zip(SIGNS,raw,strict=True)])
    res=minimize(lambda x:-x[2],np.zeros(3),method='SLSQP',jac=lambda x:np.array([0.,0.,-1.]),
        constraints=[dict(type='ineq',fun=gap)],
        bounds=list(zip((np.array([0.,80.,0.])-start)/scale,(np.array([2000.,210.,1000.])-start)/scale)),
        options={'ftol':1.e-9,'eps':1.e-5,'maxiter':80})
    values=start+scale*res.x
    need(np.isfinite(values).all()and -1.e-9<=values[2]<=1000+1.e-9,'Invalid proposal')
    return values,res,gap(res.x)
def channel(z,key,info):
    i=key[2]
    need((int(info['k_permille']),int(info['d_permille']),int(info['route']))==key,'Witness order')
    return z.system[i][float(info['Omega'])],z.sets[i],int(info['sector'])-1
def preferred(z,key,info,pt):
    import peak_budget as api
    import limits
    y,p,j=channel(z,key,info)
    k,d=pt[:2]*transform(key,pt[2])
    center=float(info['omega'])
    s=limits.System(y,p,1.,api.mm.rv,k,d,j)
    def loss(w):
        x=np.linalg.solve(s.coefficient(w)[0],s.R[:,s.center])
        return -np.linalg.norm(s.R.T@x)*1.e6
    opt=minimize_scalar(loss,method='bounded',bounds=(center-.04,center+.04),options={'xatol':1.e-10})
    need(opt.success and 5<opt.x<9,'Local carrier')
    return float(opt.x)
def propose(z,info,reference,old):
    import peak_budget as api
    import limits
    from operator_check import iterative
    start=np.r_[np.asarray(old,float),900.]
    history=[];lookup=[]
    for stage in range(2):
        raw=[];records=[]
        for key,a in zip(SIGNS,info,strict=True):
            y,p,j=channel(z,key,a)
            w=float(a['omega'])if stage==0 else preferred(z,key,a,start)
            U,err,sk,its=iterative(y,w,8)
            need(max(err,sk)<1.e-10,'Open response iteration')
            raw.append(limits.Point(y,p,U,w,j,1.,api.mm.rv,1.,1.))
            records.append(dict(step=stage+1,route=key[2],Omega=y.om,sector=j+1,omega=w,
                                residual=err,skew=sk,iterations=its))
        if stage==0:original=raw
        values,res,slack=local(raw,1.001*reference,start)
        history.append(dict(step=stage+1,initial_k=start[0],initial_d=start[1],initial_ppm=start[2],
             k_kNm=values[0],d_kNsm=values[1],ppm=values[2],slack_P_ppm=slack[0],slack_Q_ppm=slack[1],
             success=int(res.success),status=res.status,steps=res.nit,evaluations=res.nfev))
        lookup.extend(records)
        start=values
    return rounded(values),endpoints(values[2]),history,lookup,original,raw
def exclusion(z,info,freq,limit,point,raw,ppm):

    import peak_budget as api
    import limits,bandcover
    from operator_check import iterative
    cap=np.nextafter(limit,np.inf)
    first=[];second=[];detail=[]
    for key,a,r,M in zip(SIGNS,info,freq,raw,strict=True):
        y,p,j=channel(z,key,a)
        w=float(r['omega'])
        U,e,sk,its=iterative(y,w,8)
        V,ds,db=bandcover._direct(y,w)
        sc=transform(key,ppm)
        scaled=limits.Point(y,p,U,w,j,1.,api.mm.rv,*sc)
        actual=limits.Point(y,p,V,w,j,1.,api.mm.rv,1.,1.)
        first.append(api.mm.Anchor(scaled,cap));second.append(Mapped(actual,sc,cap))
        test=np.asarray([point,[0.,80.],[2000.,210.],[0.,210.],[2000.,80.],[854.3,123.4]],float)
        x=scaled.gain(test);y1=actual.gain(test*sc);y2=M.gain(test*sc)
        rel=max(np.max(abs(x/y1-1)),np.max(abs(x/y2-1)))
        need(max(e,sk,ds,db,rel)<1.e-10,'Frequency assembly')
        detail.append(dict(route=key[2],u=key[0],v=key[1],Omega=y.om,sector=j+1,omega=w,ppm=ppm,
                gain=x[0],mapped_gain=y1[0],relative=rel,points=len(x),
                iterative_res=e,iterative_symmetry=sk,direct_res=ds,direct_symmetry=db,reference=cap))
    success,pos,q=api.mm.eb.cover(first,TARGET)
    def record(method,t):
        return dict(method=method,ppm=ppm,complete=int(success),target=TARGET,minimum=t[0],
            area=t[1],leaves=t[2],depth=t[3],boxes=t[4],evaluations=t[5])
    records=[record('scaled',q)]
    if success:
        records.append(record('mapped',replay(second,TARGET)))
        need(all(r['minimum']>=TARGET and abs(r['area']-260000.)<1.e-6 for r in records),'Rectangle')
    return success,records,detail

def stationarity(rotor,info,theta,freq,cap):



    from scipy.optimize import least_squares
    from scipy.linalg import lu_factor,lu_solve
    import peak_budget as api
    import limits
    base=np.r_[theta,list(freq)]
    sizes=np.array([1.,.3,100.,.001,.001])
    def derivatives(pt,key,a,w):
        y,p,j=channel(rotor,key,a)
        sc=transform(key,pt[2])
        k,d=pt[:2]*sc
        s=limits.System(y,p,1.,api.mm.rv,k,d,j)
        M,E,_=s.coefficient(w)
        lu=lu_factor(M)
        g=lu_solve(lu,s.R[:,s.center])
        v=s.R.T@g
        h=np.linalg.norm(v)

        adj=lu_solve(lu,s.R@(v.conj()/h),trans=1)
        ix=np.arange(y.L)*(y.m+1)+y.m
        q=-adj[ix]*g[ix]*1000./p.kc
        z=q.sum().real*sc[0]
        r=(1j*q*(s.v0+w)).sum().real*sc[1]
        o=-(adj@(E@g)).real
        return 1.e6*np.array([h,z,r,o])/cap
    def eqs(x,full=False):
        pt=base+sizes*x
        vals=np.array([derivatives(pt,key,a,w)for key,a,w in zip(SIGNS,info,pt[3:],strict=True)])
        if full:return pt,vals
        Z=vals[:,1:3]
        unit=Z/np.linalg.norm(Z,axis=1)[:,None]
        return np.r_[1.e6*(vals[:,0]-1),1.e3*vals[:,3],1.e5*np.linalg.det(unit)]

    def numerical(v,key,a,w):
        y,p,j=channel(rotor,key,a)
        s=limits.System(y,p,1.,api.mm.rv,*(v[:2]*transform(key,v[2])),j)
        return np.linalg.norm(s.R.T@np.linalg.solve(s.coefficient(w)[0],s.R[:,s.center]))*1.e6/cap
    checks=[]
    for key,a,w in zip(SIGNS,info,base[3:],strict=True):
        vals=derivatives(base,key,a,w)
        for j,h in zip((0,1,2),(.001,.00025,.000002)):
            def f(d):
                v=base.copy()
                if j<2:v[j]+=d
                return numerical(v,key,a,w+(d if j==2 else 0))
            df=(f(h)-f(-h))/(2*h)
            checks.append(dict(route=key[2],quantity=['k','d','omega'][j],step=h,adjoint=vals[j+1],difference=df,error=abs(df-vals[j+1])))
    need(max(t['error']for t in checks)<2.e-7,'Adjoint slopes')
    res=least_squares(eqs,np.zeros(5),jac='3-point',diff_step=1.e-4,max_nfev=60,
               bounds=([-20.,-20.,-4.,-20.,-20.],[20.,20.,2.,20.,20.]),xtol=1.e-11,gtol=1.e-11,ftol=1.e-12)
    x,b=eqs(res.x,True)
    e=eqs(res.x)
    align=np.dot(b[0,1:3],b[1,1:3])/(np.linalg.norm(b[0,1:3])*np.linalg.norm(b[1,1:3]))
    need(max(abs(e))<1.e-5 and align<-.999999 and res.success,'Local crest match')
    return x,b,res.nfev,e,checks

def refine(rotor,info,den,history,lookup,root):
    from operator_check import iterative
    import peak_budget as api
    import limits
    start=np.array([history[0][k]for k in ('k_kNm','d_kNsm','ppm')])
    freq=[float(t['omega'])for t in lookup[-2:]]
    cap=1.001*float(den[0]['low'])
    pt,slopes,nsteps,res,adj=stationarity(rotor,info,start,freq,cap)
    write(root/'derivatives.csv',adj)
    units=[];raw=[];near=[]
    for stage in (1,2,3):
        now=np.array([history[stage-1][x]for x in ('k_kNm','d_kNsm','ppm')])if stage<3 else pt[:3]
        for i,(key,a) in enumerate(zip(SIGNS,info,strict=True)):
            y,p,j=channel(rotor,key,a)
            w=float(lookup[2*(stage-1)+i]['omega'])if stage<3 else float(pt[3+i])
            centre=preferred(rotor,key,a,now)
            peaks=[]
            for x in (w,centre):
                U,e,sk,it=iterative(y,x,8)
                M=limits.Point(y,p,U,x,j,1.,api.mm.rv,1.,1.)
                peak=M.gain((now[:2]*transform(key,now[2]))[None,:])[0]
                need(max(e,sk)<1.e-10,'Carrier check')
                if x==w and stage==3 and len(raw)==i:raw.append(M)
                peaks.append(peak)
            near.append(dict(step=stage,route=i,Omega=y.om,sector=j+1,ppm=now[2],
                 k_kNm=now[0],d_kNsm=now[1],omega=w,omega_local=centre,reference=cap,
                 gain=peaks[0],gain_local=peaks[1],residual=e,skew=sk,
                 at_target_ppm=1.e6*(peaks[0]/cap-1),after_search_ppm=1.e6*(peaks[1]/cap-1)))
            if stage==3:
                units.append(dict(route=i,k_kNm=pt[0],d_kNsm=pt[1],ppm=pt[2],Omega=y.om,sector=j+1,
                    omega=w,level=slopes[i,0],slope_k=slopes[i,1],slope_d=slopes[i,2],slope_omega=slopes[i,3],
                    determinant=res[-1]*1.e-5,max_equation_residual=max(abs(res)),evaluations=nsteps))
    write(root/'local.csv',near)
    write(root/'stationary.csv',units)
    return rounded(pt),endpoints(pt[2]),units,raw

