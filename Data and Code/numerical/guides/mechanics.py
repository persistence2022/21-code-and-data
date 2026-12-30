from pathlib import Path
from types import SimpleNamespace as NS
import json,sys
import numpy as np
from scipy.optimize import brentq
from scipy.linalg import eigh

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT/'matching'))
import geometry as geo
from geometry import routes,sr,bc,co,wide,beta,product
import minimax as mm
protocol=json.loads((HERE/'protocol.json').read_text('utf8'))
eps=protocol['map_tolerance']

def actions(x,e):

    x=np.asarray(x,float);e=np.asarray(e,float)
    if x.shape!=e.shape or len(x)<2 or not np.all(np.isfinite([x,e])) or min(np.diff(x))<=0:
        raise ValueError("Use finite stations with increasing span")
    vec=np.stack([np.diff(x),np.diff(e)],axis=1)
    lengths=np.linalg.norm(vec,axis=1)
    dirs=vec/lengths[:,None]
    F=np.diff(np.vstack([[0.,0.],dirs,[0.,0.]]),axis=0)
    M=-e*F[:,0]
    return NS(F=F,M=M,dirs=dirs,lengths=lengths,total=lengths.sum())

def length_difference(x,e,u,theta,h):





    x,e,u,theta=map(lambda z:np.array(z,dtype=np.longdouble),(x,e,u,theta))
    def length(a):
        z=x-e*np.sin(a*theta)
        y=a*u+e*np.cos(a*theta)
        return np.hypot(np.diff(z),np.diff(y)).sum()
    return float((length(-h)-length(h))/(2*h))

def values(mesh,stations):

    n=len(mesh);x=np.asarray(stations)
    assert x.min()>=mesh[0]-1.e-12 and x.max()<=mesh[-1]+1.e-12
    i=np.clip(np.searchsorted(mesh,x,side='right')-1,0,n-2)
    l=mesh[i+1]-mesh[i];s=(x-mesh[i])/l
    u=np.zeros((len(x),2*n));v=np.zeros_like(u)
    ix=np.arange(len(x))[:,None],2*i[:,None]+np.arange(4)[None,:]
    u[ix]=np.column_stack([(1+2*s)*(1-s)**2,l*s*(1-s)**2,s*s*(3-2*s),l*s*s*(s-1)])
    v[ix]=np.column_stack([6*s*(s-1)/l,(1-s)*(1-3*s),6*s*(1-s)/l,s*(3*s-2)])
    return u[:,2:],v[:,2:]

def basis(mw,div):

    b=sr.beam(mw,div)
    src=sr.data(mw)
    st=src[:,0]-src[0,0];EI=src[:,2]
    mesh=np.r_[(st[:-1,None]+np.diff(st)[:,None]*np.arange(div)/div).ravel(),st[-1]]
    if mw==5:
        a=bc.curvature(b,div)
    else:


        n=len(mesh)-1;U=np.zeros((n*2,n*2));l=np.diff(mesh)
        ee=np.interp(mesh,st,EI)
        for j,dx in enumerate(l):
            g,f=ee[j:j+2]
            A=dx*np.array([[3*g+f,g+f],[g+f,g+3*f]])/12
            W=np.linalg.inv(np.linalg.cholesky(A).T)
            part=slice(2*j,2*j+2)
            U[2*j+1::2,part]=np.array([dx,dx])@W/2
            U[2*j::2,part]=np.array([2.,1.])@W*dx**2/6+(
                mesh[j+1:]-mesh[j+1])[:,None]*U[2*j+1,part]
        M=U.T@(b['M']@U)
        a={'T':U,'M':(M+M.T)*.5}
    U=a['T'];t=U[-2];rot=U[-1]

    _,mode=co.first(a['M'],np.eye(len(a['M'])))
    mode=mode/(t@mode)
    rho=rot@mode;z=rot-rho*t
    w=np.r_[st[-1]-st]
    tt=product(st,w,w,EI)
    tz=product(st,w,1-rho*w,EI)
    zz=product(st,1-rho*w,1-rho*w,EI)
    assert 0<tz and 0<t@z and 0<zz and 0<z@z
    return NS(b=b,a=a,U=U,mode=mode,physical=U@mode,st=st,EI=EI,mw=mw,div=div,mesh=mesh,
              L=st[-1],t=t,rot=rot,z=z,rho=rho,
              FE=(t@t,t@z,z@z),integral=(tt,tz,zz))

def line(tip,rho,L,x):

    q=beta-rho*tip
    if abs(q)>=1 or tip<0 or tip+L*q<-1.e-11:
        raise ValueError('Requested tangent is infeasible')
    return (tip+q*(L-x))/np.sqrt(1.-q*q)

def invert(Caa,triple):

    tt,tz,zz=triple
    dif=Caa-beta**2*tt
    if tz<=0 or zz<=0 or dif<-1.e-11*Caa:
        raise ValueError('Static observation outside the nonnegative straight family')
    dif=max(dif,0.)
    return dif/(beta*tz+np.sqrt((beta*tz)**2+zz*dif))

def geometry(name):
    if name=='turn':return np.array([0.,protocol['turn_fraction']*routes.L,routes.L]),np.array([1.,1.,0.])
    if name=='apex':
        x=np.array([0.,routes.A[routes.A[:,1].argmax(),0]-routes.T[0,0],routes.L])
        return x,routes.chord(x)
    if name=='stations':return routes.shape(-1)
    raise KeyError(name)

def calibrate(s,x,pattern):
    u,v=values(s.mesh,x)
    def residual(scale):
        a=actions(x,scale*pattern)
        return a.F[:,1]@(u@s.physical)+a.M@(v@s.physical)-beta
    val=brentq(residual,0.,4.,xtol=1.e-15,rtol=2.e-15)
    assert abs(residual(val))<eps*beta
    return val*pattern

def analytic(s,x,e):





    dirs=actions(x,e).dirs
    aa=ta=error=0.
    for i,c in enumerate(dirs[:,0]):
        lx,rx=x[i:i+2]
        z=np.r_[lx,s.st[(s.st>lx)&(s.st<rx)],rx]
        k=np.interp(z,s.st,s.EI)
        raw=np.interp(z,x,e)
        base=product(z,raw,raw,k)
        aa+=base*c**2
        ta+=product(z,raw,s.L-z,k)*c
        error+=base*(1.-c)**2
    return aa,ta,np.sqrt(error/aa)

def trace(s,name,x,e,tag,role):
    a=actions(x,e)
    u,v=values(s.mesh,x)
    fp=u.T@a.F[:,1]
    mom=v.T@a.M
    g=fp+mom
    q=s.U.T@g
    t=s.t

    C,S=a.dirs.T
    w=C@np.diff(e[:,None]*v,axis=0)-S@np.diff(u,axis=0)
    verr=np.linalg.norm(s.U.T@(w-g))/np.linalg.norm(q)
    assert verr<eps
    aa=q@q;ta=t@q
    aaa,ata,errnorm=analytic(s,x,e)
    candidates=np.unique(np.r_[x,routes.A[:,0]-routes.T[0,0]])
    ratio=np.interp(candidates,x,e)/routes.chord(candidates)
    idx=ratio.argmax()

    undeviated=s.U.T@geo.segments(x,e)(s.b)
    moment=s.U.T@(v[1:-1].T@a.M[1:-1])
    align=1./np.sqrt(1+(np.diff(e)/np.diff(x))**2)
    assert np.max(abs(align-C))<1.e-14
    assert abs(a.F.sum(axis=0)).max()<eps
    assert abs(x@a.F[:,1]+a.M.sum())<eps
    if role==1:
        assert np.max(abs(a.F[1:-1]))<1e-12


        assert np.linalg.norm(q+S[0]*t-C[-1]*e[-1]*s.rot)/np.linalg.norm(q)<eps
        if tag!='frozen':
            assert np.linalg.norm(q-beta*t-C[-1]*e[-1]*s.z)/np.linalg.norm(q)<eps
    stat=dict(case=name,profile=role,variant=tag,div=s.div,beta=q@s.mode,Caa=aa,Cta=ta,
        exact_aa=aaa,exact_ta=ata,rel_aa=abs(aa/aaa-1.),rel_ta=abs(ta/ata-1.),
        tip_m=e[-1],root_m=e[0],max_arm_m=max(e),max_chord_fraction=ratio[idx],
        max_fraction_at=candidates[idx]/s.L,path_m=a.total,length_excess=a.total/s.L-1.,
        max_guide_force=np.linalg.norm(a.F[1:-1],axis=1).max(),max_guide_moment_m=abs(a.M[1:-1]).max(),
        max_angle_deg=np.max(abs(np.degrees(np.arctan2(S,C)))),
        work_error=verr,noproj_beta_change=(undeviated-q)@s.mode/(q@s.mode),
        noproj_aa_change=(undeviated@undeviated)/aa-1.,noproj_ta_change=t@(undeviated-q)/ta,
        noproj_energy_diff=errnorm,drop_moment_beta=-moment@s.mode/(q@s.mode),
        drop_moment_aa=(q-moment)@(q-moment)/aa-1.,drop_moment_ta=-t@moment/ta,
        guide_moment_norm=np.linalg.norm(moment)/np.linalg.norm(q))
    points=[]
    for j,pt in enumerate(x):
        points.append(dict(case=name,profile=role,variant=tag,div=s.div,node=j,
            x_m=pt,eta=pt/s.L,e_m=e[j],chord_m=routes.chord(pt),
            fx=a.F[j,0],fy=a.F[j,1],M_m=a.M[j],resultant=np.linalg.norm(a.F[j]),
            arm_left_m=(C[j-1]*e[j] if j else 0.),arm_right_m=(C[j]*e[j] if j<len(C) else 0.)))
    base=s.a.copy();base['Q']=s.a['Q'].copy();base['Q'][:,1]=q
    return dict(base=base,load=g,arm=e,record=stat,points=points,coord=q,
                noproj=undeviated,noM=q-moment)

def make(s,name,tag='primary',freeze=None):
    x,r=geometry(name)
    e=calibrate(s,x,r) if freeze is None else freeze.paths[0]['arm']
    first=trace(s,name,x,e,tag,0)
    if freeze is None:
        exact=tag=='continuous'
        target=first['record']['exact_aa' if exact else 'Caa']
        tip=invert(target,s.integral if exact else s.FE)
        straight=line(tip,s.rho,s.L,x)
    else:straight=freeze.paths[1]['arm']
    second=trace(s,name,x,straight,tag,1)
    if freeze is None:
        stat=[p['record']for p in (first,second)]
        key='exact_aa' if tag=='continuous' else 'Caa'
        assert abs(stat[0][key]/stat[1][key]-1)<eps
        assert max(abs(p['beta']/beta-1)for p in stat)<eps
    return NS(b=s.b,paths=[first,second],x=x,name=name,div=s.div,s=s,variant=tag)

def inverse_tests(s):
    rows=[]
    for kind,triple in [('FE',s.FE),('integral',s.integral)]:
        tt,tz,zz=triple
        tipmax=beta*s.L/(s.L*s.rho-1.)
        assert s.L*s.rho>1.
        for tip in np.linspace(0.,tipmax,51):
            x=np.linspace(0.,s.L,7)
            e=line(tip,s.rho,s.L,x)
            action=actions(x,e)
            if kind=='FE':
                u,v=values(s.mesh,x)
                g=s.U.T@(u.T@action.F[:,1]+v.T@action.M)
                aa=g@g;ta=s.t@g
                diff=np.linalg.norm(g-(beta*s.t+tip*s.z))/np.linalg.norm(g)
            else:
                aa,ta,_=analytic(s,x,e)
                diff=abs(ta/(beta*tt+tip*tz)-1.)
            rec=invert(aa,triple)
            rows.append(dict(MW=s.mw,div=s.div,model=kind,rho=s.rho,tt=tt,tz=tz,zz=zz,
                             tip_max=tipmax,tip_projected=tip,tip_recovered=rec,
                             tip_physical=e[-1],root_physical=e[0],Caa=aa,Cta=ta,
                             derivative=2*(beta*tz+tip*zz),map_error=diff,
                             normalized_error=abs(rec-tip)/tipmax))
        assert np.min(np.diff([r['Caa']for r in rows[-51:]]))>0
        assert max(z['normalized_error']for z in rows)<eps
        assert max(z['map_error']for z in rows)<eps
    return rows

