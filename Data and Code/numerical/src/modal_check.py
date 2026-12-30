from pathlib import Path
import numpy as np
import json,sys,csv,time
from numpy.polynomial.legendre import leggauss
from numpy.polynomial import Polynomial
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.interpolate import PPoly
from cycle_check import BASE

cfg=json.loads((BASE/'config'/'study.json').read_text(encoding='utf8'))
c=cfg['model']; ref=cfg['reference']; other=cfg['nonprimary']
def assemble(div,count=8,raw_output=False):
    src=np.loadtxt(BASE/'input'/'blade5.csv',delimiter=',',skiprows=1)
    radii,dens,EI=src[:,:3].T
    L=radii[-1]-radii[0];dens=dens*c['scale5']
    cf=np.loadtxt(BASE/'input'/'shapes.csv',delimiter=',',skiprows=1)[0]
    phi=Polynomial(np.r_[0.,0.,cf/cf.sum()])
    tip_derivative=phi.deriv()(1.)/L
    g,w=leggauss(6);a=(g+1)/2
    x=np.r_[(radii[:-1,None]+np.diff(radii)[:,None]*np.arange(div)/div).ravel(),radii[-1]]
    h=np.diff(x)[:,None]
    r=x[:-1,None]+a*h
    rho=np.interp(r,radii,dens);flex=np.interp(r,radii,EI)
    slopes=np.diff(dens)/np.diff(radii)
    den=PPoly(np.array([slopes,dens[:-1]]),radii).antiderivative()
    rad=PPoly(np.array([slopes,dens[:-1]+slopes*radii[:-1],dens[:-1]*radii[:-1]]),radii).antiderivative()
    grav=c['gravity_m_s2']*(den(radii[-1])-den(r))
    cent=rad(radii[-1])-rad(r)
    W=w*h/2
    t=a+0*h
    N=np.stack([1-3*t**2+2*t**3,h*(t-2*t**2+t**3),3*t**2-2*t**3,h*(t**3-t**2)],axis=2)
    D=np.stack([6*t*(t-1)/h,1-4*t+3*t**2,-6*t*(t-1)/h,3*t**2-2*t],axis=2)
    B=np.stack([(12*t-6)/h**2,(6*t-4)/h,(6-12*t)/h**2,(6*t-2)/h],axis=2)
    idx=2*np.arange(len(x)-1)[:,None]+np.arange(4)
    m=x.size*2
    def bilinear(V,wt):
        mat=V.transpose(0,2,1)@(V*(W*wt)[:,:,None])
        rows=np.repeat(idx,4,axis=1).ravel()
        cols=np.tile(idx,(1,4)).ravel()
        A=coo_matrix((mat.ravel(),(rows,cols)),shape=(m,m)).tocsr()[2:,2:]
        return (A+A.T)/2
    M=bilinear(N,rho);K=bilinear(B,flex)
    if raw_output:
        translation=np.zeros(m)
        np.add.at(translation,idx.ravel(),np.einsum('nq,nqi->ni',W*rho,N).ravel())
        return M,K,bilinear(D,cent)-M,bilinear(D,grav),translation[2:],L,tip_derivative
    raw,v=eigsh(K,M=M,k=count,which='LM',sigma=0.,v0=np.ones(m-2),tol=1e-11)
    assert min(abs(v[-2,:]))>1e-7
    v=v/v[-2,:]
    u=np.vstack([np.zeros((2,count)),v])
    val=N@u[idx];der=D@u[idx];curv=B@u[idx]
    reduce=lambda wt,field:np.einsum('nq,nqi,nqj->ij',wt*W,field,field,optimize=True)
    mass=reduce(rho,val); stiffness=reduce(flex,curv)
    coupling=np.einsum('nq,nqi->i',rho*W,val)
    spin=reduce(cent,der)-mass
    gravity=reduce(grav,der)

    beta=np.sqrt(c['beta_in']*c['beta_out'])
    const=beta/tip_derivative
    taper=beta*L
    e=np.stack([const*np.ones_like(r),taper*(1-(r-radii[0])/L)],axis=-1)
    maps=np.einsum('nq,nqi,nqj->ji',W,curv,e)
    assert np.max(abs(maps[0]-const*v[-1,:]))<1e-9
    assert np.max(abs(maps[1]-beta))<1e-9
    off=lambda a:np.max(abs(a/np.sqrt(np.outer(a.diagonal(),a.diagonal()))-np.eye(len(a))))
    assert off(mass)<1e-8 and off(stiffness)<1e-5
    assert max(abs(np.diag(stiffness)/np.diag(mass)/raw-1))<1e-5
    damping=2*c['zeta5']*np.diag(np.sqrt(mass.diagonal()*stiffness.diagonal()))
    return dict(M=mass,K=stiffness,S=spin,G=gravity,H=coupling,C=damping,maps=maps,tip=v[-2],arms=[const,taper],freq=np.sqrt(raw)/2/np.pi,
                diagnostic=[len(x)-1,off(mass),off(stiffness),max(abs(np.diag(stiffness)/np.diag(mass)/raw-1)),np.sum(W*rho)])

def model(asm,mode,path):
    M,K,S,G,C=[asm[key][:mode,:mode] for key in ['M','K','S','G','C']]
    H=asm['H'][:mode]
    b=asm['maps'][path-1,:mode]
    return (M,K,S,G,C,H,b)

def gains(mdl,om,rho,k,d,w,N):
    M,K,S,G,C,H,b=mdl
    m=len(b)
    area=np.pi*(c['diameter_m']/2)**2
    kc=c['E_Pa']*area/61.5;mc=c['cable_density']*area*61.5/6
    mi=c['mi_kg']*rho
    n=np.arange(-N,N+1);ns=len(n)
    w=np.asarray(w).ravel()
    f=(w[:,None]+om*n).T
    damp=kc+k-(mi+2*mc)*f**2+1j*d*f
    act=kc-2*mc*f**2-(kc+mc*f**2)**2/damp
    Z=(K+om**2*S)-f[...,None,None]**2*M+1j*f[...,None,None]*C+act[...,None,None]*np.outer(b,b)
    A0=.75*f**4/(c['K_T_N_m']-c['M_T_kg']*f**2+1j*c['C_T_N_s_m']*f)
    HH=np.outer(H,H)
    Z=np.tile(Z,(1,3,1,1))
    active=(np.mod(n[:,None]+np.array([0,1,-1])[None,:],3)==0)
    R=(A0[:,None,:]*active[:,:,None]).reshape(ns,-1,1,1)*HH
    Z[1:]-=R[:-1];Z[:-1]-=R[1:]


    a=np.broadcast_to(-.5*G,Z.shape).astype(complex,copy=True)
    rhs=np.zeros(Z.shape[:-1]+(1,),dtype=complex);rhs[N]=1.
    upper=[];Y=[];X=[]
    for j in range(ns):
        D1=a[j]
        D2=-R[j+1] if j<ns-2 else np.zeros_like(D1)
        v=np.linalg.solve(Z[j],np.concatenate([D1,D2,rhs[j]],axis=-1))
        up,up2,u=v[...,:m],v[...,m:2*m],v[...,-1:]
        upper.append(up);Y.append(up2);X.append(u)
        if j+1<ns:
            back=D1.swapaxes(-1,-2)
            Z[j+1]-=back@up;rhs[j+1]-=back@u
            if j+2<ns:
                Z[j+2]-=D2@up2;rhs[j+2]-=D2@u
                a[j+1]-=back@up2
    for j in range(ns-2,-1,-1):
        X[j]-=upper[j]@X[j+1]
        if j+2<ns:X[j]-=Y[j]@X[j+2]
    q=np.array(X)[...,0].sum(-1).reshape(ns,3,len(w))
    return np.linalg.norm(q,axis=0).T*1e6

def scan(mdl,om,rho,k,d,N,step=.01):
    w=np.linspace(5,9,round(4/step)+1)
    fun=lambda w:gains(mdl,om,rho,k,d,w,N)
    A=np.vstack([fun(z) for z in np.array_split(w,int(np.ceil(len(w)/140)))])
    peak=A.max(axis=0);location=w[np.argmax(A,axis=0)]
    i,j=np.where((A[1:-1]>A[:-2]) & (A[1:-1]>=A[2:]))
    x=w[i];y=w[i+2]

    r=(np.sqrt(5)-1)/2
    u=y-r*(y-x);v=x+r*(y-x);ii=np.arange(len(j))
    a=fun(u)[ii,j];b=fun(v)[ii,j]
    for _ in range(15):
        right=a<b
        x=np.where(right,u,x);y=np.where(right,y,v)
        u=y-r*(y-x);v=x+r*(y-x)
        mid=np.where(right,v,u)
        val=fun(mid)[ii,j]
        a,b=np.where(right,b,val),np.where(right,val,a)
    f=(x+y)/2
    vals=fun(f)[ii,j]
    for h,jj in enumerate(j):
        if vals[h]>peak[jj]:peak[jj]=vals[h];location[jj]=f[h]
    ix=peak.argmax()
    return [*peak,peak[ix],location[ix],ix+1]

def unit_checks():
    from cycle_check import direct,independent_projection
    a=assemble(2)
    z=assemble(4)
    assert np.max(abs(a['freq']/z['freq']-1))<.001
    M,K,S,G,H,C=independent_projection()
    q=[np.array([[x]]) for x in (M,K,S,G,C)]+[np.array([H]),np.array([np.sqrt(c['beta_in']*c['beta_out'])])]
    w=np.array([6.55,7.14,7.45])
    v=gains(q,1.27,1.07,127740.,130492.,w,6)
    expected=np.vstack([direct((M,K,S,G,H,C),1.27,c['mi_kg']*1.07,127740.,130492.,h,6)[-1]for h in w])
    e=np.max(abs(v/expected-1))
    print('one-mode check against physical matrices',e,'frequencies',z['freq'],flush=True)
    assert e<1e-9
    return e

def run(folder,smoke=False):
    folder=Path(folder)
    unit_checks()
    if smoke:
        jobs=[(1.07,3,127740.,130492.)]
    else:
        data=np.loadtxt(folder/'speed_sweep.csv',delimiter=',',skiprows=1)
        jobs=[(r,int(s),k,d) for r,s,_,k,d,om in data[:,:6] if r in other['FE_ratios'] and s in (1,3) and abs(om-.75)<1e-10]
        assert len(jobs)==2*len(other['FE_ratios'])
    out=[];rows=[];mesh=[]
    for div in other['beam_subdivisions']:
        asm=assemble(div)
        mesh.append([div,*asm['diagnostic'],*asm['arms']])
        for j,f in enumerate(asm['freq']):
            rows.append([div,j+1,f,*[asm[field][j,j] for field in ('M','K','S','G','C')],asm['H'][j],*asm['maps'][:,j]])
        for path in (1,2):
            t0=time.perf_counter()
            for mode in ([1,3,8] if smoke else other['beam_modes']):
                mdl=model(asm,mode,path)
                for rho,kind,k,d in jobs:
                    for om in ([1.27] if smoke else ref['speeds_rad_s']):
                        settings=[(4,.01)]
                        if div==4 and mode==8:
                            settings.extend([(6,.01),(6,.005)])
                        for N,step in settings:
                            a=scan(mdl,om,rho,k,d,N,step)
                            out.append([div,path,mode,rho,kind,k,d,om,N,step,*a])
            print('FE',div,path,'rows',len(out),'s',round(time.perf_counter()-t0,2),flush=True)
    def write(stem,head,records):
        np.savetxt(folder/(stem+'.csv'),records,fmt='%.17g',delimiter=',',comments='',header=head)
    write('modal_mesh','subdivision,elements,mass_defect,stiffness_defect,eigen_residual,mass,arm_constant_m,arm_taper_m',mesh)
    write('modal_basis','subdivision,mode,Hz,M,K,S,G,C,H,beta_constant,beta_taper',rows)
    write('modal_response','subdivision,path,modes,ratio,method,k,d,Omega,N,step,collective,lower,upper,worst,omega,channel',out)

if __name__=='__main__':
    if '--test' in sys.argv: unit_checks()
    else:run(sys.argv[1] if len(sys.argv)>1 else BASE/'results','--smoke' in sys.argv)
