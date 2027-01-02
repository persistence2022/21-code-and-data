from tasks import *
from stability import metric
from joint import solve_physical,peak_bounds
from copy import copy

def get_model(root,n,tag):
    f=Path(root)/str(n)
    with (f/'beam.bin').open('rb') as fp:
        a,b,m=pickle.load(fp)
    if tag=='curvature': switch(m,b)
    bounds=load(f/(tag+'_reference.csv'))[0]
    m.ref=np.array([float(bounds[k]) for k in ('lower','upper')])
    need(m.y[0,.75].alpha==float(bounds['alpha']),'Damping')
    return m

def lower(root,first,last,b):
    m=get_model(root,*first)
    n=get_model(root,*last)
    centre=100-b
    kd,g,peaks,res=m.propose(centre,b,'P',1000,n)
    pairs=[(*u[:-1],t.ref[1]) for u,t in zip(peaks,(m,n),strict=True)]
    need(all(abs(r[-2]-centre)==b and abs(r[-2])<=100 for r in pairs),'Common observation')
    bounds,details=fixed_cover(m.y,m.p,kd,pairs,g/m.ref[1],0,3.e-8,other=n)
    conditions=dict(b=b,reading=centre,C_grid=m.n,U_grid=n.n,C_calibration=first[1],U_calibration=last[1])
    rec=dict(**conditions,k=kd[0],d=kd[1],**bounds,
             lower_ppm=1.e6*(bounds['lower']-1.))
    print('Exclusion',rec,flush=True)
    return [rec],[dict(**conditions,**z) for z in details]

def storage(y,om,p,keep):
    mu=y.full_mu
    P=y.full_P
    V=P[keep:]/norm(P[keep:],axis=0)
    U,s,_=np.linalg.svd(V,full_matrices=False)
    rank=np.count_nonzero(s>1.e-9)
    Z=np.linalg.qr(U[:,:rank]*np.sqrt(mu[keep:,None]),mode='reduced')[0]
    Q=np.zeros((len(mu),keep+rank))
    Q[:keep,:keep]=np.eye(keep)
    Q[keep:,keep:]=Z
    W=Q/np.sqrt(mu[:,None])
    K=W.T@W
    G=W.T@(y.full_G@W)
    L=W.T@P
    A=P.T@P
    static=np.max(abs(L.T@np.linalg.solve(K,L)-A)/np.sqrt(np.outer(A.diagonal(),A.diagonal())))
    need(static<1.e-8,'Static projection')
    Y=dict(K=K,G=G,M=np.eye(len(K)),C=y.alpha*np.eye(len(K)),H=L[:,2],tip=L[:,0],a=L[:,1])
    pars=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
    z=metric(Y,om,pars,(562.,573.,114.,116.,250))
    need(z['ceiling']<1 and z['decay']>0 and z['storage']>0,'Stability')
    return dict(Omega=om,modes=keep,rank=rank,static=static,**z)

def check_grid(root,n):
    f=Path(root)/str(n)
    m=get_model(root,n,'nodal')
    data=[]
    for tag in ['nodal','curvature']:
        target=load(f/(tag+'_reference.csv'))[0]
        a=float(target['alpha'])
        if tag=='curvature': switch(m,a)
        for i,om,keep in product((0,1),SPEEDS,(24,48)):
            data.append(dict(n=n,calibration=tag,alpha=a,path='PQ'[i],**storage(m.y[i,om],om,m.p[i],keep)))
    write_csv(f,'storage',data)
    print('Stability',n,len(data),max(r['ceiling'] for r in data),flush=True)

def witness(root,n,tag):
    f=Path(root)/str(n)
    m=get_model(root,n,tag)
    channels=load(f/(tag+'_channels.csv'))
    data=[]
    for label,b,*_ in profiles(0):
        lane=max((r for r in channels if r['policy']==label and int(r['b'])==b and r['gain_lower']),key=lambda r:float(r['gain_lower']))
        i='PQ'.index(lane['path'])
        om=float(lane['Omega'])
        w=float(lane['omega'])
        s='CLU'.index(lane['sector'])
        p=m.p[i]
        G,_,_,res=solve_physical(m.y[i,om],p,p.mi*mm.rv*(1+1.e-6*float(lane['dm'])),
                       float(lane['k'])*1000,float(lane['d'])*1000,s,w,external=0)
        val=norm(G[0])
        low=float(lane['gain_lower'])
        hi=float(lane['gain_upper'])
        need(low-1.e-8<=val<=hi+1.e-8 and max(res)<1.e-9,'Independent response')
        system=copy(p)
        system.mi*=1.+float(lane['dm'])*1.e-6
        x,y,q,t=peak_bounds(m.y[i,om],system,float(lane['k']),float(lane['d']),s,tol=1.e-8)
        need(max(low,x)<=min(y,hi),'Independent channel cover')
        data.append(dict(n=n,calibration=tag,policy=label,b=b,path='PQ'[i],Omega=om,sector=lane['sector'],omega=w,
                         lower=low,upper=hi,reconstructed=val,residual=max(res),vertex_lower=x,
                         vertex_upper=y,vertex_peak=t,segments=q))
    write_csv(f,tag+'_direct',data)
    print('Direct',n,tag,len(data),max(r['residual'] for r in data),flush=True)
