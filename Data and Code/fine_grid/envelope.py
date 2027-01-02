from assembly import *
from demand_bound import Band, transform, op
from inertance_bound import trace_values
from information import sectorname
from numpy.linalg import norm
from scipy.linalg import svdvals

def profiles(i):
    pairs = specifications(SOURCE/'design'/'results')
    groups=[]
    for label,b,shift in [('joint',25,0.),('fixed',53,0.),('joint',53,0.0006),('joint',54,0.0006)]:
        lo,hi=get_ends(selected(pairs,b,'identified'),i)
        if not i: hi[0]=round(hi[0]+shift,4)
        data=[]
        for c,res,dk,dd in product(signed(100-b),signed(b),signed(1000),signed(1000)):
            k,d=command(c,b,lo,hi)*(1+1.e-6*np.array([dk,dd]))
            data.append([c,res,dk,dd,k,d,c+res])
        groups.append((label,b,lo,hi,data))
    return groups

def spectral(c):
    return sum(svdvals(a,check_finite=False)[0] for a in c)

def series(band,w,h,kc,radii):
    s=band.s
    R=s.R
    n=s.y.L
    M,F,G=band.inverse(w,h)
    gamma=op(F)+op(G)
    if gamma>=.95: return
    margin,cross=s.y.estimate(w+h)
    schur=margin-cross**2*op(M)/(1-gamma)
    if schur<=0:return
    B,wt=trace_values(s,kc,w,h,radii)
    Bidx=np.arange(n)*(s.y.m+1)+s.y.m
    X0=np.column_stack((M[:,Bidx]*wt,(band.Ct[:n]@M.T).T*1.e-6))
    X=[X0,-F@X0]
    for _ in range(2,8): X.append(-F@X[-1]-G@X[-2])
    def sizes(v):
        return np.array([norm(v[...,:n]),norm(v[...,n:]),norm(v[...,n+s.center])])
    tail=(sizes(F@X[-1]+G@X[-2])+sizes(G@X[-1]))/(1-gamma)
    E=cross*tail
    for a in X:
        for j in range(3): E+=h**j*sizes(s.err(a,w,j))
    p=norm(R[:,0])
    b=np.max(wt)
    eh=b*tail[0]+E[0]**2/schur
    ez=p*tail[0]+E[1]*E[0]/schur
    ex=b*tail[2]+E[2]*E[0]/schur
    er=p*tail[2]+E[1]*E[2]/schur
    H=np.stack([wt[:,None]*a[Bidx,:n] for a in X])
    Z=np.stack([(band.Ct[:n]@a[:,:n])*1.e-6 for a in X])
    x=np.stack([wt*a[Bidx,n+s.center] for a in X])
    r=np.stack([(band.Ct[:n]@a[:,n+s.center])*1.e-6 for a in X])
    a=spectral(H)+eh
    if a>=1:return
    z=spectral(Z)+ez
    m=norm(x,axis=1).sum()+ex
    inc=a*z*m/(1-a)**3
    coarse=norm(transform(7)@r,axis=1).max()+er+z*m/(1-a)
    return (H,Z,x,r),(eh,ez,ex,er),(a,z,inc,coarse,gamma,schur,wt)

def coeff(deltas,v,h,wt,kc):
    dk,dd,dm=deltas.T[:,:,None]
    return np.stack([1.e3*(dk+1j*dd*v)-dm*v*v,h*(1j*1.e3*dd-2*dm*v),-h*h*dm*np.ones_like(v)])/(kc*wt**2)

def conv(mat,q):
    result=np.zeros((len(mat)+len(q)-1,*q.shape[1:]),complex)
    for j,A in enumerate(mat):
        result[j:j+len(q)] += q@A.T
    return result

def vertices(deltas,v,h,kc,block):
    (H,Z,x,r),(eh,ez,ex,er),(a,z,inc,coarse,gamma,schur,wt)=block
    D=coeff(deltas,v,h,wt,kc)
    count=len(deltas)
    n=len(v)
    u=np.zeros((8,count,n),complex)
    diff=np.zeros((15,count,n),complex)
    diff[:8]=x[:,None,:]
    inv=np.linalg.inv(np.eye(n)+D[0,:,:,None]*H[0])
    for j in range(8):
        rhs=sum(D[k]*diff[j-k] for k in range(min(3,j+1)))
        u[j]=(inv@rhs[:,:,None])[:,:,0]
        diff[j:j+8]-=u[j]@H.transpose(0,2,1)
    residual=np.zeros((17,count,n),complex)
    residual[:8]=u
    for j in range(3):
        residual[j:j+15]-=D[j]*diff
    du=(norm(residual,axis=2).sum(axis=0)+ex+eh*norm(u,axis=2).sum(axis=0))/(1-a)
    error=er+ez*norm(u,axis=2).sum(axis=0)+z*du
    Y=-conv(Z,u)
    Y[:8]+=r[:,None,:]
    bern=(transform(14)@Y.reshape(15,-1)).reshape(-1,count,n)
    hi=norm(bern,axis=2).max(axis=0)+error
    lo=norm(Y[0],axis=1)-error
    return lo.reshape(-1,16),hi.reshape(-1,16),error.reshape(-1,16)

def bound(model,i,om,j,ref,tol=.010):
    configs=profiles(i)
    data=np.array([q[-1] for q in configs])
    p=model.p[i]
    actual=data[:,:,4:].copy()
    actual[:,:,2]*=p.mi*mm.rv*1.e-6
    centre=(actual.max(axis=(0,1))+actual.min(axis=(0,1)))/2
    centre[2]=0.
    deltas=actual-centre
    radii=abs(deltas).max(axis=(0,1))*(1+1.e-12)
    need(min(centre[:2]-radii[:2]-np.array([562.,114.]))>0 and
         max(centre[:2]+radii[:2]-np.array([573.,116.]))<0,'Control box')
    distances=(abs(deltas[:,:,None,:]-deltas[:,None,:,:])/radii).max(axis=3)**2
    band=Band(model.y[i,om],p,*centre[:2],j)
    target=np.array([895.,995.,995.,999.])
    floor=ref[0]*(1.+1.e-6*target)*1.e-6
    current=np.zeros(len(configs))
    accepted=[]
    witnesses=[]
    todo=[(q,0) for q in range(16)]
    def divide(q,d):
        need(d<22,('Room for refinement',om,j,i,q,d,current))
        return [(2*q,d+1),(2*q+1,d+1)]
    while todo:
        trial=[]
        new=[]
        for q,d in todo:
            h=.125*2.**(-d)
            w=5.+(2*q+1)*h
            block=series(band,w,h,p.kc,radii)
            if block is None:
                new.extend(divide(q,d))
                continue
            a,z,inc,coarse,gamma,schur,wt=block[2]
            meta=dict(Omega=om,sector=sectorname(j),left=w-h,right=w+h,depth=d,
                      gamma=gamma,schur=schur,terminal=a,remainder=inc*1.e6)
            if coarse<=min(floor):
                accepted.append((meta,coarse*np.ones(len(configs)),None))
                continue
            lo,hi,error=vertices(deltas.reshape(-1,3),w+band.s.v0,h,p.kc,block)
            limit=np.minimum(coarse,(hi[:,None,:]+inc*distances).max(axis=2).min(axis=1))
            need(np.all(limit>=lo.max(axis=1)-1.e-14),'Gain enclosure')
            current=np.maximum(current,lo.max(axis=1))
            witnesses.append((meta,limit,(lo,hi,error)))
            trial.append((q,d,meta,limit,(lo,hi,error)))
        for q,d,meta,limit,values in trial:
            if np.all(limit<=np.maximum(floor,current+tol*1.e-12*ref[0])):
                accepted.append((meta,limit,values))
            else:
                new.extend(divide(q,d))
        todo=new
    accepted.sort(key=lambda t:t[0]['left'])
    need(accepted[0][0]['left']==5. and accepted[-1][0]['right']==9. and all(
         a[0]['right']==b[0]['left'] for a,b in zip(accepted,accepted[1:])),'Frequency coverage')
    report=[]
    leaves=[]
    for m,(label,b,lo,hi,points) in enumerate(configs):
        key=dict(path='PQ'[i],policy=label,b=b,Omega=om,sector=sectorname(j))
        lead=max(accepted,key=lambda t:t[1][m])
        low=max(witnesses,key=lambda t:t[2][0][m].max(),default=None)
        u=lead[1][m]*1.e6
        record=dict(**key,slabs=len(accepted),gain_upper=u,upper_ppm=1.e6*(u/ref[0]-1),lo_ref=ref[0],hi_ref=ref[1],
                    k_minus=lo[0],d_minus=lo[1],k_plus=hi[0],d_plus=hi[1])
        if low:
            idx=np.argmax(low[2][0][m])
            c,res,dk,dd,k,d,dm=points[idx]
            w=(low[0]['left']+low[0]['right'])/2
            l=low[2][0][m,idx]*1.e6
            record.update(gain_lower=l,lower_ppm=1.e6*(l/ref[1]-1),omega=w,c=c,dm=dm,dk=dk,dd=dd,k=k,d=d)
        else: record.update(dict.fromkeys('gain_lower lower_ppm omega c dm dk dd k d'.split(),''))
        report.append(record)
    for meta,limit,values in accepted:
        leaves.append(dict(path='PQ'[i],**meta,vertices=0 if values is None else 64,
                  **{label+str(b):gain*1.e6 for (label,b,*_),gain in zip(configs,limit)}))
    return report,leaves
