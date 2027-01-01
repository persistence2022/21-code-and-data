from port_basis import *
from collections import defaultdict
from scipy.optimize import minimize_scalar
import time
NPH=2048
TARGET=5.e-7
METRIC=('elastic','stroke')
MATRIX=np.exp(1j*np.outer(np.arange(3)*2*np.pi/3,[0,1,-1]))/np.sqrt(3.)
def restricted(r,cap):
    if not 1/np.sqrt(3.)<=cap<=1.:raise ValueError('Amplitude fraction')
    a=abs(r)
    x=a.max(axis=-2);z=a.min(axis=-2)
    y=np.maximum(z,np.minimum(x,a.sum(axis=-2)-x-z))
    m=np.sqrt(x*x+y*y+z*z)
    u=np.sqrt(max(0.,1.-cap*cap))
    tail=np.sqrt(y*y+z*z)
    w=np.sqrt(max(0.,1.-2*cap*cap))
    return np.where(x<=cap*m,m,np.where(y*u<=cap*tail,cap*x+u*tail,cap*(x+y)+w*z))
def fractions(v,cap):
    a=abs(v);order=np.argsort(-a)
    weights=np.zeros(3)
    for j in range(3):
        r=order[j:]
        length=np.sqrt(max(0.,1.-j*cap*cap))
        q=norm(a[r])
        test=a[r]*length/q if q else np.full(len(r),length/np.sqrt(len(r)))
        if j==2 or test[0]<=cap:
            weights[r]=test
            break
        weights[r[0]]=cap
    out=weights*np.exp(-1j*np.angle(v))
    need(max(abs(out))<=cap+2e-13 and abs(norm(out)-1.)<1e-12,'Per-blade allocation')
    return out
def amplitude(response,family):
    if isinstance(family,float):return restricted(response,family)
    if family in ('sector','local'):return abs(response).max(axis=-2)
    if family=='equal':return abs(response).sum(axis=-2)/np.sqrt(3.)
    return norm(response,axis=-2)
def score(h,family):
    if isinstance(family,float):return float(restricted((h@MATRIX.conj().T)[:,None],family).item())
    if family=='sector':return abs(h).max()
    if family=='local':return abs(h@MATRIX.conj().T).max()
    if family=='equal':return abs(h@MATRIX.conj().T).sum()/np.sqrt(3.)
    return norm(h)
def controls(s,w,h,family):
    values=[b.local(w,h,controls=True)for b in s]
    if any(v is None for v in values):return None
    raw,dx,rem,gamma,d=zip(*values)
    z=np.stack([r[:,1:]for r in raw],axis=2)
    if family in ('equal','local')or isinstance(family,float):z=MATRIX.conj()@z
    l=z.shape[-1]//2
    powers=np.arange(-l,l+1)
    err=norm(np.array(dx)[:,1:3],axis=0)
    rad=norm(np.array(rem)[:,1:3],axis=0)
    def sampled(u,size):
        a=np.zeros(u.shape[:-1]+(size,),complex)
        a[...,powers%size]=u
        grid=amplitude(np.fft.ifft(a,axis=-1)*size,family)
        return grid.max(axis=-1),grid.argmax(axis=-1)
    coarse,_=sampled(z,64)
    eta=norm(z,axis=-2)@(powers**2)
    coarse_upper=coarse+.5*(np.pi/64)**2*eta
    fine,idx=sampled(z[0],NPH)
    lower=fine-err
    hi=coarse_upper.max(0)+rad
    return lower,hi,max(gamma),min(d),np.array([err,rad]),z,eta,idx,coarse_upper
def upgrade(v,family):
    low,hi,g,d,b,z,eta,idx,pre=v
    ans=[]
    l=z.shape[-1]//2
    for q in range(2):
        which=pre[:,q]>=low[q]-b[1,q]
        a=np.zeros((which.sum(),3,NPH),complex)
        a[:,:,np.arange(-l,l+1)%NPH]=z[which,q]
        grid=amplitude(np.fft.ifft(a,axis=-1)*NPH,family)
        upper=grid.max(-1)+.5*(np.pi/NPH)**2*eta[which,q]
        ans.append(max(low[q],(upper.max()if which.any()else 0.)+b[1,q]))
    return low,np.array(ans),g,d,idx
def envelope(s,tol,family):
    todo=[(j,0)for j in range(16)]
    best=np.zeros(2)
    leaves=[]
    def split(n,k):
        need(k<22,('Unresolved peak',n,k,best))
        return [(2*n,k+1),(2*n+1,k+1)]
    while todo:
        retry=[]
        batch=[]
        for j,k in todo:
            h=math.ldexp(.125,-k)
            w=5.+(2*j+1)*h
            y=controls(s,w,h,family)
            if y is None:retry.extend(split(j,k))
            else:
                batch.append((j,k,w,h,y))
                best=np.maximum(best,y[0])
        for j,k,w,h,y in batch:
            if np.any(y[1]>best*(1+tol)):
                lo,hi,g,d,idx=upgrade(y,family)
            else:lo,hi,g,d,idx=*y[:4],y[7]
            if np.any(hi>best*(1+tol)):retry.extend(split(j,k))
            else:leaves.append((w,h,lo,hi,g,d,idx))
        if not retry:
            peak=np.max([u[2]for u in leaves],axis=0)
            kept=[]
            for v in leaves:
                if np.any(v[3]>peak*(1+tol)):
                    w,h=v[:2]
                    retry.extend(split(round(((w-5.)/h-1)*.5),round(np.log2(.125/h))))
                else:kept.append(v)
            best=peak
            leaves=kept
        todo=retry
    leaves.sort(key=lambda r:r[0])
    need(leaves[0][0]-leaves[0][1]==5 and leaves[-1][0]+leaves[-1][1]==9 and all(a[0]+a[1]==b[0]-b[1]for a,b in zip(leaves,leaves[1:])),'Frequency partition')
    lo,hi=map(np.array,zip(*[(r[2],r[3])for r in leaves]))
    lower,upper=lo.max(0),hi.max(0)
    need(np.all((hi>=lo)&np.isfinite(hi))and np.all(upper<=lower*(1+tol+1e-13)),('Joint enclosure',upper/lower-1,np.min(hi-lo)))
    return leaves,lo,hi
def witness(y,p,ratio,k,d,b,q,lo,hi,x0,psi0,family):
    trial=Trial(y,p,ratio,k,d,nm=10)
    powers=trial.q
    inc=2*np.pi/NPH
    def scan(w):
        a=np.array([trial.coefficients(w,j)[q+1,b]for j in range(3)])
        def fun(psi):return -score(a@np.exp(1j*powers*psi),family)
        sol=minimize_scalar(fun,bounds=(psi0-6*inc,psi0+6*inc),method='bounded',options={'xatol':1.e-11})
        return max([(-sol.fun,sol.x),(-fun(psi0),psi0)])
    wsol=minimize_scalar(lambda w:-scan(w)[0],bounds=(max(5.,x0-.01),min(9.,x0+.01)),method='bounded',options={'xatol':2e-10})
    g,omega,psi=max((scan(w)[0],w,scan(w)[1])for w in (x0,wsol.x))
    psi=psi%(2*np.pi)
    h=[]
    ms=0.
    for j in range(3):
        z,_,_,err=solve_physical(y,p,p.mi*ratio,k*1000,d*1000,j,omega,external=b)
        h.append(z[q+1,0]@np.exp(1j*powers*psi))
        ms=max(ms,max(err))
    h=np.array(h)
    best=score(h,family)
    if isinstance(family,float):
        f=fractions(h@MATRIX.conj().T,family)
        weights=MATRIX.conj().T@f
    elif family=='sector':
        weights=np.zeros(3,complex)
        kmax=np.argmax(abs(h))
        weights[kmax]=np.exp(-1j*np.angle(h[kmax]))
        f=MATRIX@weights
    elif family=='local':
        a=h@MATRIX.conj().T
        f=np.zeros(3,complex)
        kmax=np.argmax(abs(a))
        f[kmax]=np.exp(-1j*np.angle(a[kmax]))
        weights=MATRIX.conj().T@f
    elif family=='equal':
        a=h@MATRIX.conj().T
        f=np.exp(-1j*np.angle(a))/np.sqrt(3.)
        weights=MATRIX.conj().T@f
    else:
        weights=h.conj()/norm(h)
        f=MATRIX@weights
    z,_,_,err=solve_physical(y,p,p.mi*ratio,k*1000,d*1000,0,omega,external=b,amplitudes=f)
    ms=max(ms,max(err))
    point=z[q+1,0]@np.exp(1j*powers*psi)
    dif=abs(point/best-1)
    need(dif<1e-9 and ms<1e-10 and abs(norm(f)-1)<1e-12 and abs(g/best-1)<1e-8,'Weight reconstruction')
    need(lo*(1-1e-8)<=point.real<=hi*(1+1e-8),('Reconstructed point',lo,point,hi))
    item=dict(omega=omega,azimuth=psi,amplitude=point.real,norm_load=norm(f),reconstruction=dif,balance=ms)
    for group,v in [('sector',weights),('blade',f),('response',h)]:
        for j,x in enumerate(v):
            lab=group+('_'+sectorname(j)if group!='blade'else str(j+1))
            item[lab+'_re']=x.real
            item[lab+'_im']=x.imag
    return item
def calculate(cfg):
    n,t,which,family=cfg
    start=time.perf_counter()
    d=load(C/'demand/primary/settings.csv')
    dd={(int(v['H']),v['command'],int(v['receiver']),float(v['Omega'])):v for v in d if int(v['n'])==n and int(v['micro'])==t}
    with tempfile.TemporaryDirectory(dir=D)as td:
        _,model,ratio=systems(N,Path(td),n,t,(6,8,10))
    leaves=[];records=[]
    for H,label,i,om in sorted(dd):
        if which and (H,label,i,om)not in which:continue
        rec=dd[H,label,i,om]
        key=rec['case']
        p=model.sets[i]
        k,d=(float(rec[a])for a in ('k_kNm','d_kNsm'))
        y=change_order(model.system[i][om],H)
        for b in (0,1):
            bands=[cap_input(Band(y,p,k,d,j),p,j,b)for j in range(3)]
            tiles,lo,hi=envelope(bands,TARGET,family)
            code=f'{key}_{label}_{"PQ"[i]}_{om}_{b}'
            for w,h,a,c,g,r,ix in tiles:
                leaves.append(dict(id=code,left=w-h,right=w+h,elastic_low=a[0],elastic_high=c[0],stroke_low=a[1],stroke_high=c[1],gamma=g,margin=r))
            for q,m in enumerate(METRIC):
                imax=np.argmax(lo[:,q])
                tl=tiles[imax]
                L=lo[imax,q];U=hi[:,q].max()
                row=dict(id=code,case=key,n=n,H=H,pretension_N=rec['tension_N'],command=label,k_kNm=k,d_kNsm=d,
                    path='PQ'[i],Omega=om,external=b,quantity=m,lower=L,upper=U,intervals=len(tiles),
                    midpoint=tl[0],phase_grid=tl[6][q]*2*np.pi/NPH)
                row.update(witness(y,p,ratio,k,d,b,q,L,U,tl[0],row['phase_grid'],family))
                records.append(row)
        if len(records)%16==0 or which:print(n,t,H,label,i,om,len(records),len(leaves),round(time.perf_counter()-start,2),flush=True)
    return leaves,records
def summary(records,small):
    groups=defaultdict(list)
    for v in records:groups[v['case'],v['command'],v['external']].append(v)
    if not small:need(len(groups)==98 and len(records)==1176,'Configuration count')
    result=[]
    for (case,label,b),rr in sorted(groups.items()):
        a=rr[0]
        row={j:a[j]for j in ('case','n','H','pretension_N','command','k_kNm','d_kNsm','external')}
        for m in METRIC:
            f=[r for r in rr if r['quantity']==m]
            w=max(f,key=lambda i:i['lower'])
            low=w['lower']
            high=max(r['upper']for r in f)
            margin=low-max([r['upper']for r in f if r!=w]+[0.])
            row[m+'_path']=w['path']
            row[m+'_Omega']=w['Omega']
            row[m+'_omega']=w['omega']
            row[m+'_azimuth']=w['azimuth']
            row[m+'_lo']=low;row[m+'_hi']=high
            row[m+'_margin']=margin
            row[m+'_id']=w['id']
        for col in ('lo','hi'):
            other='hi'if col=='lo'else 'lo'
            row['switch_'+col]=row['elastic_'+col]/row['stroke_'+other]
            row['input_'+col]=min(3.60/row['elastic_'+other],1./row['stroke_'+other])
        result.append(row)
    return result
def run(small=False,family='combined'):
    cfg=[(576,500,[(8,'retain',0,1.27),(8,'retain',1,.75)])]if small else [(n,t,None)for n in (384,576,768)for t in (100,500)]
    cfg=[(*q,family)for q in cfg]
    prefix=family
    rows=[];leaves=[]
    with ProcessPoolExecutor(max_workers=min(jobs(),len(cfg)))as pool:
        for lf,r in pool.map(calculate,cfg):leaves+=lf;rows+=r
    save(prefix+'_bands.csv',leaves)
    save(prefix+'_peaks.csv',rows)
    tab=summary(rows,small)
    save(prefix+'_limits.csv',tab)
    print('Mixtures',len(leaves),len(rows),len(tab),max(r['upper']/r['lower']-1 for r in rows),flush=True)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--small',action='store_true')
    p.add_argument('--family',choices=('sector','local','equal','combined'),default='combined')
    opts=p.parse_args()
    run(opts.small,opts.family)
