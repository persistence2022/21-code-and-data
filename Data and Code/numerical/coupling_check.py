from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from fractions import Fraction
from decimal import Decimal
from types import SimpleNamespace
import argparse,csv,sys,os,hashlib,math,time,platform,datetime,json
for var in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[var]='1'
import numpy as np
from numpy.linalg import norm,solve
import scipy
C=Path(__file__).resolve().parent
sys.path.insert(0,str(C))
FORMAL=['n576_H8_load'+s for s in ['0','100','500']]
KIND=['implementation','radius','mesh']
def require(z,msg):
    if not z:raise ArithmeticError(msg)
def table(f):
    with f.open(encoding='utf-8-sig',newline='')as s:return list(csv.DictReader(s))
def write(f,arr):
    with f.open('w',encoding='utf-8-sig',newline='')as s:
        w=csv.DictWriter(s,fieldnames=list(arr[0]))
        w.writeheader();w.writerows(arr)
def digest(f):
    with f.open('rb')as fd:return hashlib.file_digest(fd,'sha256').hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def fval(r,*keys):return np.array([float(r[k])for k in keys])
def magnitudes(a):return np.sqrt(np.sum(abs(a)**2,axis=-1))
def roots(c,home):
    import balance_static as bs
    from model import basis
    from factorized import decompose
    t,=[q for q in table(home/'results/rotors.csv')if q['MW']=='5']
    return basis(5,c),bs,decompose,fval(t,'MT','KT','CT')
def assemble(shared,s,i,om):
    beam,bs,decompose,tower=shared
    data=table(s/'geometry.csv')
    knots=sorted([r for r in data if int(r['profile'])==i],key=lambda r:int(r['node']))
    x,e=(np.array([float(r[k])for r in knots])for k in ('x_m','e_m'))
    force=float(table(s/'reassembled.csv')[i]['tension_N'])
    dev=fval(table(s/'device.csv')[i],'mc_kg','mi_kg','kc_Nm')
    u,theta=bs.values(beam.mesh,x)

    dx,dy=np.diff(x),np.diff(e)
    lengths=np.hypot(dx,dy)
    port=(dx/lengths)@np.diff(e[:,None]*theta,axis=0)-(dy/lengths)@np.diff(u,axis=0)
    U=beam.U
    K=np.eye(U.shape[1])+om**2*beam.a['S']
    if force:
        J=(U.T@bs.hessian(beam.mesh,x,e))@U
        K+=.5*force*(J+J.T)
    mu,V,stat=decompose(beam.b['M'].toarray(),K,U,beam.a['M'])
    G=V.T@(beam.a['G']@V)
    p=V.T@np.column_stack([U[-2],U.T@port,U.T@beam.b['H']])
    return SimpleNamespace(mu=mu,grav=.25*(G+G.T),p=p,alpha=beam.b['alpha'],om=om,device=dev,tower=tower,stat=stat)

def mixed(m,H,row):

    w=float(row['omega'])
    j=int(row['sector'])-1
    k=np.arange(-H,H+1)
    n=len(k)
    v=w+k*m.om
    selected=(k+[0,1,-1][j])%3==0
    vt=v[selected]
    nc=len(vt)
    adj=np.abs(k[:,None]-k[selected])==1
    mc,mi,kc=m.device
    mt,kt,ct=m.tower
    tri=adj*np.sqrt(.75/kt)*vt**2
    tip,act,hub=m.p.T
    act=act*math.sqrt(kc)
    rhs=np.zeros((n,len(tip),1+n+nc))
    rhs[H,:,0]=tip
    rhs[np.arange(n),:,np.arange(1,n+1)]=act
    rhs[:,:,1+n:]=hub[:,None]*tri[:,None,:]
    diag=1+(1j*m.alpha*v-v*v)[:,None]*m.mu
    X=rhs/diag[:,:,None]
    scale=norm(rhs,axis=(0,1))
    require(np.all(scale>0),'zero load')
    for steps in range(1,81):

        Y=np.ascontiguousarray(X.transpose(1,0,2))
        GW=(m.grav@Y.view(float).reshape(len(tip),-1)).view(complex).reshape(Y.shape).transpose(1,0,2)
        src=rhs.astype(complex)
        src[1:]+=GW[:-1]
        src[:-1]+=GW[1:]
        res=float(max(norm(src-diag[:,:,None]*X,axis=(0,1))/scale))
        if res<2.e-13:break
        X=src/diag[:,:,None]
    require(res<1.e-10,('diagonal residual',res))
    toe=np.einsum('j,ijk->ik',tip,X)
    sig=np.vstack((np.einsum('j,ijk->ik',act,X),tri.T@np.einsum('j,ijk->ik',hub,X)))
    wt=sig[:,1:]
    defect=norm(wt-wt.T)/norm(wt)
    require(defect<1.e-10,('free reciprocity',defect))

    h=1-2*mc*v*v/kc
    a=1+mc*v*v/kc
    shaft=1+(1j*ct*vt-mt*vt*vt)/kt
    sign=np.r_[-h,np.ones(nc)]
    L=np.diag(np.r_[np.ones(n),shaft])-wt*sign
    W=wt[:,:n]*a
    z=solve(L,np.column_stack((sig[:,0],W)))
    B=toe[:,1:]*sign
    v0=toe[:,0]+B@z[:,0]
    M=B@z[:,1:]+toe[:,1:1+n]*a
    K0=np.diag(1-(mi+2*mc)*v*v/kc)-a[:,None]*z[:n,1:]
    q=a*z[:n,0]
    pair=(float(row.get('u',row.get('k_permille'))),float(row.get('v',row.get('d_permille'))))
    ppm=int(row.get('ppm','1000'))
    scales=1+np.array(pair)*ppm*1.e-6
    den=float(row.get('reference',row.get('denominator')))
    obj=Cut(K0,q,v0*1.e6/den,M*1.e6/den,scales[0]*1000./kc,scales[1]*1000*v/kc)
    def coupled(command):
        ka,da=command*scales
        Z=np.diag(1+((1000*ka+1j*v*1000*da)-(mi+2*mc)*v**2)/kc)
        A=np.block([[L,-W],[-np.pad(np.diag(a),((0,0),(0,nc))),Z]])
        r=np.r_[sig[:,0],np.zeros(n)]
        full=solve(A,r)
        rr=norm(A@full-r)/norm(r)
        y=toe[:,0]+B@full[:n+nc]+(toe[:,1:n+1]*a)@full[n+nc:]
        return norm(y)*1.e6,float(rr)
    return obj,coupled,dict(free_res=res,reciprocity=defect,iterations=steps,mode_count=len(tip),
                             mass_error=m.stat['mass_defect'],energy_error=m.stat['energy_defect'])


s=np.array([-1.,0.,1.])
s2=np.array([1.,-1.,1.])
xx=np.repeat(s,3)
yy=np.tile(s,3)
BASIS=np.stack([np.ones(9),xx,yy,np.repeat(s2,3),xx*yy,np.tile(s2,3)])
class Cut:
    def __init__(self,A,r,b,M,c,d):
        self.A=A; self.r=r; self.b=b; self.M=M; self.c=c; self.d=d
        self.Id=np.eye(len(A))
    def matrix(self,point):
        return self.A+np.diag(point[0]*self.c+1j*self.d*point[1])
    def direct(self,point):
        return norm(self.b+self.M@solve(self.matrix(point),self.r))
    def lower(self,X):

        diag=X[:,0,None]*self.c+1j*self.d*X[:,1,None]
        Q=np.linalg.inv(self.A+diag[:,:,None]*self.Id)
        p=X[:,2,None]*self.c
        z=X[:,3,None]*self.d
        strength=np.hypot(p,z)
        tau=np.sqrt(np.sum(abs(Q*strength[:,None,:])**2,axis=(1,2)))
        use=tau<.98
        h=Q@self.r
        y=self.b+h@self.M.T
        g=magnitudes(y)
        require(np.all(np.isfinite(g)) and np.all(g>0),'projection at center')
        proj=(y.conj()/g[:,None])@self.M
        l=(proj[:,None,:]@Q)[:,0,:]
        def action(v):return (Q@v[:,:,None])[:,:,0]
        def dot(t,u):return np.sum(t*u,axis=1).real
        hp=action(p*h)
        hz=action((1j*z)*h)
        t=l*p
        u=l*(1j*z)
        dx=-dot(t,h);dy=-dot(u,h)
        dxx=dot(t,hp);dxy=dot(t,hz)+dot(u,hp);dyy=dot(u,hz)
        tail=magnitudes(l*strength)*tau*(magnitudes(hp)+magnitudes(hz))/np.maximum(1-tau,.02)
        raw=np.column_stack([g-tail,dx,dy,dxx,dxy,dyy])@BASIS
        raw[~use]=0.
        return raw,np.column_stack([dx,dy]),tau,g

STRATEGIES=('single','equal','slope','envelope')

def combine(a,b,rule):

    P,e,pt,pg=a
    Q,f,qt,qg=b
    independent=np.maximum(P.min(axis=1),Q.min(axis=1))
    best=independent.copy()
    weights=(P.min(axis=1)>=Q.min(axis=1)).astype(float)
    def offer(w):
        lo=(w[:,None]*P+(1-w[:,None])*Q).min(axis=1)
        mask=lo>best
        best[mask]=lo[mask]
        weights[mask]=w[mask]
    if rule=='single':
        return best,independent,weights
    if rule=='equal':
        offer(np.full(len(e),.5))
    elif rule=='slope':
        for i in [0,1]:
            t=e[:,i]-f[:,i]
            w=np.divide(-f[:,i],t,out=np.full(len(f),.5),where=t!=0).clip(0.,1.)
            offer(w)
    elif rule=='envelope':


        a=P-Q
        for j in range(1,9):
            for k in range(j):
                den=a[:,j]-a[:,k]
                value=np.divide(Q[:,k]-Q[:,j],den,out=np.zeros(len(e)),where=den!=0)
                offer(value.clip(0.,1.))
    else:raise ValueError(rule)
    return best,independent,weights

def lattice(level,idx):
    n=len(idx)
    k=np.zeros(n,np.int64)
    d=k.copy()
    for j in range(level):
        k|=((idx>>(2*j))&1)<<j
        d|=((idx>>(2*j+1))&1)<<j
    h=1000./(1<<level);v=65./(1<<level)
    return np.column_stack(((2*k+1)*h,80.+(2*d+1)*v,np.full(n,h),np.full(n,v)))

def sweep(cuts,target,max_level=23,rule='slope'):
    idx=np.array([0],dtype=np.int64)
    records=[]
    for depth in range(max_level+1):
        require(len(idx)<200000,'work limit')
        hold=[]
        for start in range(0,len(idx),256):
            ix=idx[start:start+256];X=lattice(depth,ix)
            a,b=[c.lower(X)for c in cuts]
            lower,individual,w=combine(a,b,rule)
            done=lower>=target
            centre=np.maximum(a[3],b[3])
            require(np.all(np.isfinite(lower))and np.all(centre+3.e-13>=lower),'box exceeds a physical test')
            for j in np.flatnonzero(done):
                records.append(dict(level=depth,key=int(ix[j]),weight=float(w[j]),minimum=float(lower[j]),
                        single=float(individual[j]),centre=float(centre[j]),P_ratio=float(a[2][j]),Q_ratio=float(b[2][j])))
            if (~done).any():hold.append(ix[~done])
        if not hold:break
        ix=np.concatenate(hold)
        if depth==max_level:
            return records,ix
        idx=(ix[:,None]*4+np.arange(4,dtype=np.int64)).ravel()
    return records,np.array([],np.int64)

def check_partition(records):
    last=max(r['level']for r in records)
    span=[]
    for r in records:
        w=4**(last-r['level'])
        span.append((w*r['key'],w*(r['key']+1)))
    span.sort()
    require(span[0][0]==0 and span[-1][1]==4**last and
            all(x[1]==y[0]for x,y in zip(span,span[1:])),'unfilled or overlapping cells')
    return last

def unit():
    rng=np.random.default_rng(215021)
    for u,v in rng.uniform(-1,1,(64,2)):
        coeff=rng.normal(size=6)
        poly=coeff@np.array([1,u,v,u*u,u*v,v*v])
        def weights(x):return np.array([(1-x)**2,2*(1-x*x),(1+x)**2])/4
        shape=np.kron(weights(u),weights(v))
        require(abs(poly-(coeff@BASIS)@shape)<2.e-14,'Bernstein transform')

    linear=np.tile(xx,(1,1))
    a=(1.+.2*linear,np.array([[.2,0.]]),None,None)
    b=(1.-.3*linear,np.array([[-.3,0.]]),None,None)
    both,one,wt=combine(a,b,'slope')
    require(abs(both[0]-1.)<1.e-14 and abs(wt[0]-.6)<1.e-14 and one[0]<.81,'blend')
    for rule in STRATEGIES:
        value=combine(a,b,rule)[0][0]
        require(abs(value-{'single':.8,'equal':.95,'slope':1.,'envelope':1.}[rule])<1e-14,'control order')

    from scipy.optimize import linprog
    sample=rng.normal(size=(2,37,9))
    coeff=rng.normal(size=(2,37,2))
    data=[(s,c,None,None)for s,c in zip(sample,coeff)]
    full=combine(*data,'envelope')[0]
    for i,(a,b) in enumerate(zip(*sample)):
        lp=linprog([0,-1],np.column_stack([b-a,np.ones(9)]),b,
                   bounds=[(0,1),(None,None)],method='highs')
        require(lp.success and abs(full[i]+lp.fun)<2.e-11,'independent affine optimum')
    for alg in STRATEGIES[:-1]:
        require(np.all(full+1.e-12>=combine(*data,alg)[0]),'dominance')
    print('Checked 37 epigraph LPs, all four policies and both endpoints.',flush=True)
    scalar=Cut(np.array([[1.+0j]]),np.ones(1),np.zeros(1),np.eye(1),1.e-6,np.ones(1)*1.e-5)
    require(abs(scalar.direct([2000.,210.])-1./math.hypot(1.002,.0021))<1.e-15,'corner truth')
    cover,other=sweep([scalar,scalar],.997,4)
    require(len(other)==0 and check_partition(cover)>=0,'trivial positive problem')
    failed,other=sweep([scalar,scalar],1.001,3)
    require(len(other)==64 and not failed,'negative control')
    ct=0
    for size in [2,7,17]:
        noise=lambda k:rng.normal(size=k)+1j*rng.normal(size=k)
        for j in range(6):
            A=2*np.eye(size)+noise((size,size))*.025
            c=Cut(A,noise(size),noise(size),noise((size,size))*.3,.0003,rng.normal(size=size)*.001)
            samples=rng.uniform([0,80,.1,.1],[2000,210,112,12],size=(8,4))
            r=c.lower(samples)[0]
            for box,terms in zip(samples,r,strict=True):
                for u,v in [(-1,-1),(1,1),(-1,1),(1,-1),*rng.uniform(-1,1,(5,2))]:
                    actual=c.direct(box[:2]+box[2:]*[u,v])
                    w=np.kron(weights(u),weights(v))
                    require((terms@w)<=actual+1.e-12,'random vector lower bound')
                    ct+=1
    for d in range(5):
        x=lattice(d,np.arange(4**d))
        require(len(set(map(tuple,x)))==4**d and min(x[:,0]-x[:,2])==0 and max(x[:,1]+x[:,3])==210,'tile coordinates')
    print('Unit checks passed. Bernstein identities 64. Complex tests',ct,'Positive, infeasible and cancellation controls.',flush=True)


def sample_cell(out,cuts,entries,target):

    selected=min((r for r in entries if r['single']<target),key=lambda r:(r['minimum'],r['key']))
    l=selected['level']
    box=lattice(l,np.array([selected['key']]))
    a,b=[c.lower(box)for c in cuts]
    choices=[]
    for rule in STRATEGIES:
        lo,s,w=combine(a,b,rule)
        choices.append(dict(rule=rule,weight=w[0],minimum=lo[0]))
    p=a[0][0]
    q=b[0][0]
    shift=a[1][0]-b[1][0]
    direction=shift/np.max(abs(shift))
    rows=[]
    for t in np.linspace(-1.,1.,201):
        u,v=direction*t
        k,d=actual=box[0,:2]+box[0,2:]*np.array([u,v])
        def weights(x):
            return np.array([(1-x)**2,2*(1-x*x),(1+x)**2])/4
        base=np.kron(weights(u),weights(v))
        P,Q=[cut.direct(actual)for cut in cuts]
        require(P+3.e-13>=base@p and Q+3.e-13>=base@q,'cell bounds')
        rows.append(dict(position=t,k_kNm=k,d_kNsm=d,P=P,Q=Q,lower_P=base@p,lower_Q=base@q,
                slope=selected['weight'],target=target,level=l,key=selected['key']))
    weights=sorted(set([*np.linspace(0.,1.,1001),*(r['weight']for r in choices)]))
    envelope=[dict(weight=u,minimum=(u*p+(1-u)*q).min(),target=target,
                **{'is_'+r['rule']:int(u==r['weight'])for r in choices})for u in weights]
    verify=[dict(level=l,key=selected['key'],k_center=box[0,0],d_center=box[0,1],half_k=box[0,2],
            half_d=box[0,3],path=path,dx=s[1][0,0],dy=s[1][0,1],ratio=s[2][0],gain=s[3][0],
            **{'b'+str(j):value for j,value in enumerate(s[0][0])})for path,s in zip('PQ',(a,b))]
    for name,arr in [('slice',rows),('weights',envelope),('terms',verify)]:write(out/(name+'.csv'),arr)

def plan(kind,s):
    if kind=='implementation':
        w=table(s/'constraints.csv')
        lower,=[x for x in table(s/'comparison.csv') if x['command']=='known'and x['group']=='all'and x['role']=='2']
        target=1+float(lower['robust_lower_pct'])/100
        radius=1000
    else:
        w=table(s/'witnesses.csv')
        target=1.0010000003
        radius=int(w[0]['ppm'])
    require(len(w)==2 and [int(r['route'])for r in w]==[0,1],'two fixed carriers')
    return w,target,radius

def run(work,out,label,kind):
    t0=time.perf_counter()
    s=work/(kind+'_results')/label
    pilot=label=='pilot'
    n=(6 if pilot else 16) if kind=='mesh' else (4 if pilot else 12)
    H=(7 if pilot else 10) if kind=='mesh' else (5 if pilot else 8)
    shared=roots(n,work/'run')
    w,target,radius=plan(kind,s)
    cuts=[];meta=[]
    for i,row in enumerate(w):
        b=assemble(shared,s,i,float(row['Omega']))
        op,point,check=mixed(b,H,row)
        if kind=='implementation':
            u=fval(row,'k_permille','d_permille')
            cmd=fval(row,'k_actual','d_actual')/(1+.001*u)
            den=float(row['denominator'])
        else:
            cmd=fval(table(s/'comparison.csv')[-1],'k_kNm','d_kNsm')
            den=float(row['reference'])
            u=fval(row,'u','v')
        require(tuple(u)==[(-1,1),(1,-1)][i],'opposite directions')
        actual,err=point(cmd)
        reduced=float(op.direct(cmd)*den)
        rel=max(abs(a/float(row['gain'])-1)for a in [actual,reduced])
        for x in [[0.,80.],[0.,210.],[2000.,80.],[2000.,210.],[500.,120.],[1000.,145.]]:
            g,sym=point(np.asarray(x))
            err=max(sym,err)
            rel=max(rel,abs(op.direct(x)*den/g-1))
        rec=dict(group=kind,case=label,path='PQ'[i],n_el=n*48,H=H,omega=row['omega'],Omega=row['Omega'],
              sector=row['sector'],radius=radius,sign_k=int(u[0]),sign_d=int(u[1]),reference=den,
              old_gain=float(row['gain']),mixed_gain=actual,reduced_gain=reduced,
              worst_relative=rel,linear_residual=err,**check)
        print(kind,label,i,'witness',actual,row['gain'],'maximum difference',rel,'residual',check['free_res'],flush=True)
        require(max(err,rel)<1.e-10,(kind,label,'witness discrepancy',err,rel))
        cuts.append(op);meta.append(rec)

    guarded=target+2.e-10
    name=kind+'_'+label
    timing=[]
    output={}
    hist=[]

    rank=KIND.index(kind)+(0 if pilot else 3*FORMAL.index(label))
    for position in range(4):
        rule=STRATEGIES[(position+rank)%4]
        t=time.perf_counter()
        rows,open_keys=sweep(cuts,guarded,rule=rule)
        elapsed=time.perf_counter()-t
        dst=out/(name+'_'+rule+'.csv')
        if len(open_keys):
            np.savetxt(dst.with_suffix('.open.txt'),open_keys,fmt='%d')
            raise ArithmeticError(('undecided',rule,len(open_keys)))
        depth=check_partition(rows)
        write(dst,rows)
        count=(4*len(rows)-1)//3
        output[rule]=dict(group=kind,case=label,n_el=n*48,H=H,ppm=radius,target=target,guarded=guarded,
          rule=rule,least=min(q['minimum']for q in rows),centre_min=min(q['centre']for q in rows),
          area=260000,leaves=len(rows),levels=depth,boxes=count,
          helped=sum(q['single']<guarded for q in rows),helped_at_target=sum(q['single']<target for q in rows),
          max_witness_error=max(x['worst_relative']for x in meta),filename=dst.name,sha=digest(dst))
        stop=np.bincount([r['level']for r in rows],minlength=depth+1)
        visited=1
        for j,x in enumerate(stop):
            hist.append(dict(group=kind,case=label,rule=rule,level=j,visits=visited,closed=x))
            visited=4*(visited-x)
        require(not visited,'subdivision sequence')
        timing.append(dict(group=kind,case=label,rule=rule,order=position+1,seconds=elapsed))
        if not pilot and label==FORMAL[0]and kind=='radius'and rule=='slope':
            sample_cell(out,cuts,rows,target)
        print(kind,label,rule,'tested',count,'least',output[rule]['least'],'s',elapsed,flush=True)
    return [output[x]for x in STRATEGIES],meta,hist,timing

def sources(work,labels):
    home=work if work==C else work/'run'
    take={'source/'+p.relative_to(C).as_posix():digest(p)for p in C.rglob('*') if p.is_file() and
          ((p.suffix=='.py'and p.parent!=C/'plots' and p.name!='run_all.py')or p.relative_to(C).parts[0]in ['config','input'])}
    take['tables/results/rotors.csv']=digest(home/'results/rotors.csv')
    for k in KIND:
        for label in labels:
            for f in ['geometry','device','reassembled','comparison','constraints'if k=='implementation'else'witnesses']:
                name=k+'_results/'+label+'/'+f+'.csv'
                take['tables/'+name]=digest(work/name)
    return [dict(path=k,sha256=v)for k,v in sorted(take.items())]

def audit(work,folder,labels):
    p=folder
    require(table(p/'inputs.csv')==sources(work,labels),'matched input set')
    docs=table(p/'summary.csv')
    points=table(p/'witness.csv')
    hist=table(p/'histogram.csv')
    costs=table(p/'timing.csv')
    needed={'inputs.csv','summary.csv','witness.csv','histogram.csv','timing.csv'}
    require(len(docs)==len(costs)==12*len(labels) and len(points)==6*len(labels),'comparison size')
    require(len(set((x['group'],x['case'],x['rule'])for x in docs))==len(docs),'duplicate group')
    for l in labels:
        for g in KIND:
            def sub(rows):return [r for r in rows if r['case']==l and r['group']==g]
            reg={r['rule']:r for r in sub(docs)}
            witness,target,ppm=plan(g,work/(g+'_results')/l)
            for i,(r,w) in enumerate(zip(sub(points),witness,strict=True)):
                require(r['path']=='PQ'[i]and r['old_gain']==str(float(w['gain'])) and
                    all(r[k]==w[k]for k in ['Omega','omega','sector'])and
                    max(float(r[k])for k in ['linear_residual','worst_relative','free_res','reciprocity'])<1.e-10 and
                    all(abs(float(r[k])/float(w['gain'])-1.)<1.e-10 for k in ['mixed_gain','reduced_gain']),'witness identity')
            require(set(r['rule']for r in sub(costs))==set(STRATEGIES)and
              all(float(r['seconds'])>0 for r in sub(costs)),'timing completeness')
            for u in STRATEGIES:
                r=reg[u]
                f=g+'_'+l+'_'+u+'.csv'
                needed.add(f)
                require(r['filename']==f and digest(p/f)==r['sha'],'tree hash')
                leaves=table(p/f)
                final=check_partition([dict(level=int(r['level']),key=int(r['key']))for r in leaves])
                guard=target+2.e-10
                require(len(leaves)==int(r['leaves'])and 4*len(leaves)==3*int(r['boxes'])+1 and
                  final==int(r['levels']) and int(r['ppm'])==ppm and float(r['target'])==target and
                  float(r['guarded'])==guard and min(float(v['minimum'])for v in leaves)==float(r['least'])>=guard,'tree counts and exclusion')
                require(all(0<=float(x['weight'])<=1 and float(x['single'])<=float(x['minimum'])<=float(x['centre'])+3.e-13 for x in leaves),'cell inequalities')
                require(int(r['helped'])==sum(float(q['single'])<guard for q in leaves) and
                  int(r['helped_at_target'])==sum(float(q['single'])<target for q in leaves),'mixed decisions')
                if u in ('single','equal'):
                    require(all(float(x['weight']) in ((0.,1.)if u=='single'else (0.,.5,1.))for x in leaves),'allowed weights')
                hh=[x for x in sub(hist)if x['rule']==u]
                count=np.bincount([int(x['level'])for x in leaves])
                require([int(z['closed'])for z in hh]==list(count) and int(hh[0]['visits'])==1 and
                        all(4*(int(x['visits'])-int(x['closed']))==int(y['visits']) for x,y in zip(hh,hh[1:])) and
                        sum(int(z['visits'])for z in hh)==int(r['boxes']),'level histogram')
            n,e,s,o=[int(reg[k]['boxes'])for k in STRATEGIES]
            require(o<=min(s,e)<=max(s,e)<=n,'nested sets of weights')
    if labels==FORMAL:
        needed.update(['terms.csv','weights.csv','slice.csv'])
        require(len(table(p/'terms.csv'))==2 and len(table(p/'slice.csv'))==201,'mechanism samples')
        for r in table(p/'slice.csv'):
            require(all(float(r[g])+3.e-13>=float(r['lower_'+g])for g in ['P','Q']),'polynomial checks')
        require(len(table(p/'weights.csv'))>=1001,'weight resolution')
    require(needed=={z.name for z in p.iterdir()if z.is_file()},'result set')
    print('Joint bounds verified',len(docs),'trees',len(points),'fixed-frequency checks',flush=True)
    return needed

def main():
    p=argparse.ArgumentParser(description='Independent numerical replay of the archived two-carrier exclusion problems.')
    p.add_argument('task',choices=['unit','pilot','run','formal','audit','compare'])
    p.add_argument('work',nargs='?',type=Path)
    args=p.parse_args()
    require(not sys.flags.optimize,'do not disable assertions')
    unit()
    if args.task=='unit':return
    w=C if args.task=='audit'else args.work.resolve()
    if args.task!='audit':
        require(not w.is_relative_to(C) and not C.is_relative_to(w),'use an external work folder')
    for group,labels in [('pilot',['pilot']),('formal',FORMAL)]:
        d=w/'coupling_results'/group
        require(d.resolve().is_relative_to(w),d)
        if args.task in ['compare','audit'] or (args.task=='formal'and group=='pilot'):
            files=audit(w,d,labels)
            if args.task=='compare':
                ref=C/'coupling_results'/group
                require(all(digest(ref/f)==digest(d/f)for f in files-{'timing.csv'}),'repeatability')
            continue

        print('Start',group,now(),_identity(sys.version),_identity(platform.platform()),_identity(np.__version__),_identity(scipy.__version__),flush=True)
        d.mkdir(parents=True,exist_ok=True)
        require(all(x.resolve().is_relative_to(d) and not x.is_symlink()for x in d.iterdir()),'unexpected destination')
        inputs=sources(w,labels)
        calculations=[run(w,d,l,g)for l in labels for g in KIND]
        for i,filename in enumerate(['summary','witness','histogram','timing']):
            write(d/(filename+'.csv'),[q for item in calculations for q in item[i]])
        require(inputs==sources(w,labels),'source update during run')
        write(d/'inputs.csv',inputs)
        audit(w,d,labels)
        print('Done',group,now(),flush=True)
        if args.task=='pilot':return

if __name__=='__main__':main()

