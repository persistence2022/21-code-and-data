from pathlib import Path
import sys,os,time,datetime,json,hashlib
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
import wide
import bandcover as bc
import enclose_beam as eb
import second_rotor as sr
import second_box as sb
from gravity_beam import Bare
from ports import Dynamic,ports,beta
D=Path(__file__).resolve().parent
read=bc.read
norm=np.linalg.norm

def integrated(b,mw):

    st=sr.data(mw);div=b['div']
    with_sub=lambda col:np.r_[(col[:-1,None]+np.diff(col)[:,None]*(np.arange(div)/div)).ravel(),col[-1]]
    r=with_sub(st[:,0]);ei=with_sub(st[:,2])
    L=np.diff(r);n=len(L);a=ei[:-1];z=ei[1:]
    gram=np.array([[3*a+z,a+z],[a+z,a+3*z]]).transpose(2,0,1)*L[:,None,None]/12
    gram0=np.linalg.cholesky(gram).transpose(0,2,1)
    U=np.linalg.inv(gram0)
    defect=norm(U.transpose(0,2,1)@gram@U-np.eye(2))
    assert defect<1e-10
    rotation=.5*L[:,None]*U.sum(axis=1)
    displacement=L[:,None]**2*(2*U[:,0]+U[:,1])/6
    gap=r[1:,None]-r[None,1:]
    T=np.zeros((2*n,n,2))
    T[::2]=(displacement[None]+gap[:,:,None]*rotation[None])*(gap[:,:,None]>=0)
    T[1::2]=rotation[None]*(gap[:,:,None]>=0)
    T=T.reshape(2*n,2*n)
    out={'Q':T.T@ports(b,1)[0],'norm_error':defect}
    for name in ('M','S','G'):
        v=T.T@(b[name]@T)
        out[name]=.5*(v+v.T)
    return out

class System(bc.Sector):

    def __init__(self,y,p,x,r,k,d,j):
        self.omega=y.om;self.y=y
        n=self.n=y.orders;self.v0=n*y.om;self.center=y.N
        m=y.m;L=y.L;sz=m+1
        pick=(n+[0,1,-1][j])%3==0
        adj=(abs(n[:,None]-n)==1).astype(float)
        t,u,h=y.Qa.T
        a=x*u+(1-x)*beta*t
        b=np.r_[a,-1./np.sqrt(p.kc)]
        k0=p.kc*np.outer(b,b);k0[:m,:m]+=np.eye(m)
        k0[m,m]+=1000*k/p.kc
        m0=np.zeros_like(k0);m0[:m,:m]=y.mass+2*p.mc*np.outer(a,a)
        m0[m,m]=(r*p.mi+2*p.mc)/p.kc
        m0[m,:m]=m0[:m,m]=p.mc*a/np.sqrt(p.kc)
        c0=np.zeros_like(k0);c0[:m,:m]=y.alpha*y.mass;c0[m,m]=1000*d/p.kc
        I=np.eye(L);nt=pick.sum();g=np.pad(y.gravity,((0,1),(0,1)))
        R=np.kron(I,np.r_[t,0][:,None])
        self.R=np.vstack([R,np.zeros((nt,L))])
        self.proj=bc.op(self.R)
        V=np.repeat(self.v0,sz)
        nu=self.v0[pick]
        W=np.sqrt(.75/p.KT)*np.kron(adj[:,pick],np.r_[h,0][:,None])
        f=lambda main,link,diag:np.block([[main,link],[link.T,np.diag(diag)]])
        C=np.kron(I,c0);M=np.kron(I,m0)
        self.A0=f(np.kron(I,k0)-.5*np.kron(adj,g)+1j*V*C-M*V**2,
                  -W*nu**2,1+(1j*p.CT*nu-p.MT*nu**2)/p.KT)
        self.A1=f(1j*C-2*M*V,-2*W*nu,(1j*p.CT-2*p.MT*nu)/p.KT)
        self.A2=-f(M,W,np.full(nt,p.MT/p.KT))
        self.dim=len(self.A2)
        assert norm(self.A0-self.A0.T)<1e-9

class Point(eb.Slice):

    def __init__(self,y,p,U,w,j,x,r,ks,ds):
        n=y.orders;v=w+y.om*n
        self.eye=np.eye(y.L);self.n=y.L
        A=(abs(n[:,None]-n)==1).astype(float)[:,(n+[0,1,-1][j])%3==0]
        R=sr.rfac(p,v[(n+[0,1,-1][j])%3==0])
        T=U[:,2::3]@A
        W=U+T@np.linalg.solve(np.eye(len(R))-R[:,None]*(A.T@T[2::3]),R[:,None]*(A.T@U[2::3]))
        J=np.kron(self.eye,[beta*(1-x),beta*x/y.b['rest_slope'],0.])
        g=J@W[:,3*y.N];b=W[::3,3*y.N]
        A=J@W@J.T;B=W[::3]@J.T
        h=p.kc-2*p.mc*v**2;s=p.kc+p.mc*v**2
        to=np.linalg.solve(self.eye+A*h,np.column_stack([g,A*s]))
        t=to[:,0];q=to[:,1:]
        self.a=1e6*(b-B@(h*t))
        self.H=1e6*(B*s-(B*h)@q)
        self.h=s*t/(1000*ks)
        self.B=(np.diag(p.kc-(r*p.mi+2*p.mc)*v**2)-s[:,None]*q)/(1000*ks)
        self.v=v*ds/ks

def single_band(s,p,threshold=0.,tol=5e-6):


    w=np.linspace(p.band_low,p.band_high,17)
    trials=0;lo=0.;freq=0.;leaves=[]
    jobs=[(a,b,0)for a,b in zip(w[:-1],w[1:])]
    while jobs:
        a,b,i=jobs.pop()
        c=.5*(a+b)
        ok,o=bc.interval(s,c,.5*(b-a))
        trials+=1
        if ok:
            if o[0]-o[-1]>lo:lo=o[0]-o[-1];freq=c
            if o[1]<=max(threshold,lo)*(1+tol):
                leaves.append([a,b,i,*o]);continue
        if i>=26:raise ValueError(('subdivision failed',a,b,lo,o))
        jobs.extend([(a,c,i+1),(c,b,i+1)])
    leaves=np.array(sorted(leaves))
    assert leaves[0,0]==p.band_low and leaves[-1,1]==p.band_high
    assert (leaves[1:,0]==leaves[:-1,1]).all()
    hi=leaves[:,4].max()
    assert hi>=lo and hi<=max(threshold,lo)*(1+tol+1e-12)
    return lo,hi,freq,trials,leaves

def system_set(root,mw,div,N,rot):
    b=sr.beam(mw,div)
    basis=integrated(b,mw);p=sr.params(root,mw)
    return p,{om:bc.Energy(b,om,4,N,basis)for om in rot}

def tests(root,dest):
    rng=np.random.default_rng(215021)
    rows=[]
    for mw in (5,10):
        om=[1.27,sr.angles[-1]][int(mw==10)]
        for div,N in [(2,3),(8,6)]:
            p,ys=system_set(root,mw,div,N,[om])
            y=ys[om]
            b=y.b
            bare=Bare(b,om,N)
            if mw==5:
                alt=bc.curvature(b,div)
                assert np.max(abs(alt['Q']-integrated(b,mw)['Q']))<1e-11
            for x,j,r,k,d,q in [(0,0,1.,0.,146.,6.85),(1,2,1.07,1010.,101.7,7.45),(0,1,1.14,1999.,208.,5.75)]:
                w=q*p.frequency_scale
                k*=p.k_scale;d*=p.d_scale
                z=np.array([[p.mi*r,k*1e3,d*1e3]])
                nodal=sr.solve(bare,p,np.array([w]),z)[0,0,1-x,j]
                T=System(y,p,x,r,k,d,j)
                good,stats=bc.interval(T,w,0.)
                assert good
                if mw==5:
                    ref=bc.Sector(y,x,r,k,d,j)
                    for a in ['A0','A1','A2','R']:
                        assert norm(getattr(T,a)-getattr(ref,a))<1e-10
                B,err,drift=bc.complete(y,w)
                for ratio in [.25,1.]:
                    ks=p.k_scale*ratio;ds=p.d_scale
                    v=Point(y,p,B,w,j,x,r,ks,ds)
                    g=v.gain(np.array([[k/ks,d/ds]]))[0]
                    assert abs(nodal/g-1)<5e-5 and abs(g-stats[0])<=stats[-1]+1e-10*g
                    Z=rng.uniform([150,94,.03,.02],[1890,190,100.,12.],(40,4))
                    lo,mid=v.lower(Z)
                    md=np.max(abs(mid/v.gain(Z)-1))
                    dl=max(np.max(lo/v.gain(Z[:,:2]+[a,b]*Z[:,2:])-1)for a in [-1,1]for b in [-1,1])
                    assert dl<1e-10 and md<1e-10
                    rows.append([mw,div,N,q,r,x,j+1,ratio,nodal,g,stats[0],stats[-1],abs(nodal/g-1),max(0,abs(g-stats[0])-stats[-1])/g,err,drift,md,dl])
    bc.save(pd.DataFrame(rows,columns='MW subdivision N scaled_frequency ratio fraction mode scale nodal reference predicted bound nodal_error projection_violation residual symmetry centre corner_excess'.split()),dest/'controls.csv')
    print('Box controls',len(rows),'max nodal error',max(t[12] for t in rows),flush=True)

def speeds(mw):return [bc.speeds,sr.angles][int(mw==10)]

def settings(root,mw,x,r):
    if mw==5:
        v=read(root/'tables'/'root_peaks.csv')
        v=v[(v.family==1)&(v.fraction==x)&(v.ratio==r)&(v.output==1)].copy()
        w=read(root/'tables'/'band_decisions.csv')
        z=w[(w.ratio==r)&(w.fraction==x)]
        mark=z[z.method==z.best_witness.iloc[0]].iloc[0]
    else:
        v=pd.concat([read(root/'results'/'second'/(sr.tag(8,6,om)+'.csv'))for om in sr.angles],ignore_index=True)
        v=v[(v.ratio==r)&(v.path==2-x)&(v.stride==1)&(v.model==0)].copy()
        v=v.loc[v.groupby('id').worst.idxmax()].copy()
        v['k_kNm']=v.k/1000;v['d_kNsm']=v.d/1000;v['peak']=v.worst
        w=read(root/'tables'/'second_wide.csv')
        z=w[(w.ratio==r)&(w.path==2-x)&(w.method>0)]
        mark=z.loc[z.worst.idxmin()]
    assert len(v)==v.id.nunique()==64
    m=z[z.method==5].iloc[0]
    return v.sort_values('id'),np.array([mark.k_kNm,mark.d_kNsm]),np.array([m.k_kNm,m.d_kNsm])

def run_case(root,dest,mw,x,r,trial=False):
    t0=time.perf_counter()
    tm=speeds(mw)
    if trial:tm=tm[-1:]
    rot=np.array(tm)
    p,ys=system_set(root,mw,2 if trial else 8,3 if trial else 6,rot)
    v,warm,mom=settings(root,mw,x,r)
    band=[];vals=[];branches=[];cuts=[];catalogue=[];points={};calls={}
    def scan(k,d):
        key=(k,d)
        if key in calls:return calls[key]
        ref=len(calls)+1
        out=[];best=0.
        for om in rot:
            for j in range(3):
                y=ys[om]
                s=System(y,p,x,r,k,d,j)
                lo,hi,w,test,boxes=single_band(s,p,best)
                best=max(best,lo)
                vals.append([ref,k,d,om,j+1,lo,hi,w,test,len(boxes)])
                band.append(np.c_[np.broadcast_to([ref,om,j+1],(len(boxes),3)),boxes])
                out.append([lo,hi,w,om,j])
        out.sort(reverse=True)
        hi=max(row[1]for row in out)
        assert 0<=hi/best-1<5.01e-6
        calls[key]=(best,hi,out,ref)
        return calls[key]
    def confirm_catalogue():
        for a in v.itertuples():
            om=rot[np.argmin(abs(rot-a.Omega))]
            s=System(ys[om],p,x,r,a.k_kNm,a.d_kNsm,int(a.mode)-1)
            good,q=bc.interval(s,a.omega,0.)
            assert good
            catalogue.append([int(a.id),a.k_kNm,a.d_kNsm,a.peak,om,int(a.mode),a.omega,
                              q[0],q[-1],q[0]-q[-1],np.nan,0])
        best=np.inf;best_row=None
        for t in sorted(catalogue,key=lambda u:u[9]):
            if t[9]>=best:break
            low,top,_,index=scan(t[1],t[2])
            t[9]=max(t[9],low);t[10]=top;t[11]=index
            if top<best:best=top;best_row=t
        other=min(t[9]for t in catalogue if t!=best_row)
        return best_row,min(t[9]for t in catalogue),best,other
    def certify(maximum,seed,tol):

        ks=p.k_scale*maximum/2000;ds=p.d_scale;scale=np.array([ks,ds])
        witnesses=[];seen=set()
        def update(info,lim):
            lo,hi,items,index=info
            for l,u,w,om,j in items:
                if l<lim or (om,w,j) in seen:continue
                sy=ys[om]
                if (om,w)not in points:points[(om,w)]=bc.complete(sy,w)
                W,er,dr=points[(om,w)]
                anchor=Point(sy,p,W,w,j,x,r,ks,ds)
                seen.add((om,w,j));witnesses.append(anchor)
                test=anchor.gain(np.array([pos/scale]))[0]
                assert l-test<1e-8 and test-u<1e-8
                cuts.append([maximum,index,om,w,j+1,test,er,dr,l,u])
        xy=pos=np.array(seed)
        assert (xy>=np.array([0,80])*scale-1e-9).all() and (xy<=np.array([2000,210])*scale+1e-9).all()
        fresh=scan(*xy)
        low,high,_,ind=fresh
        update(fresh,.991*low)
        for eps in [tol,.00019,.00035,.00048]:
            if eps<tol:continue
            for outer in range(12):
                mark=high/(1+eps)
                covered,pt,t=eb.cover(witnesses,mark)
                if covered:
                    branches.append([maximum,eps,mark,len(witnesses),1,*t,np.nan,np.nan,np.nan])
                    assert high>=t[0] and abs(t[1]-260000)<1e-6
                    return [ind,*xy,t[0],high,100*(high/t[0]-1),len(witnesses),*t[1:]]
                pos=pt*scale
                new=scan(*pos)
                branches.append([maximum,eps,mark,len(witnesses),0,*t,*pos,new[1]])
                if new[1]<high:
                    xy=pos;high=new[1];ind=new[3]
                if new[0]<mark:continue
                count=len(witnesses)
                update(new,max(mark,.996*new[0]))
                if len(witnesses)==count:break
        raise RuntimeError(('Unresolved design box',mw,x,r,maximum,high))
    if trial:
        a0=v.sort_values('peak').iloc[0]
        lo,hi,_,ind=scan(a0.k_kNm,a0.d_kNsm)
        pick=[a0.id,a0.k_kNm,a0.d_kNsm,a0.peak];other=np.nan
    else:pick,lo,hi,other=confirm_catalogue()
    mo=scan(*mom)
    w=certify(2000,warm,.00012 if trial else .000065)
    if w[1]<=500*p.k_scale:


        short=w.copy();nested=1
    else:
        b=sr.beam(mw,2 if trial else 4)
        a=[Dynamic(b,om).make(2-x)for om in rot]
        f=sb.solver(a,p,7,401)
        step=minimize_scalar(lambda z:f(r,[500,z]),bounds=(80.,210.),method='bounded',options={'xatol':1e-6})
        assert step.success
        small=np.array([500*p.k_scale,step.x*p.d_scale])
        if scan(*small)[1]>hi:small=np.asarray(pick[1:3])
        short=certify(500,small,.00012 if trial else .000065)
        nested=0

    if hi<short[4]:short[0:3]=[scan(*pick[1:3])[3],*pick[1:3]];short[4]=hi
    if short[4]<w[4]:w[0:3]=short[0:3];w[4]=short[4]
    if mo[1]<w[4]:w[0:3]=[mo[3],*mom];w[4]=mo[1]
    short[3]=max(short[3],w[3])
    lo=max(lo,short[3])
    w[5]=100*(w[4]/w[3]-1);short[5]=100*(short[4]/short[3]-1)
    assert lo<=hi and w[5]>=0 and short[5]>=0
    def excess(a,b,c,d):

        return [max(0.,100*(a/d-1)),max(0.,100*(b/c-1))]
    gaps=excess(lo,hi,*short[3:5])+excess(*short[3:5],*w[3:5])+excess(lo,hi,*w[3:5])+excess(*mo[:2],*w[3:5])
    assert np.isfinite(gaps).all()
    summary=[[mw,x,r,*pick[:4],lo,hi,other,mo[3],*mom,*mo[:2],nested,*short,*w,*gaps,len(calls),len(points)]]
    stem=tag(mw,x,r)
    def store(tag0,values,fields):
        a=pd.DataFrame(values,columns=fields.split())
        bc.save(a,dest/(stem+'_'+tag0+'.csv'))
    sc='ref k d lower upper width_pct anchors base_area leaves depth boxes evals'.split()
    names='MW fraction ratio index k_lib d_lib library_interpolated lib_low lib_high nearest_alternative moment_ref moment_k moment_d moment_low moment_high nested '
    names+=' '.join(h+'_'+u for h in ['limited','wide']for u in sc)
    names+=' spacing_low spacing_high range_low range_high total_low total_high moment_loss_low moment_loss_high tested systems'
    store('decisions',summary,names)
    store('catalogue',catalogue,'id k d previous_peak Omega mode omega projected remainder lower upper ref')
    store('witness',cuts,'cap ref Omega omega mode observed residual reciprocity lower upper')
    store('rectangles',branches,'cap tolerance target anchors ok lower area leaves depth boxes tests k d trial_peak')
    store('response',vals,'ref k d Omega mode lower upper omega calls intervals')
    store('intervals',np.vstack(band),'ref Omega mode left right depth centre upper polynomial tail complement amplification margin centre_error')
    print(stem,'loss ranges',np.round(gaps,6),'tested',len(calls),'anchors',len(points),'time',round(time.perf_counter()-t0,2),flush=True)
def tag(mw,x,r):
    return 'cap_%d_%d_%03d'%(mw,x,round(r*100))

def block(home,item):
    mw,x,r=item
    root=Path(home)
    label='pilot' if mw==0 else tag(mw,x,r)
    log=root/'logs'/'limits'
    dest=log/'pilot' if mw==0 else root/'results'/'limits'
    for p in (dest,log):p.mkdir(exist_ok=True,parents=True)
    deps=[Path(__file__).resolve()]+[D/(n+'.py')for n in ['bandcover','enclose_beam','peak_grid','refine','second_box','second_rotor']]
    deps+=[root/'results'/'rotors.csv']
    if mw==5:deps+=[root/'tables'/(n+'.csv')for n in ['root_peaks','band_decisions']]
    else:
        deps.append(root/'tables'/'second_wide.csv')
        deps.extend([root/'results'/'second'/(sr.tag(8,6,om)+'.csv')for om in sr.angles])
    key=hashlib.sha256((wide.key(deps)+pd.__version__+str(item)).encode()).hexdigest()
    f=log/(label+'.json')
    if f.exists():
        meta=json.loads(f.read_text(encoding='utf8'))
        if meta['fingerprint']==key and all((dest/k).is_file() and wide.digest(dest/k)==h for k,h in meta['outputs'].items()):
            print('Verified boxes',label,flush=True);return
    start=time.perf_counter()
    utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    if mw==0:
        tests(root,dest)
        run_case(root,dest,10,1,1.07,True)
        label2=tag(10,1,1.07)
    else:
        run_case(root,dest,mw,x,r)
        label2=label
    names=[label2+'_'+suffix+'.csv' for suffix in ['decisions','catalogue','rectangles','witness','response','intervals']]
    if not mw:names+=['controls.csv']
    out={n:wide.digest(dest/n) for n in names}
    temp=f.with_suffix('.pending')
    temp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-start),indent=2)+'\n',encoding='utf8')
    os.replace(temp,f)
def cases():
    return [(mw,x,r)for x in (1,0)for mw in (10,5)for r in wide.conf['ratios']]
def main(home,trial=False):
    from concurrent.futures import ProcessPoolExecutor
    block(home,(0,0,0))
    if trial:return
    todo=cases()
    workers=max(1,min(3,int(os.getenv('BLADE_WORKERS','3'))))
    if workers==1 or all((Path(home)/'logs'/'limits'/(tag(*a)+'.json')).exists()for a in todo):
        for a in todo:block(home,a)
    else:
        with ProcessPoolExecutor(max_workers=workers)as pool:
            jobs=[pool.submit(block,home,a)for a in todo]
            for job in jobs:job.result()
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)

