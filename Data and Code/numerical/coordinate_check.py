from pathlib import Path
import os,sys,time,json,argparse
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'resolution'))
from model import dyn,bc,basis,NS,records,save,np
from scipy.linalg import cholesky,solve_triangular,eigh
from numpy.linalg import norm
from functools import lru_cache
from itertools import product
tol=1.e-7
spec=[(384,6,'fixed'),(576,8,'fixed'),(576,10,'fixed'),(768,10,'fixed'),(768,10,'refit')]
cases=['n%d_H%d_%s_%04d'%(n,h,m,a) for n,h,m in spec for a in [760,770]]+['endpoint']
def require(q,s):
    if not q:raise ValueError(s)
def folder(work,case):
    return work/('family_results/a1200/original' if case=='endpoint'else 'threshold_results/'+case)
def select(work,case):
    parent=folder(work,case)
    g=[t for t in records(parent/'periodic.csv')if int(t['frequency_checked'])and int(t['accepted'])]
    require(len(g)==8,case)
    return g
def ident(r):
    return tuple(int(r[k])for k in ('method','owner','receiver'))
def spectrum(M,K,n):

    N=len(M)
    vals,U=eigh(M,K,subset_by_index=[N-n,N-1],driver='gvx')
    require(vals.min()>0.,'low subspace')
    residual=norm(M@U-(K@U)*vals)/norm(M@U)
    require(residual<1e-10,'subspace equation')
    return NS(L=cholesky(K,lower=True),vectors=U[:,::-1].copy(),mass=M,stiff=K,res=residual)
def enrich(spec,P,keep):

    U=spec.L.T@spec.vectors[:,:keep]
    A=solve_triangular(spec.L,P,lower=True)
    X=A-U@(U.T@A)
    w=norm(X,axis=0)
    require(min(w)>0.,'zero residual load')
    sv=np.linalg.svd(X/w,compute_uv=False)
    require(sv[-1]>1e-8*sv[0],'dependent port directions')
    Q=np.linalg.qr(np.column_stack((U,X/w)),mode='reduced')[0]
    V=solve_triangular(spec.L.T,Q,lower=False)
    K=V.T@(spec.stiff@V)
    T=V.T@P
    G=A.T@A
    rel=np.max(np.abs(T.T@np.linalg.solve(K,T)-G)/np.sqrt(np.outer(G.diagonal(),G.diagonal())))
    require(rel<1e-10 and norm(K-np.eye(keep+P.shape[1]))<1.e-10,'static projection')
    return V,T,rel
@lru_cache(maxsize=1)
def beam(div):
    return basis(5,div)
@lru_cache(maxsize=3)
def modes(div,om):
    cur=beam(div)
    s=cur.a
    return spectrum(s['M'],np.eye(len(s['M']))+om**2*s['S'],48)
def projection(load,div,om,keep,aug=True):
    cur=beam(div)
    s=cur.a
    b=cur.b
    sysm=modes(div,om)
    P=np.column_stack((s['T'][-2],s['T'].T@load,s['T'].T@b['H']))
    if aug:
        cols=[i for i in range(3)if 'TAH'[i] in (aug if isinstance(aug,str) else 'TAH')]
        V,_,err=enrich(sysm,P[:,cols],keep)
        T=V.T@P
    else:
        V=sysm.vectors[:,:keep]
        T=V.T@P
        err=None
    def proj(mat):
        q=V.T@(mat@V)
        return (q+q.T)*.5
    M=proj(s['M'])
    K=proj(sysm.stiff)
    G=proj(s['G'])
    return dict(M=M,K=K,C=b['alpha']*M,G=G,tip=T[:,0],a=T[:,1],H=T[:,2]),err,sysm.res
def calculate(Y,om,dev,k,d,w,j,n):
    model=dyn.system(Y,om,dev,k,d)
    return float(model.harmonic(w,[0,1,-1][j-1],n))
def transform(Y,W):
    return {name:(W.T@v@W if v.ndim==2 else W.T@v)for name,v in Y.items()}
def module(work):

    rng=np.random.default_rng(215021)
    R=rng.normal(size=(15,15));K=R.T@R+np.eye(15);M=np.diag(np.linspace(.1,1,15))
    P=rng.normal(size=(15,3))
    system=spectrum(M,K,8)
    V,T,rel=enrich(system,P,5)
    direct=P.T@np.linalg.solve(K,P)
    require(norm(T.T@T-direct)<1e-11*norm(direct),'direct compliance')
    path=folder(work,cases[0])
    load,div=dyn.torque(path,0)
    Y,err,res=projection(load,div,.75,12)
    for keep in (12,24,48):
        Y0,_,_=projection(load,div,.75,keep,False)
        low=modes(div,.75).vectors[:,:keep]
        P0=beam(div).a['T'][-2]
        LHS=Y0['K']-6.6**2*Y0['M']+6.6j*Y0['C']
        out=Y0['tip']@np.linalg.solve(LHS,Y0['tip'])
        gram=np.diag(low.T@(beam(div).a['M']@low))
        alt=np.sum((low.T@P0)**2/(1+(-6.6**2+6.6j*beam(div).b['alpha'])*gram))
        require(abs(out/alt-1)<1e-10,'bare modal sum')
    W=np.linalg.qr(rng.normal(size=Y['K'].shape))[0]*np.linspace(.7,1.3,len(Y['K']))
    dev=records(path/'device.csv')[0]
    defects=[]
    for j in [1,2,3]:
        calc=lambda m:calculate(m,.75,dev,530.,116.,6.528,j,3)
        defects.append(abs(calc(Y)/calc(transform(Y,W))-1))
    require(max(defects)<1.e-10,'multiblade basis invariance')


    for tag in ('T','A','H','TA','TH','AH','TAH'):
        Y1,e1,_=projection(load,div,.75,24,tag)
        require(e1<1e-10 and len(Y1['M'])==24+len(tag),tag)
    print('Static check',rel,'load',err,'eigenproblem',res,'basis check',defects,flush=True)
    return dict(static_synthetic=rel,static_route=err,reciprocal=res,transformation=max(defects))
def compute(work,case):
    r=folder(work,case)
    dev=records(r/'device.csv')
    pts=select(work,case)
    load=[dyn.torque(r,i)for i in range(2)]
    out=[];projs={}
    for row in pts:
        i=int(row['receiver']); j=int(row['sector'])
        om,w,k,d,target,old=[float(row[key])for key in ['Omega','omega','k_kNm','d_kNsm','point_um_N','mbc_um_N']]
        values={};errs=[];defects=[]
        for keep,depth,aug in [(12,3,1),(24,3,1),(24,5,1),(48,5,1),(48,3,1),(12,3,0),(24,3,0),(48,3,0)]:
            key=(om,i,keep,aug)
            if key not in projs:projs[key]=projection(*load[i],om,keep,aug)
            Y,err,res=projs[key]
            values[keep,depth,aug]=calculate(Y,om,dev[i],k,d,w,j,depth)
            if aug:errs.append(err)
            defects.append(res)
        x,y,z,v,x48,b12,b24,b48=values.values()
        split={}
        for ident,keep,aug in [('T',24,'T'),('A',24,'A'),('H',24,'H'),('TA',24,'TA'),('TH',24,'TH'),('AH',24,'AH'),
                                ('B25',25,0),('B26',26,0),('B27',27,0)]:
            key=(om,i,keep,aug)
            if key not in projs:projs[key]=projection(*load[i],om,keep,aug)
            Y,err,res=projs[key]
            if aug:errs.append(err)
            defects.append(res)
            val=calculate(Y,om,dev[i],k,d,w,j,3)
            split['gain_'+ident]=val
            split['err_'+ident]=abs(val/target-1.)
        out.append(dict(case=case,method=row['method'],owner=row['owner'],receiver=i,sector=j,Omega=om,omega=w,
                    k_kNm=k,d_kNsm=d,reference_um_N=target,old_um_N=old,old_direction_count=row['retained'],
                    M12_L3=x,M24_L3=y,M24_L5=z,M48_L5=v,M48_L3=x48,B12=b12,B24=b24,B48=b48,
                    enriched_48=abs(x48/target-1.),plain_12=abs(b12/target-1.),plain_24=abs(b24/target-1.),plain_48=abs(b48/target-1.),
                    previous_relative=abs(old/target-1.),relative_12=abs(x/target-1.),
                    relative_24=abs(y/target-1.),relative_48=abs(v/target-1.),
                    layer_change=abs(y/z-1.),order_change=abs(z/v-1.),
                    static_defect=max(errs),subspace_defect=max(defects),**split))
    print(case,*[max(r[k]for r in out) for k in ('previous_relative','relative_12','relative_24','relative_48','layer_change','order_change')],flush=True)
    return out
def audit(work,root,items):
    raw=records(root/'points.csv')
    require(len(raw)==8*len(items),'point count')
    allrows=[]
    for case in items:
        src={ident(v):v for v in select(work,case)}
        rows=[q for q in raw if q['case']==case]
        require(len(src)==8 and set(ident(r)for r in rows)==set(src),'coverage')
        def eq(x,y):
            require(np.isclose(float(x),float(y),rtol=2e-13,atol=1e-15),(case,x,y))
        for r in rows:
            s=src[ident(r)]
            for key in ['sector','Omega','omega','k_kNm','d_kNsm']:eq(r[key],s[key])
            eq(r['reference_um_N'],s['point_um_N']);eq(r['old_um_N'],s['mbc_um_N'])
            eq(r['old_direction_count'],s['retained'])
            for key,j,k in [('previous_relative','old_um_N','reference_um_N'),('relative_12','M12_L3','reference_um_N'),
                            ('enriched_48','M48_L3','reference_um_N'),('plain_12','B12','reference_um_N'),
                            ('plain_24','B24','reference_um_N'),('plain_48','B48','reference_um_N'),
                            ('relative_24','M24_L3','reference_um_N'),('relative_48','M48_L5','reference_um_N'),
                            ('layer_change','M24_L3','M24_L5'),('order_change','M24_L5','M48_L5')]:
                eq(r[key],abs(float(r[j])/float(r[k])-1.))
            for tag in ['T','A','H','TA','TH','AH','B25','B26','B27']:
                eq(r['err_'+tag],abs(float(r['gain_'+tag])/float(r['reference_um_N'])-1.))
        metrics=['plain_12','plain_24','plain_48','enriched_48','previous_relative','relative_12','relative_24','relative_48','layer_change','order_change','static_defect','subspace_defect']
        metrics+=['err_'+tag for tag in ['T','A','H','TA','TH','AH','B25','B26','B27']]
        hi={k:max(float(t[k])for t in rows)for k in metrics}
        passes=int(max(hi[k]for k in ['relative_48','order_change','layer_change'])<tol)
        allrows.append(dict(case=case,points=len(rows),**hi,within_target=passes))
    print('Point test',sum(r['within_target']for r in allrows),'of',len(items),'groups below',tol)
    return allrows
def check(work,compare=None):
    store=work/'coordinate_results'
    u=records(store/'module.csv')[0]
    require(max(float(x)for x in u.values())<1.e-10,'unit')
    for dest,keys in [(store/'pilot',cases[:1]),(store,cases)]:
        sums=audit(work,dest,keys)
        ref=records(dest/'summary.csv')
        require([{k:str(v)for k,v in row.items()}for row in sums]==ref,'summary')
        require(all(row['within_target']for row in sums),'Inspect the pointwise flags')
        if compare:
            p=compare/dest.relative_to(work)
            for a,b in zip(records(dest/'points.csv'),records(p/'points.csv'),strict=True):
                require(a['case']==b['case'] and ident(a)==ident(b),'case mismatch')
                for k in a:
                    if k!='case':require(np.isclose(float(a[k]),float(b[k]),rtol=2.e-9,atol=1.e-10),(k,a[k],b[k]))
    print('Module, eight pilot records and 88 full records checked against their exact geometries and settings.')
def run(work):
    d=work/'coordinate_results'
    save(d,'module',[module(work)])
    for dest,keys in [(d/'pilot',cases[:1]),(d,cases)]:
        rows=[]
        for case in keys:rows.extend(compute(work,case))
        save(dest,'points',rows);save(dest,'summary',audit(work,dest,keys))
    check(work)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('task',choices=['module','pilot','run','audit'])
    ap.add_argument('work',type=Path)
    ap.add_argument('--compare',type=Path)
    args=ap.parse_args()
    if args.task=='module':module(args.work)
    if args.task=='pilot':
        dest=args.work/'coordinate_results'/'pilot'
        save(dest,'points',compute(args.work,cases[0]))
        save(dest,'summary',audit(args.work,dest,cases[:1]))
    if args.task=='run':run(args.work)
    if args.task=='audit':check(args.work,args.compare)

