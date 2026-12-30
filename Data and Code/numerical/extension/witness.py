from pathlib import Path
import sys,os,datetime,hashlib,json,time,copy
import numpy as np
import pandas as pd
import compatibility as ct
from compatibility import D,wide,sr,limits,bc
def active_sets(root,mw,kind,r):
    tag=ct.tag(mw,kind,r)

    u=pd.read_csv(root/'results'/'compatibility'/(tag+'_decisions.csv'),usecols=['MW','kind','ratio','model','k_kNm','d_kNsm'],dtype=str).astype(float)
    assert len(u)==12
    s=bc.read(root/'results'/'screen'/(tag+'_bounds.csv'))
    s=s[s.expansion==9]
    v=s.loc[s.groupby('model').lo.idxmax(),['model','lo','lower_freq','Omega','sector']].merge(s.groupby('model').hi.max().reset_index(),on='model')
    a=u.merge(v,on='model',validate='one_to_one').sort_values('model')
    assert len(a)==12 and np.isfinite(a.hi).all()
    a=a.drop_duplicates(['k_kNm','d_kNsm']).reset_index(drop=True)
    a['uid']=1+a.index
    a['incumbent']=0;a.loc[a.hi.idxmin(),'incumbent']=1
    return a
def band(ys,p,x,r,k,d,tol,save):
    lo=hi=0.;cost=0
    for om,y in ys.items():
        for j in range(3):
            f=limits.System(y,p,x,r,k,d,j)
            l,h,w,n,B=limits.single_band(f,p,lo,tol=tol)
            assert (B[1:,0]==B[:-1,1]).all()
            save.append([om,j+1,l,h,w,n,len(B),B[0,0],B[-1,1]])
            cost+=n;lo=max(lo,l);hi=max(hi,h)
    assert 0<=hi/lo-1<=tol+1e-11
    return lo,hi,cost
def single_group(root,dest,mw,kind,pilot=False):
    p=sr.params(root,mw);div=4 if pilot else 8
    b,a,x,arm=ct.route_info(mw,kind,div)
    speeds=limits.speeds(mw)
    beam={om:bc.Energy(b,om,4,6,a)for om in speeds}
    zero={}
    for om,y in beam.items():


        q=copy.copy(y)
        q.N=2;q.L=5;q.orders=np.arange(-2,3)
        q.eg=0.;q.g=0.;q.Eg=np.zeros_like(y.Eg)
        q.gravity=np.zeros_like(y.gravity);q.full_G=np.zeros_like(y.full_G)
        zero[om]=q
    spatial=[ct.Ports(b,a,om,x) for om in speeds]
    for f in spatial:f.model=11
    w=np.linspace(p.band_low,p.band_high,401)
    made=[]
    for r in ([1.07] if pilot or kind>=2 else wide.conf['ratios']):
        t0=time.perf_counter()
        choices=active_sets(root,mw,kind,r)
        if pilot:
            choices=choices[(choices.incumbent==1)|choices.model.isin([1,2,3])]

        out=[];checks=[];ub=None
        for row in choices.sort_values(['incumbent','uid'],ascending=[False,True]).itertuples():
            k,d=row.k_kNm,row.d_kNsm
            one=limits.System(beam[row.Omega],p,x,r,k,d,int(row.sector)-1)
            ok,t=bc.interval(one,row.lower_freq,0.)
            lower=max(0,t[0]-t[-1])if ok else 0.
            if row.incumbent:
                assert ub is None
                remove=False
            else:remove=lower>ub*(1+1e-8)
            log=[]
            if remove:l1=h1=np.nan;n1=0
            else:
                l1,h1,n1=band(beam,p,x,r,k,d,4e-6,log)
                if row.incumbent:ub=h1
                assert lower<=h1*(1+1e-9)
                checks.extend([[row.uid,1,*q] for q in log])
            out.append([row.uid,row.model,k,d,row.incumbent,row.Omega,row.sector,row.lower_freq,
                        int(ok),lower,ub,int(remove),l1,h1,n1])
        assert ub is not None


        z=choices[['k_kNm','d_kNsm']].to_numpy()
        inputs=np.column_stack([np.full(len(z),r*p.mi),z*1e3])
        peak=np.array([sr.free(f,p,w,inputs,5).max(axis=(0,2))for f in spatial]).max(axis=0)
        gmap=dict(zip(choices.uid,peak))
        for a0 in out:
            uid,model,k,d=a0[:4]
            log=[]
            s,t,n=band(zero,p,x,r,k,d,4.e-6,log)
            checks.extend([[uid,0,*q]for q in log])
            assert gmap[uid]<=t*(1+1.e-8)
            a0.extend([gmap[uid],s,t,n])
        def save(name,rows,cols):
            v=pd.DataFrame(rows,columns=cols.split())
            v.insert(0,'ratio',r);v.insert(0,'kind',kind);v.insert(0,'MW',mw)
            tag=ct.tag(mw,kind,r)+'_'+name+'.csv'
            bc.save(v,dest/tag);made.append(tag)
        save('actions',out,'uid model k_kNm d_kNsm chosen Omega mode omega ok lower incumbent_upper excluded kept_lower kept_upper calls fine_grid off_lo off_hi off_calls')
        save('bands',checks,'uid gravity Omega mode lower upper omega calls leaves left right')
        print('Witness',mw,kind,r,'exclude',sum(q[11] for q in out),'of',len(out),'seconds',round(time.perf_counter()-t0,2),flush=True)
    return made

def block(pair):
    root,task=pair
    log=root/'logs'/'witness';pilot=not task
    dest=log/'pilot'if pilot else root/'results'/'witness'
    for s in (log,dest):s.mkdir(parents=True,exist_ok=True)
    deps=[D/n for n in ['witness.py','screen.py','compatibility.py','second_rotor.py','routes.py','limits.py','bandcover.py']]
    deps.append(root/'results'/'rotors.csv')
    cases=[(5,0),(10,1)] if pilot else [task]
    for mw,kind,r in ct.cases():
        if (mw,kind)in cases:
            token=ct.tag(mw,kind,r)
            deps.append(root/'results'/'screen'/(token+'_bounds.csv'))
            deps.append(root/'results'/'compatibility'/(token+'_decisions.csv'))
    key=hashlib.sha256((wide.key(deps)+pd.__version__+str(task)).encode()).hexdigest()
    f=log/(('target_pilot'if pilot else 'target_%02d_%d'%task)+'.json')
    if f.exists():
        z=json.loads(f.read_text('utf8'))
        if z['fingerprint']==key and all((dest/n).is_file()and wide.digest(dest/n)==v for n,v in z['outputs'].items()):return
    t=time.perf_counter();utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    files=[]
    for mw,kind in cases:files.extend(single_group(root,dest,mw,kind,pilot))
    out={n:wide.digest(dest/n)for n in files}
    tmp=f.with_suffix('.pending')
    tmp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-t),indent=2)+'\n',encoding='utf-8')
    os.replace(tmp,f)
def main(home,pilot=False):
    from concurrent.futures import ProcessPoolExecutor
    root=Path(home).resolve();block((root,()))
    if pilot:return
    jobs=[(root,t)for t in [(5,0),(5,1),(10,0),(10,1),(5,2),(5,3)]]
    n=max(1,min(4,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or (not os.getenv('BLADE_FORCE_POOL') and all((root/'logs'/'witness'/('target_%02d_%d.json'%q)).exists()for _,q in jobs)):
        for t in jobs:block(t)
    else:
        with ProcessPoolExecutor(max_workers=n)as pool:list(pool.map(block,jobs))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot'in sys.argv)

