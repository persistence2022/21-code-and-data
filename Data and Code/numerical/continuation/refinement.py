from run_path import *
from pathlib import Path
from collections import defaultdict
PILOT=(8,6,'fixed',760)
PLAN=[(n,H,mode,a)for n,H,mode in [(8,6,'fixed'),(12,8,'fixed'),(12,10,'fixed'),
             (16,10,'fixed'),(16,10,'refit')] for a in (760,770)]
def name(t):return 'n%d_H%d_%s_%04d'%(48*t[0],*t[1:])
def deps(home,w):
    z=inputs(home)
    z['module']=sha(Path(__file__))
    z['source_paths']={f.relative_to(w).as_posix():sha(f)
        for m in (760,770) for f in (w/'family_results/focus'/('n576_a%04d'%m)).glob('*.csv')}
    if not z['source_paths']:raise FileNotFoundError('Run the matched family first')
    return z

def calculate(home,w,spec):
    from branch import Family,profile
    from model import sr,records,basis,NS,shared_configuration,save,mm,params,ports_at,np
    from switches import Design,design_input,dump_analysis,periodic
    from factorized import factor,nodal,Factored
    from operator_check import iterative
    from functools import lru_cache
    n,H,mode,amp=spec
    d=w/'threshold_results'/name(spec)
    source=w/'family_results/focus'/('n576_a%04d'%amp)
    old=records(source/'geometry.csv')
    st0=records(source/'static.csv')
    b=basis(5,n)
    x=np.array([float(v['x_m'])for v in old if v['profile']=='0'])
    e=np.array([[float(v['e_m'])for v in old if int(v['profile'])==i]for i in (0,1)])
    if mode=='refit':
        fam=Family(home,n,True,b)
        geom,state=fam.assemble(amp/1000.)
        assert np.max(abs(x-geom.x))<1e-12
        change=np.max(abs(e-state.e))
    else:
        paths=[profile(b,NS(z=x),e[i],i,'frozen')for i in (0,1)]
        geom=NS(s=b,b=b.b,div=n,x=x,paths=paths,variant='frozen')
        change=max(abs(float(row['e_m'])-e[i,k])for i,p in enumerate(paths)for k,row in enumerate(p['points']))
        assert change==0.
    geom.name=name(spec)
    stat=[t['record']for t in geom.paths]
    save(d,'static',stat)
    save(d,'geometry',[r for p in geom.paths for r in p['points']])
    if mode=='fixed':
        for i,u in enumerate(stat):
            assert max(abs(u[k]/float(st0[i][k])-1.)for k in ('path_m','exact_aa','exact_ta'))<1e-11
    delta=lambda k:abs(stat[0][k]/stat[1][k]-1.)
    p=sr.params(home,5)
    shared_configuration(p)
    seeds,frozen,_=design_input(home,12)
    save(d,'starts',[dict(owner=i,k_kNm=u[0],d_kNsm=u[1])for i,u in seeds.items()])


    class Stable(Design):
        def __init__(self):
            self.p=p;self.geom=geom;self.small=False;self.sets=params(p,geom,'length')
            self.tol=8.e-8;self.cut_tol=1.e-6
            self.count=[];self.scans={};self.status=[];self.points={};self.load={};self.fchecks=[];self.bands=[]
            self.estimates={};self.winners={};self.records=[];self.target=[];self.moves=[]
            paths=geom.paths
            sp={om:factor(geom.s,om,paths[0]['base'])for om in mm.speeds}
            self.system=[{om:Factored(geom.b,om,6,H,route['base'],sp[om])for om in mm.speeds} for route in paths]
            save(d,'spectrum',[dict(Omega=om,**data[-1])for om,data in sp.items()])
    z=Stable()
    @lru_cache(maxsize=3)
    def node(om):return nodal(geom.b,om)
    if mode=='module':

        checks=[]
        for u in records(source/'transfer.csv'):
            j,i,om,f=[float(u[k])for k in ('sector','receiver','Omega','omega')]
            i,j=int(i),int(j)-1
            y=z.system[i][om]
            U,res,skew,it=iterative(y,f,8)
            a=ports_at(y,f,j,z.sets[i],U,float(u['k_kNm']),float(u['d_kNsm'])).gain
            r=next(v for v in records(source/'periodic.csv') if v['method']==u['method']and v['owner']==u['owner']
                     and v['receiver']==u['receiver']and v['frequency_checked']=='1'and v['accepted']=='1')
            rel=abs(a/float(r['point_um_N'])-1.)
            assert rel<2e-8 and max(res,skew)<1.e-10
            checks.append(dict(method=u['method'],owner=u['owner'],receiver=i,omega=f,Omega=om,sector=j+1,
                    direct_gain=float(r['point_um_N']),factored_gain=a,relative=rel,residual=res,symmetry=skew))
        save(d,'checks',checks)
        print('Replayed',len(checks),'controls',max(r['relative']for r in checks))
        return
    for i in (0,1,2):z.bound(i,seeds[i])
    for i in (0,1,2):
        for j in (0,1):z.register(0,i,j,z.winners[i])


    seed=records(source/'decision.csv')[0]
    for j in (0,1):z.register(1,2,j,(float(seed['k_kNm']),float(seed['d_kNsm'])))
    dump_analysis(z,d)
    rho,err=periodic(z,d,1,1,lambda i,om:node(om))
    save(d,'nodal',[dict(Omega=om,**node(om).stats)for om in mm.speeds])
    saved=[r for r in records(d/'transfer.csv')if r['method']=='1']
    a0,b0=[max(float(t[k])for t in saved)for k in ('loss_low_pct','loss_high_pct')]
    L,U=[100*(q-1.)for q in z.estimates[2]]
    if n==12 and H==8:
        assert max(L,float(seed['lower_pct']))<=min(U,float(seed['upper_pct']))
    assert b0>=L-1.e-10
    out=dict(n_el=48*n,H=H,geometry=mode,amplitude_m=amp/1000.,offset_change_m=change,
             rel_beta=delta('beta'),rel_A_FE=delta('Caa'),rel_R_FE=delta('Cta'),
             rel_A_integral=delta('exact_aa'),rel_R_integral=delta('exact_ta'),
             lower_pct=L,upper_pct=U,status='below'if U<=.1 else'above'if L>.1 else'open',
             k_kNm=z.winners[2][0],d_kNsm=z.winners[2][1],retained_low_pct=a0,retained_high_pct=b0,
             rho_max=rho,max_check=err,scans=len(z.scans))
    save(d,'result',[out])
    print('Final',out,flush=True)

def runchecks(home,w,workers):
    logs=w/'threshold_log';dest=w/'threshold_results'
    for v in (logs,dest):
        if not v.resolve().is_relative_to(w):raise ValueError(v)
        v.mkdir(exist_ok=True,parents=True)
    state=deps(home,w)
    sid=objid(state)
    (logs/('inputs_'+sid+'.json')).write_text(json.dumps(state,indent=1,sort_keys=True),'utf8')
    def compute(t):
        op=name(t)
        target=dest/op;preuve=logs/(op+'.json');log=logs/(op+'.log')
        key=objid([sid,t])
        if preuve.exists():
            saved=json.loads(preuve.read_text('utf8'))
            if key==saved.get('key')and saved['files']and saved['files']==files(target):
                print('Reused after checking',op,flush=True)
                return
        if files(target):raise ValueError('Archive incomplete output outside the work folder before rerunning '+op)
        start=stamp();u=time.perf_counter()
        print(start,'started',op,flush=True)
        with log.open('w',encoding='utf8')as f:
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),str(home),str(w),str(workers),*map(str,t)],
                           stdout=f,stderr=subprocess.STDOUT,check=True)
        proof=dict(key=key,files=files(target),start=start,finish=stamp(),elapsed=time.perf_counter()-u,log=sha(log),inputs=sid)
        tmp=preuve.with_suffix('.part')
        tmp.write_text(json.dumps(proof,sort_keys=True,indent=1),'utf8');tmp.replace(preuve)
        print(stamp(),'passed',op,flush=True)
    for a in (760,770):compute((12,8,'module',a))
    compute(PILOT)
    with ThreadPoolExecutor(max_workers=workers)as pool:
        list(pool.map(compute,[t for t in PLAN if t!=PILOT]))
    if deps(home,w)!=state:raise RuntimeError('Changed inputs')
    q=[rows(dest/name(t)/'result.csv')[0]for t in PLAN]
    with (dest/'sensitivity.csv').open('w',encoding='utf-8',newline='')as stream:
        wr=csv.DictWriter(stream,list(q[0]),lineterminator='\n');wr.writeheader();wr.writerows(q)
    print('Completed',len(q),'settings',flush=True)
if __name__=='__main__':
    home,w=map(lambda x:Path(x).resolve(),sys.argv[1:3])
    n=int(sys.argv[3])
    if n<=0 or sys.flags.optimize or w.is_relative_to(ROOT)or ROOT.is_relative_to(w):raise ValueError('Isolated directory and assertions required')
    tmp=w/'temporary';tmp.mkdir(exist_ok=True,parents=True)
    os.environ.update(TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
         OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONHASHSEED='215021',MPLCONFIGDIR=str(tmp/'mpl'),PYTHONUTF8='1')
    if len(sys.argv)>4:calculate(home,w,(int(sys.argv[4]),int(sys.argv[5]),sys.argv[6],int(sys.argv[7])))
    else:runchecks(home,w,n)
