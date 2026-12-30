from pathlib import Path
import sys
from balance_jobs import ROOT,inputs,stamp,sha,files,objid,ThreadPoolExecutor,subprocess,time,json,os
from balance_static import Family,geometry,restrictions,NS,top,records,np,save,updates,hessian,A
from balance_rotor import Rotor,reactions,shared_configuration,design_input,dump_analysis,periodic,tic


PILOT=(4,5,0,100)
PLAN=[(12,8,0,0),(12,8,0,100),(12,8,100,0),(12,8,0,500),(12,8,500,0),
      (16,10,100,100),(16,10,500,500)]
def name(v):
    return 'n%d_H%d_G%d_T%d'%(v[0]*48,*v[1:])
def source(root,spec):
    n,H,group,micro=spec
    if spec==PILOT:return root/'pilot'

    return root/('n576_H8_T%d'%(group or 100))
def endpoints(roots,spec):
    n,h,G,T=spec
    src=source(roots,spec)
    ref=records(src/'geometry.csv')
    x=np.array([float(v['x_m'])for v in ref if int(v['profile'])==0])
    if G:
        e=np.array([[float(t['e_m'])for t in ref if int(t['profile'])==i]for i in (0,1)])
    else:
        r=records(src/'newton.csv')[0]
        assert int(r['step_micro'])==0
        base=np.r_[np.full(7,float(r['height_m'])),.3]
        v=np.r_[0.,0.,[float(r['u%d'%i])for i in range(1,5)],0.,0.]
        e=base+np.array([A,-A])[:,None]*v
    return x,e

def state(home,dest,roots,spec):
    n,h,G,T=spec
    f=Family(home,n,False)
    x,e=endpoints(roots,spec)
    if top(f.x-x)>1.e-12:raise ArithmeticError('Station change')
    if not G:assert top(f.point(A).e-e)<1.e-12
    tags=restrictions(f,e)
    model=geometry(f,e)
    p,node,cal,tests=updates(home,geometry(f,e),T*1.e-6)
    shared_configuration(p)
    save(dest,'geometry',[v for z in model.paths for v in z['points']])
    save(dest,'length_checks',tests)
    save(dest,'reassembled',cal)
    N=p.kc*f.s.L*(T*1.e-6)
    assert max(abs(N-r['tension_N'])for r in cal)<1.e-9
    sides=[]
    for i,r in enumerate(cal):

        J=f.s.U.T@hessian(f.s.mesh,f.x,e[i])@f.s.U
        K=np.eye(len(J))+N*.5*(J+J.T)
        g=model.paths[i]['coord']
        u=np.linalg.solve(K,g)
        assert max(abs((g@u)/r['Caa']-1),abs((f.s.t@u)/r['Cta']-1))<1.e-10
        sides.append(NS(K=K))
    report=dict(n_el=48*n,H=h,shape_micro=G,micro=T,tension_N=N,min_stiffness=min(r['stiffness_min_ratio']for r in cal),
                **tags)
    for k in ('beta','Caa','Cta'):
        a,b=[v[k]for v in cal]
        assert min(a,b)>0
        report[k+'_relative']=abs(a/b-1.)
        report[k+'_touch']=abs(a-b)/(a+b)
    report['touch']=max(report[k+'_touch']for k in ('beta','Caa','Cta'))
    save(dest,'configuration',[report])
    return NS(match=NS(sides=sides),geom=model,parameters=p,alternative=node,report=report)

def evaluate(home,dest,roots,spec):
    n,H,G,T=spec
    t=tic()
    trial=state(home,dest,roots,spec)
    print('Configuration',trial.report,flush=True)
    seeds,base,_=design_input(home,12)
    engine=Rotor(trial,H,dest)
    save(dest,'starts',[dict(owner=i,k_kNm=v[0],d_kNsm=v[1])for i,v in seeds.items()])
    for k in range(3):engine.bound(k,seeds[k])
    for k in range(3):
        for i in range(2):engine.register(0,k,i,engine.winners[k])
    for i in range(2):engine.register(1,2,i,base[2])
    dump_analysis(engine,dest)
    loads=reactions(engine,dest)
    rho,err=periodic(engine,dest,1,1,trial.alternative)
    save(dest,'nodal',[dict(role=i,Omega=om,**trial.alternative(i,om).stats)
          for i in (0,1)for om in engine.system[i]])
    old=[r for r in records(dest/'transfer.csv') if int(r['method'])==1]
    joint=[r for r in loads if int(r['method'])==0 and int(r['owner'])==2]
    L,U=[100*(q-1)for q in engine.estimates[2]]
    C,D=[max(float(r['loss_'+key+'_pct']) for r in old)for key in ('low','high')]
    assert L<=D+1.e-10
    out=dict(**trial.report,low_pct=L,high_pct=U,
            status='excluded' if L>.1 else 'admitted' if U<=.1 else 'open',
            k_kNm=engine.winners[2][0],d_kNsm=engine.winners[2][1],retained_low_pct=C,retained_high_pct=D,
            rho_max=rho,point_relative=err,scans=len(engine.scans),
            max_joint_spring=max(v['spring_high_N_per_N']for v in joint),
            max_joint_stroke=max(v['stroke_high_um_per_N']for v in joint))
    save(dest,'result',[out])
    print('Joint and retained',L,U,C,D,tic()-t,flush=True)

def unit(home,dest,roots):
    mode=state(home,dest,roots,PILOT)


    data=records(roots/'pilot/observations.csv')
    cal=records(dest/'reassembled.csv')
    errors=[]
    for a,b in zip(data,cal,strict=True):
        for k in ['Caa','Cta','beta']:
            err=abs(float(a['pre_adjustment_'+k])/float(b[k])-1.)
            if err>1e-9:raise ArithmeticError((k,err))
            errors.append(dict(role=a['role'],quantity=k,relative_error=err))
    save(dest,'check',errors)
    print('Control pre-adjustment tests',len(errors),max(v['relative_error']for v in errors),flush=True)
def run(home,w,workers,limit=False):
    root=w/'balance_results';d=w/'tangent_results';logs=w/'tangent_log'
    for path in [d,logs,root]:
        if not path.resolve().is_relative_to(w):raise ValueError(path)
    for path in [d,logs]:path.mkdir(parents=True,exist_ok=True)
    s=inputs(home)
    sel=['balance_static.py','balance_rotor.py','balance_jobs.py','tangent_controls.py']
    s['jobs']={f:sha(ROOT/f)for f in sel}
    s['threads']={v:os.environ.get(v)for v in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS')}
    sid=objid(s)
    (logs/('inputs_'+sid+'.json')).write_text(json.dumps(s,indent=1,sort_keys=True),'utf8')
    def work(label):
        task=PILOT if label in ('pilot','unit')else next(e for e in PLAN if name(e)==label)
        dep=source(root,task)
        input_hashes=files(dep)
        original=json.loads((w/'balance_log'/(dep.name+'.json')).read_text('utf8'))
        if not input_hashes or input_hashes!=original['files']:raise ValueError('Changed matched input '+dep.name)
        key=objid([label,sid,input_hashes])
        dest=d/label;log=logs/(label+'.log');proof=logs/(label+'.json')
        if proof.exists()and log.exists():
            v=json.loads(proof.read_text('utf8'))
            if v['key']==key and v['files']and v['files']==files(dest)and v['log']==sha(log):
                print(stamp(),'Verified and resumed',label,flush=True)
                return
        if files(dest):raise ArithmeticError('Changed source or output at '+str(dest))
        t=time.perf_counter();start=stamp()
        print(start,'Running',label,flush=True)
        with log.open('w',encoding='utf8')as fp:
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'job',str(home),str(w),label],
                           stdout=fp,stderr=subprocess.STDOUT,check=True)
        proofdata=dict(start=start,finish=stamp(),key=key,inputs=sid,matched=dep.name,
           source=input_hashes,files=files(dest),log=sha(log),elapsed=time.perf_counter()-t)
        tmp=proof.with_suffix('.part')
        tmp.write_text(json.dumps(proofdata,indent=1,sort_keys=True),'utf8')
        tmp.replace(proof)
        print(stamp(),'Finished',label,round(proofdata['elapsed'],2),flush=True)
    work('unit');work('pilot')
    if limit:return
    with ThreadPoolExecutor(max_workers=min(3,max(1,workers)))as pool:
        list(pool.map(work,[name(t)for t in PLAN]))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Use Python with assertions')
    cmd,home,w,label=sys.argv[1:]
    home=Path(home).resolve();w=Path(w).resolve()
    if w.is_relative_to(ROOT)or ROOT.is_relative_to(w):raise ValueError(w)
    if cmd in ('run','test'):run(home,w,int(label),cmd=='test')
    elif cmd=='job':
        roots=w/'balance_results'
        dest=w/'tangent_results'/label
        if label=='unit':unit(home,dest,roots)
        elif label=='pilot':evaluate(home,dest,roots,PILOT)
        else:evaluate(home,dest,roots,next(t for t in PLAN if name(t)==label))
    else:raise ValueError(cmd)

