from pathlib import Path
import sys,os,argparse,subprocess,csv,hashlib,json,datetime,collections,math,time

ROOT=Path(__file__).resolve().parent
TESTS=['verify_archive.py','matching/inspect_results.py','matching/readout.py',
       'guides/verify.py','acquisition/verify.py','distinction/verify.py','fixed_anchors/verify.py']
RECONCILE=['shared_settings','selected_bounds','locations','contacts','stability']
def sha(f):
    with f.open('rb')as s:return hashlib.file_digest(s,'sha256').hexdigest()
def records(f):
    with f.open(encoding='utf-8-sig',newline='') as s:return list(csv.DictReader(s))
def require(ok,key):
    if not ok:raise ValueError(key)
def clock():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def post_checks(base,post):
    folder=post/'periodic'/'full'
    if base!=ROOT:
        check=json.loads((folder/'checkpoint.json').read_text('utf8'))
        def verify(directory,d):
            for name,want in d.items():
                f=(directory/name).resolve()
                require(f.is_relative_to(directory.resolve())and f.is_file()and sha(f)==want,name)
        verify(folder,check['files'])
        verify(base,check['runs'])
        verify(ROOT,check['code_and_inputs'])
    protocol=json.loads((ROOT/'verification'/'dynamic_checks.json').read_text('utf8'))
    keys=sorted(f.parent.relative_to(base).as_posix()for group in protocol['groups']for f in (base/group).rglob('transfer.csv') if 'pilot'not in f.relative_to(base).parts)
    require(len(keys)==51,'Transfer table count')
    expected={}
    for key in keys:
        for t in records(base/key/'transfer.csv'):
            for speed in protocol['speeds']:
                expected[(key,int(t['method']),int(t['owner']),int(t['receiver']),speed)]=t
    def signature(q):return (q['branch'],int(q['method']),int(q['owner']),int(q['receiver']),float(q['Omega']))
    rows=records(folder/'checks.csv')
    history=records(folder/'convergence.csv')
    terminal=[t for t in history if t['last']=='1']
    require(rows==terminal and len(history)==5715,'Convergence record mismatch')
    require(len(rows)==len(expected)==2574 and sum(int(r['controlling'])for r in rows)==858,'Periodic check count')
    for q in rows:
        k=signature(q); t=expected.pop(k)
        require(all(float(q[u])==float(t[u])for u in ['k_kNm','d_kNsm']),k)
        rho,m,s=map(float,(q['rho'],q['mode_change'],q['step_change']))
        require(0<=m<=protocol['mode_limit'] and 0<=s<=protocol['step_limit']and 0<rho<1-m-s,k)
        require(q['within_diagnostics']=='1' and float(q['static_error'])<1.e-8,k)
        require((q['controlling']=='1')==(float(t['Omega'])==k[-1]),k)
        if q['controlling']=='1':
            require(float(t['omega'])==float(q['omega']) and int(t['sector'])==int(q['sector']),k)
            ref=float(t['gain_low'])
            e=abs(float(q['mbc_um_N'])/ref-1.)
            require(e<=protocol['relative_gain_limit'] and math.isclose(e,float(q['rel_gain_change']),abs_tol=1e-14),k)
    require(not expected,'Dropped settings')
    a=post/'tables'
    selected=records(a/'selected_bounds.csv');settings=records(a/'shared_settings.csv')
    require(set(v['branch'] for v in settings)==set(keys)and len(settings)==51,'Missing branch')
    require(len(selected)==46 and len(set(v['selected']for v in selected))==46,'Repeated selected result')
    for r in settings:
        p=next(q for q in records(base/r['branch']/'optimum.csv')if q['owner']=='2')
        for a0,b0 in [('lower','shared_ratio_lo'),('upper','shared_ratio_hi'),('k_kNm','k_shared_kNm'),('d_kNsm','d_shared_kNsm')]:
            require(p[a0]==r[b0],r['branch'])
        require(0<=float(r['loss_lower_pct'])<=100*(float(p['lower'])-1)+1.e-12 and
               float(r['loss_upper_pct'])>=100*(float(p['upper'])-1)-1.e-12,'Rounded limits')
    for r in selected:
        o=next(v for v in settings if v['branch']==r['selected'])
        require(r['status']==o['status'] and r['shared_low_pct']==o['loss_lower_pct']and r['shared_high_pct']==o['loss_upper_pct'],r['selected'])
    require(collections.Counter(t['status']for t in selected)=={'above':25,'below':21},'Decision totals')
    require(len(records(a/'locations.csv'))==3 and len(records(a/'contacts.csv'))==12,'Measurement totals')
    require(int(records(a/'stability.csv')[-1]['unique_full_records'])==2232,'Duplicate grouping')
    print('Post-analysis verified. 51 transfer tables, 46 selected bounds, 2574 periodic checks.',flush=True)
def invoke(file,params,log=None):
    args=[sys.executable,'-B',str(ROOT/file),*map(str,params)]
    print('Run',file,*params,flush=True)
    if log is None:
        subprocess.run(args,check=True)
        return
    log.parent.mkdir(parents=True,exist_ok=True)
    with log.open('w',encoding='utf8')as fp:
        print('Start UTC',clock(),file,*params,file=fp,flush=True)
        result=subprocess.run(args,stdout=fp,stderr=subprocess.STDOUT)
        print('Exit',result.returncode,'UTC',clock(),file=fp)
    if result.returncode:
        raise RuntimeError('See '+str(log))
def main():
    if sys.flags.optimize:raise RuntimeError('Keep assertions enabled')
    p=argparse.ArgumentParser(description='One entry for audit, reconstruction, supplementary checks and comparison.')
    p.add_argument('--task',choices=['audit','rebuild','post','anchors','margins','static','compare','evidence','review-figures','method','transition','family','arrange','windows','threshold','coordinates','moments','tables','geometry','continuum','shooting','balance','peak','scale','setpoints','commands','implementation','refine','channels','error','radius','mesh','reserve','border','coupling','cross-grid'],default='audit')
    p.add_argument('--work',type=Path,help='Root containing run, temporary and postanalysis')
    p.add_argument('--matlab',default=os.environ.get('MATLAB_EXE','matlab'))
    p.add_argument('--office-python',default=os.environ.get('OFFICE_PYTHON',''))
    p.add_argument('--workers',type=int,default=4)
    a=p.parse_args()
    require(a.workers>=1,'Invalid worker count')
    os.environ.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
                      OMP_NUM_THREADS='1',BLADE_WORKERS=str(a.workers),PYTHONHASHSEED='215021')
    if a.task=='audit':
        for file in TESTS:invoke(file,[])
        post_checks(ROOT,ROOT/'postanalysis')
        invoke('decision_margin.py',['--mode','audit'])
        invoke('static_integral.py',['--mode','audit'])
        invoke('review_checks.py',['--archive',ROOT/'resolution_results'])
        invoke('review_checks.py',['--archive',ROOT/'transition','--channels'])
        invoke('family_checks.py',['--archive',ROOT/'family_results'])
        invoke('decision_window.py',['audit',ROOT,ROOT])
        invoke('threshold_checks.py',['--home',ROOT])
        invoke('coordinate_check.py',['audit',ROOT])
        invoke('coordinate_moment.py',['audit',ROOT])
        invoke('independent_geometry.py',['audit'])
        invoke('continuum_check.py',['audit'])
        invoke('moment_order.py',['audit'])
        invoke('balance_checks.py',[])
        invoke('tangent_audit.py',['audit'])
        invoke('peak_audit.py',['audit'])
        invoke('scale_audit.py',['audit'])
        invoke('setpoint_check.py',['audit'])
        invoke('setting_limits.py',['audit'])
        invoke('reference_refine.py',['audit'])
        invoke('implementation_channels.py',['audit'])
        invoke('error_box.py',['audit'])
        invoke('radius_check.py',['audit'])
        invoke('mesh_check.py',['audit'])
        invoke('reserve_check.py',['audit'])
        invoke('border_check.py',['audit'])
        invoke('coupling_check.py',['audit'])
        invoke('cross_decision.py',['audit'])
        invoke('reference_checks.py',[])
        invoke('plots/paper_tables.py',['--archive'])
        return
    if a.work is None:p.error('Provide --work outside this archive')
    w=a.work.resolve()
    require(not w.is_relative_to(ROOT)and not ROOT.is_relative_to(w),'Use a separate workspace')
    run=w/'run';tmp=w/'temporary';post=w/'postanalysis'
    for f in [run,tmp,post,w/'workflow_logs']:
        require(f.resolve().is_relative_to(w),str(f))
    if a.task=='compare':
        for file in TESTS:invoke(file,['--compare',run])
        post_checks(ROOT,ROOT/'postanalysis')
        post_checks(run,post)
        for path in ['periodic/full/checks.csv','periodic/full/convergence.csv',*('tables/'+s+'.csv'for s in RECONCILE)]:
            require(sha(ROOT/'postanalysis'/path)==sha(post/path),path)
        invoke('decision_margin.py',['--mode','compare','--run',run,'--post',post,'--out',w/'decision_checks'])
        invoke('static_integral.py',['--mode','compare','--run',run,'--out',w/'static_check'])
        invoke('review_checks.py',['--archive',ROOT/'resolution_results','--compare',w/'resolution_results'])
        invoke('review_checks.py',['--archive',ROOT/'transition','--compare',w/'transition','--channels'])
        invoke('family_checks.py',['--archive',ROOT/'family_results','--compare',w/'family_results'])
        invoke('decision_window.py',['audit',ROOT,ROOT])
        invoke('decision_window.py',['audit',run,w])
        for entry in ['windows.csv','pilot.csv']:
            require(sha(w/'decision_windows'/entry)==sha(ROOT/'decision_windows'/entry),entry)
        invoke('threshold_checks.py',['--home',ROOT,'--compare',w])
        invoke('coordinate_check.py',['audit',ROOT,'--compare',w])
        invoke('coordinate_check.py',['audit',w])
        invoke('coordinate_moment.py',['audit',ROOT,'--compare',w])
        invoke('coordinate_moment.py',['audit',w])
        invoke('plots/paper_tables.py',['--archive'])
        invoke('plots/paper_tables.py',['--work',w,'--check-only'])
        invoke('independent_geometry.py',['audit','--home',run,'--resolution',w/'resolution_results','--out',w/'closure_checks'])
        invoke('reference_checks.py',['--work',w,'--compare'])
        invoke('balance_checks.py',[ROOT,w])
        invoke('tangent_audit.py',['compare',w])
        invoke('peak_audit.py',['compare',w])
        invoke('scale_audit.py',['compare',w])
        invoke('setpoint_check.py',['compare',w])
        invoke('setting_limits.py',['compare',w])
        invoke('reference_refine.py',['compare',w])
        invoke('implementation_channels.py',['compare',w])
        invoke('error_box.py',['compare',w])
        invoke('radius_check.py',['compare',w])
        invoke('mesh_check.py',['compare',w])
        invoke('reserve_check.py',['compare',w])
        invoke('border_check.py',['compare',w])
        invoke('coupling_check.py',['compare',w])
        invoke('cross_decision.py',['compare',w])
        for folder in ['closure_pilot','closure_checks']:
            files={p.name for p in (ROOT/folder).glob('*.csv')}
            require(len(files)==8 and files=={p.name for p in (w/folder).glob('*.csv')},folder)
            for file in files:require(sha(ROOT/folder/file)==sha(w/folder/file),file)
        print('All seven periodic and summary files, three sensitivity files and five integral checks match.')
        return
    tmp.mkdir(parents=True,exist_ok=True)
    os.environ.update(TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp),MPLCONFIGDIR=str(tmp/'mpl'))
    os.environ['P21_OPEN_OPERATORS']=str(tmp/'open_operators')
    log=w/'workflow_logs'/datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%d_%H%M%S_%f')
    def evidence(base,after):
        invoke('resolution/run.py',[base,after,w,a.workers],log/'evidence.log')
        invoke('review_checks.py',['--archive',w/'resolution_results'],log/'review_checks.log')
    def geometry(base,reference):
        for mode in ('test','pilot','run','audit'):
            out=w/('closure_pilot' if mode=='pilot' else 'closure_checks')
            invoke('independent_geometry.py',[mode,'--home',base,'--resolution',reference,'--out',out],
                   log/('geometric_'+mode+'.log'))
    if a.task=='geometry':
        use=(run/'anchor_results/locked/refined/geometry.csv').is_file() and (w/'resolution_results/geometry/closure.csv').is_file()
        geometry(run if use else ROOT,w/'resolution_results' if use else ROOT/'resolution_results')
        return
    def transition(base):
        invoke('channel_review.py',[base,w/'transition'/'pilot',1,'--small'],log/'transition_pilot.log')
        invoke('channel_review.py',[base,w/'transition'/'full',a.workers],log/'transition_full.log')
        invoke('review_checks.py',['--archive',w/'transition','--channels'],log/'transition_checks.log')
    def family(home):
        f=w/'family_results'
        for p in [f,w/'family_log']:
            require(p.resolve().is_relative_to(w),str(p))
        invoke('continuation/run_path.py',[home,w,a.workers],log/'family.log')
        invoke('continuation/include.py',[home,f/'inclusion_pilot',8,128,'0.0008','--test'],log/'inclusion_pilot.log')
        invoke('continuation/include.py',[home,f/'inclusion',12,128,'0.0008'],log/'inclusion.log')
        invoke('continuation/integer_replay.py',[f/'inclusion',f/'replay'],log/'integer_replay.log')
        invoke('continuation/refine_path.py',[home,w,a.workers],log/'focus.log')
        invoke('family_checks.py',['--archive',f],log/'family_checks.log')
    def continuum():
        for script in ('continuum_check','moment_order'):
            for action in ('unit','pilot','run','audit'):
                invoke(script+'.py',[action,'--work',w],log/(script+'_'+action+'.log'))
    def shooting():
        log.mkdir(parents=True,exist_ok=True)
        expr=("addpath(getenv('BEAM_SOURCE'));"
              "beam_shooting(getenv('BEAM_OUTPUT'),'unit');"
              "beam_shooting(getenv('BEAM_OUTPUT'),'pilot');"
              "beam_shooting(getenv('BEAM_OUTPUT'),'run');")
        flags=getattr(subprocess,'CREATE_NO_WINDOW',0)
        with (log/'shooting.log').open('w',encoding='utf8')as fp:
            print('Start UTC',clock(),'beam_shooting',file=fp,flush=True)
            result=subprocess.run([a.matlab,'-sd',str(tmp),'-singleCompThread','-batch',expr],
                stdout=fp,stderr=subprocess.STDOUT,
                env=dict(os.environ,BEAM_SOURCE=str(ROOT),BEAM_OUTPUT=str(w)),creationflags=flags)
            print('Exit',result.returncode,'UTC',clock(),file=fp)
            require(result.returncode==0,log/'shooting.log')
        invoke('reference_checks.py',['--work',w],log/'shooting_check.log')
    if a.task=='continuum':continuum();return
    if a.task=='shooting':shooting();return
    def windows(home):
        for stage in ['test','pilot','run','audit']:
            invoke('decision_window.py',[stage,home,w],log/('window_'+stage+'.log'))
    def threshold(home):
        invoke('continuation/refinement.py',[home,w,a.workers],log/'threshold.log')
        invoke('threshold_checks.py',['--home',w],log/'threshold_check.log')
    def balance(home):
        invoke('balance_jobs.py',['run',home,w,a.workers],log/'balance.log')
        invoke('balance_checks.py',[w],log/'balance_checks.log')
        invoke('tangent_controls.py',['run',home,w,a.workers],log/'tangent_controls.log')
        invoke('tangent_audit.py',['make',w],log/'tangent_summary.log')
        invoke('tangent_audit.py',['audit',w],log/'tangent_audit.log')
    if a.task=='balance':
        balance(run if (run/'anchor_results/locked/refined/optimum.csv').is_file() else ROOT)
        return
    def peak(home):
        invoke('peak_jobs.py',['run',home,w,a.workers],log/'peak_jobs.log')
        invoke('peak_audit.py',['make',w],log/'peak_replay.log')
        invoke('peak_audit.py',['audit',w],log/'peak_check.log')
    if a.task=='peak':
        peak(run if (run/'anchor_results/locked/refined/optimum.csv').is_file() else ROOT)
        return
    def setpoints():
        invoke('setpoint_check.py',['run',w,'--workers',a.workers],log/'setpoint_check.log')
    def commands():
        invoke('setting_limits.py',['run',w,'--workers',a.workers],log/'setting_limits.log')
    def refine():
        invoke('reference_refine.py',['run',w,'--workers',a.workers],log/'reference_refine.log')
    def channels():
        invoke('implementation_channels.py',['run',w,'--workers',a.workers],log/'implementation_channels.log')
    def error():
        invoke('error_box.py',['run',w,'--workers',a.workers],log/'error_box.log')
    def radius():
        invoke('radius_check.py',['run',w,'--workers',a.workers],log/'radius_check.log')
    def mesh():
        invoke('mesh_check.py',['run',w,'--workers',a.workers],log/'mesh_check.log')
    def reserve():
        invoke('reserve_check.py',['run',w,'--workers',a.workers],log/'reserve_check.log')
    def border():
        invoke('border_check.py',['run',w,'--workers',a.workers],log/'border_check.log')
    checks=dict(setpoints=setpoints,commands=commands,refine=refine,channels=channels,error=error,radius=radius,mesh=mesh,reserve=reserve,border=border)
    if a.task in checks or a.task=='implementation':
        for name,entry in checks.items():
            if a.task in (name,'implementation'):entry()
        return
    def scale(home):
        invoke('scale_jobs.py',['run',home,w,a.workers],log/'scale_jobs.log')
        invoke('scale_audit.py',['make',w],log/'scale_replay.log')
        invoke('scale_audit.py',['audit',w],log/'scale_check.log')
    if a.task=='scale':
        scale(run if (run/'anchor_results/locked/refined/optimum.csv').is_file() else ROOT)
        return
    def coordinates():
        invoke('coordinate_check.py',['run',w],log/'coordinates.log')
    if a.task=='coordinates':coordinates();return
    def moments():
        invoke('coordinate_moment.py',['run',w],log/'moments.log')
    if a.task=='moments':moments();return
    def coupling():
        invoke('coupling_check.py',['run',w],log/'coupling_check.log')
    if a.task=='coupling':coupling();return
    def joint_mesh():
        invoke('cross_decision.py',['run',w,'--workers',str(a.workers)],log/'cross_grid.log')
    if a.task=='cross-grid':joint_mesh();return
    def paper_tables():
        invoke('plots/paper_tables.py',['--work',w],log/'paper_tables.log')
    if a.task=='tables':paper_tables();return
    def new_plots():
        invoke('plots/review.py',[run,w/'resolution_results'],log/'review_figures.log')
        invoke('plots/lengths.py',[w],log/'length_figure.log')
        invoke('plots/continuum.py',[w],log/'continuum_figure.log')
        invoke('plots/positive.py',[w],log/'tangent_figures.log')
        invoke('plots/objectives.py',[w],log/'objective_figures.log')
        invoke('plots/implementation.py',[w],log/'implementation_figure.log')
        invoke('plots/robust.py',[w],log/'robust_figures.log')
        invoke('plots/coupling.py',[w],log/'coupling_figure.log')
        invoke('plots/joint.py',[w],log/'joint_figure.log')
    def method():
        if not a.office_python:raise ValueError('Use --office-python with installed Microsoft PowerPoint for the method diagram.')
        log.mkdir(parents=True,exist_ok=True)
        with (log/'method.log').open('w',encoding='utf8') as fp:
            subprocess.run([a.office_python,'-B',str(ROOT/'plots'/'office.py'),str(run),'--workflow-only'],
                    check=True,stdout=fp,stderr=subprocess.STDOUT)
    if a.task=='family':
        family(run if (run/'anchor_results/locked/refined/optimum.csv').is_file()else ROOT)
        return
    if a.task=='threshold':
        threshold(run if (run/'anchor_results/locked/refined/optimum.csv').is_file()else ROOT)
        return
    if a.task=='windows':
        windows(run if (run/'anchor_results/locked/refined/optimum.csv').is_file()else ROOT)
        return
    if a.task=='transition':
        transition(run if (run/'anchor_results/locked/refined/optimum.csv').is_file()else ROOT)
        return
    def arrange():
        invoke('plots/compose.py',[w],log/'arrange.log')
    if a.task=='arrange':arrange();return
    if a.task=='method':method();return
    if a.task=='evidence':
        if (run/'anchor_results/locked/refined/optimum.csv').is_file():evidence(run,post)
        else:evidence(ROOT,ROOT/'postanalysis')
        return
    if a.task=='review-figures':new_plots();return
    def static(home):
        for stage in ['tests','smoke','full','compare']:
            invoke('static_integral.py',['--mode',stage,'--run',home,'--out',w/'static_check'],log/('static_'+stage+'.log'))
    if a.task=='static':
        static(run if (run/'anchor_results'/'discrete'/'refined'/'geometry.csv').is_file() else ROOT)
        print('Stationary integral checks',log)
        return
    def margins(home,review):
        for stage in ['tests','smoke','full']:
            invoke('decision_margin.py',['--mode',stage,'--run',home,'--post',review,'--out',w/'decision_checks'],log/('margin_'+stage+'.log'))
        invoke('decision_margin.py',['--mode','compare','--run',home,'--post',review,'--out',w/'decision_checks'],log/'margin_compare.log')
    if a.task=='margins':
        use_job=(post/'tables'/'selected_bounds.csv').is_file() and (run/'anchor_results'/'discrete'/'refined'/'optimum.csv').is_file()
        margins(run,post) if use_job else margins(ROOT,ROOT/'postanalysis')
        print('Decision sensitivity',log)
        return
    def anchors(home):
        invoke('fixed_anchors/driver.py',[home,run],log/'anchors.log')
        invoke('fixed_anchors/verify.py',['--run',run,'--baseline',home],log/'anchor_checks.log')
        invoke('fixed_anchors/plots.py',[run],log/'anchor_plots.log')
    if a.task=='anchors':
        anchors(run if (run/'displacement'/'formal'/'designs.csv').is_file() else ROOT)
        print('End condition and placement checks',log)
        return
    if a.task=='rebuild':
        options=['--run-dir',run,'--temp',tmp,'--matlab',a.matlab]
        if a.office_python:options+=['--office-python',a.office_python]
        for mode in ['tests','smoke','all']:
            invoke('run_project.py',['--mode',mode,*options],log/(mode+'.log'))
        from study_guard import guard
        guard(run,a.matlab,check=True)
    require((run/'results'/'rotors.csv').exists(),'Expected a completed run at '+str(run))
    for task in ['tests','smoke','full']:
        invoke('verification/dynamic_checks.py',[run,post/'periodic',task,'--workers',a.workers],log/('post_'+task+'.log'))
    invoke('decision_summary.py',[run,post/'tables','--checks',post/'periodic'/'full'],log/'decisions.log')
    post_checks(run,post)
    if a.task=='rebuild':
        anchors(run)
        margins(run,post)
        static(run)
        evidence(run,post)
        geometry(run,w/'resolution_results')
        transition(run)
        family(run)
        continuum()
        shooting()
        windows(run)
        threshold(run)
        balance(run)
        peak(run)
        scale(run)
        setpoints()
        commands()
        refine()
        channels()
        error()
        radius()
        mesh()
        reserve()
        border()
        coupling()
        joint_mesh()
        coordinates()
        moments()
        paper_tables()
        new_plots()
        if a.office_python:
            method()
            arrange()
        else:
            print('The editable Office drawings require --office-python. The ordered figure set has not been assembled.')
    print('Build logs',log)
if __name__=='__main__':main()
