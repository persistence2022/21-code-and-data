from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from importlib.metadata import version
import argparse,concurrent.futures,hashlib,json,os,platform,subprocess,sys,time
from setpoint_check import ROOT,FORMAL,need,sha,stamp,write,inventory

def provenance(run,w,group):
    code={p.relative_to(ROOT).as_posix():sha(p)for p in sorted(ROOT.rglob("*.py"))if
          p.parent!=ROOT/'plots'and p.name!='run_all.py'}
    base={p.relative_to(ROOT).as_posix():sha(p)for n in ('input','config')
          for p in sorted((ROOT/n).rglob('*'))if p.is_file()}
    data={f.relative_to(run).as_posix():sha(f)for f in
          [run/'results/rotors.csv',*(run/'anchor_results').rglob('*.csv')]}
    trace=dict(group=group,code=code,inputs=base,data=data,peak=inventory(w/'peak_results'),
                balance=inventory(w/'balance_results'),
                commands=inventory(w/'setpoint_results')if group!='setpoint'else {},
                python=_identity(sys.version),platform=_identity(platform.platform()),cpu=platform.processor(),
                libraries={n:_identity(version(n))for n in ['numpy','scipy','pandas','matplotlib','mpmath']},
                seed=215021,threads=1)
    if group in ('error','radius'):trace['corners']=inventory(w/'implementation_results')
    if group in ('mesh','reserve','border'):trace['radius']=inventory(w/'radius_results')
    if group=='radius':
        trace['error']=inventory(w/'error_results')
        trace['channel']=inventory(w/'channel_results')
    if group in ('reserve','border'):trace['mesh']=inventory(w/'mesh_results')
    if group=='border':trace['reserve']=inventory(w/'reserve_results')
    return trace
def signature(obj):return hashlib.sha256(json.dumps(obj,sort_keys=True).encode()).hexdigest()

def run(module,group):
    need(group in ('setpoint','implementation','sharpen','channel','error','radius','mesh','reserve','border'),'Unknown analysis')
    need(not sys.flags.optimize,'Leave assertions enabled')
    parser=argparse.ArgumentParser(description='Shared runner for setting, command, reference and channel checks.')
    parser.add_argument('action',choices=['unit','pilot','formal','run','audit','compare','case'])
    parser.add_argument('work',type=Path,nargs='?')
    parser.add_argument('label',nargs='?',choices=['pilot',*FORMAL])
    parser.add_argument('--workers',type=int,default=3)
    a=parser.parse_args()
    if a.action=='unit':
        module.unit()
        return
    if a.action=='audit':
        module.verify(ROOT if a.work is None else a.work.resolve())
        return
    need(a.work is not None and a.workers>=1,'Work and workers')
    w=a.work.resolve()
    need(not(w.is_relative_to(ROOT)or ROOT.is_relative_to(w)),'Separate working directory required')
    tmp=w/'temporary';log=w/(group+'_log');dest=w/(group+'_results')
    for x in (w/'run',w/'peak_results',w/'balance_results',w/'setpoint_results',w/'implementation_results',w/'channel_results',w/'error_results',w/'radius_results',w/'mesh_results',w/'reserve_results',tmp,dest,log):
        need(x.resolve().is_relative_to(w),str(x))
    if a.action=='case':
        need(a.label is not None,'Label')
        module.solve(w,a.label)
        return
    if a.action=='compare':
        module.verify(ROOT);module.verify(w)
        expect=inventory(ROOT/dest.name)
        need(inventory(dest)==expect,group+' replay difference')
        print(group,'matched',len(expect),'tables')
        return
    module.unit()
    for p in [tmp,log,dest]:p.mkdir(parents=True,exist_ok=True)


    env=dict(os.environ,TMP=str(tmp),TEMP=str(tmp),TMPDIR=str(tmp),OPENBLAS_NUM_THREADS='1',
             MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
             PYTHONDONTWRITEBYTECODE='1',PYTHONHASHSEED='215021',PYTHONUTF8='1')
    dep=provenance(w/'run',w,group)
    token=signature(dep)
    (log/('inputs_'+token+'.json')).write_text(json.dumps(dep,indent=1,sort_keys=True),'utf8')
    def compute(label):
        need((w/'peak_results'/label/'denominators.csv').is_file(),label+' needs the peak references')
        if group!='setpoint':
            need((w/'setpoint_results'/label/'comparison.csv').is_file(),label+' needs the setting scans')
        if group in ('mesh','reserve','border'):need((w/'radius_results'/label/'comparison.csv').is_file(),label+' needs radius inputs')
        if group in ('reserve','border'):need((w/'mesh_results'/label/'comparison.csv').is_file(),label+' needs refined inputs')
        if group=='border':need((w/'reserve_results'/label/'comparison.csv').is_file(),label+' needs the reserve checks')
        if group=='radius':
            for f in ('channel_results','error_results'):
                need((w/f/label/'comparison.csv').is_file(),label+' needs '+f)
        if group in ('error','radius'):
            need((w/'implementation_results'/label/'comparison.csv').is_file(),label+' needs the four corner checks')
        meta=log/(label+'.json');detail=log/(label+'.log')
        key=signature([token,label]);folder=dest/label
        need(folder.resolve().is_relative_to(dest) and detail.resolve().is_relative_to(log),'Unexpected output path')
        if meta.exists()and detail.is_file():
            report=json.loads(meta.read_text('utf8'))
            if report['key']==key and report['files']==inventory(folder)and report['log']==sha(detail):
                result=module.align(w,label)
                print('Verified unchanged inputs, program and outputs',label,flush=True)
                return result
        t=time.perf_counter();start=stamp()
        with detail.open('w',encoding='utf8')as stream:
            subprocess.run([sys.executable,'-B',str(Path(module.__file__).resolve()),'case',str(w),label],
                          stdout=stream,stderr=subprocess.STDOUT,check=True,env=env)
        result=module.align(w,label)
        state=dict(start=start,finish=stamp(),elapsed=time.perf_counter()-t,key=key,inputs=token,
                   files=inventory(folder),log=sha(detail))
        stage=meta.with_suffix('.pending')
        stage.write_text(json.dumps(state,sort_keys=True,indent=1),'utf8')
        stage.replace(meta)
        print('Computed',label,str(state['elapsed']),flush=True)
        return result


    compute('pilot')
    if a.action in ('run','formal'):
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(len(FORMAL),a.workers))as pool:
            out=[r for part in pool.map(compute,FORMAL)for r in part]
        need(dep==provenance(w/'run',w,group),'Inputs changed during this run')
        write(dest/'cases.csv',out)
        module.verify(w)



