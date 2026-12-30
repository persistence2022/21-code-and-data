from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import argparse,csv,sys,os,json,hashlib,platform,subprocess,shutil,tempfile,time,datetime
from pathlib import Path
from importlib import metadata
ROOT=Path(__file__).resolve().parent
SRC=ROOT/'src'
CONFIG=json.loads((ROOT/'config'/'study.json').read_text(encoding='utf-8'))
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def pack(d):
    return hashlib.sha256(json.dumps(d,sort_keys=True,ensure_ascii=False).encode('utf8')).hexdigest()
def files(p):
    return [q for q in sorted(p.rglob('*')) if q.is_file() and '__pycache__' not in q.parts and not q.name.startswith('.')]
def signed(f):
    return {q.relative_to(ROOT).as_posix():sha(q) for q in f}
def stamp():
    return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def quote(p):return str(p).replace("'","''")
def packages():
    return {s:_identity(metadata.version(s))for s in ['numpy','scipy','pandas','matplotlib','fonttools']}
def read(path):
    return json.loads(path.read_text(encoding='utf8'))
def dump(path,d):
    tmp=path.with_suffix('.pending')
    tmp.write_text(json.dumps(d,indent=2,ensure_ascii=False)+'\n',encoding='utf8')
    os.replace(tmp,path)
def append(folder,record):
    log=folder/'execution.csv'
    exist=log.exists()
    with log.open('a',newline='',encoding='utf-8') as stream:
        w=csv.writer(stream)
        if not exist:w.writerow(['utc','job','state','seconds','status','fingerprint','outputs'])
        w.writerow(record)
def main():
    ap=argparse.ArgumentParser(description='Unified reproducible entry for module tests, smoke, full analysis and figures.')
    ap.add_argument('--mode',choices=['tests','smoke','full','figures','verify','all'],default='all')
    ap.add_argument('--run-dir',type=Path,default=ROOT,help='Parent of results, logs, tables and figure outputs')
    ap.add_argument('--matlab',default=os.environ.get('MATLAB_EXE','matlab'))
    ap.add_argument('--temp',type=Path,default=Path(tempfile.gettempdir())/'blade_phase_study')
    ap.add_argument('--force',action='store_true')
    ap.add_argument('--only',nargs='+',default=[],help='Force named jobs and keep valid checkpoints elsewhere')
    ap.add_argument('--office-python',default=os.environ.get('OFFICE_PYTHON',''))
    args=ap.parse_args()
    if sys.flags.optimize:raise RuntimeError('Do not use -O. Scientific assertions must be enabled.')
    home=args.run_dir.resolve()
    tmp=args.temp.resolve();tmp.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy()
    env.update(TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp),PYTHONDONTWRITEBYTECODE='1',
               MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',PYTHONUTF8='1',
               PYTHONHASHSEED=str(CONFIG['random_seed']),MPLCONFIGDIR=str(tmp/'mpl'))
    logs=home/'logs';checks=logs/'checkpoints';smoke=logs/'smoke';results=home/'results'
    for q in [logs,checks,smoke,results,home/'tables']:q.mkdir(parents=True,exist_ok=True)
    matlab=shutil.which(args.matlab)
    compute=args.mode in ('tests','smoke','full','all')
    if compute and not matlab:raise FileNotFoundError('MATLAB executable was not found. Set --matlab.')
    mf=Path(matlab).resolve().parent.parent/'VersionInfo.xml' if matlab else None
    runtime={'python':_identity(sys.version.split()[0]),'platform':_identity(platform.platform()),'dependencies':packages(),'threads':1,
             'matlab_binary':sha(Path(matlab)) if matlab else None,'version_info':sha(mf) if mf and mf.exists() else None}
    pyfiles=list(SRC.glob('*.py'));mfiles=list(SRC.glob('*.m'))
    base={'inputs':signed(files(ROOT/'input')),'config':signed(files(ROOT/'config')),'runtime':runtime,'runner':sha(Path(__file__))}
    if compute:dump(logs/'environment.json',dict(**base,matlab_sources=signed(mfiles),python_sources=signed(pyfiles)))
    deps={}
    def execute(job,commands,folder,code,deplist,patterns=('*.csv','*.pdf')):
        path=checks/(job+'.json')
        dep={k:deps[k] for k in deplist}
        fingerprint=pack({'base':base,'dependencies':dep,'source':signed(code),'job':job})
        if path.exists() and not args.force and job not in args.only:
            prev=read(path)
            if prev['fingerprint']==fingerprint and prev['outputs'] and all((folder/k).is_file() and sha(folder/k)==h for k,h in prev['outputs'].items()):
                deps[job]=pack(prev['outputs'])
                append(logs,[stamp(),job,'reused',0,0,fingerprint,len(prev['outputs'])]);print('Valid checkpoint',job,flush=True)
                return
        before={f.name:(f.stat().st_mtime_ns,f.stat().st_size)for p in patterns for f in folder.glob(p)}
        now=time.perf_counter();started=stamp()
        print(started,'starting',job,flush=True)
        target=logs/(job+'.log')
        code_exit=0
        with target.open('wb') as stream:
            for typ,label in commands:
                if typ=='py':
                    name,*extra=label.split()
                    cmd=[sys.executable,'-B',str(SRC/(name+'.py')),str(folder),*extra]
                elif typ=='m':
                    expr="cd('"+quote(ROOT)+"'); addpath('src'); runPart('"+label+"','"+quote(folder)+"');"
                    cmd=[matlab,'-sd',str(tmp),'-singleCompThread','-batch',expr]
                else:raise ValueError(typ)
                p=subprocess.run(cmd,cwd=ROOT,env=env,stdout=stream,stderr=subprocess.STDOUT)
                if p.returncode:
                    code_exit=p.returncode;break
        sec=round(time.perf_counter()-now,4)
        outputs={f.name:sha(f) for pat in patterns for f in sorted(folder.glob(pat)) if before.get(f.name)!=(f.stat().st_mtime_ns,f.stat().st_size)}
        append(logs,[started,job,'executed',sec,code_exit,fingerprint,len(outputs)])
        print('Finished',job,'seconds',sec,'outputs',len(outputs),'status',code_exit,flush=True)
        if code_exit or not outputs:
            data=target.read_bytes()
            print(data.decode('utf8','replace')[-1800:]);raise RuntimeError('Check '+str(target))
        deps[job]=pack(outputs)
        dump(path,dict(fingerprint=fingerprint,outputs=outputs,dependencies=dep,seconds=sec,started=started,ended=stamp(),log_sha256=sha(target)))
    if compute:
        pc=lambda names:[SRC/(i+'.py')for i in names.split()]
        mchecks=mfiles
        pre=pc('preflight cycle_check modal_check ports gravity_beam')
        execute('modules',[('m','modules'),('py','preflight')],smoke,mchecks+pre,[])
        if args.mode=='tests':return
        execute('pilot',[('py','branch --smoke'),('m','smoke'),('py','modal_check --smoke'),('py','ports --smoke'),
                         ('py','gravity_beam --smoke'),('py','more_stability --smoke'),('py','pilot')],smoke,
                mchecks+pre+pc('branch more_stability floquet_grid pilot'),['modules'])
        if args.mode=='smoke':return
        def mat(job,need=()):
            execute(job,[('m',job)],results,mfiles,['pilot',*need])
        def py(job,files='',need=()):
            execute(job,[('py',job)],results,pc(job+' cycle_check '+files),['pilot',*need])
        mat('baseline')
        py('continuous','',['baseline'])
        mat('optima',['continuous'])
        mat('enclosures',['optima'])
        mat('mechanism',['optima'])
        py('branch')
        mat('branches',['branch'])
        mat('extensions')
        mat('capacity')
        mat('variants',['baseline'])
        mat('asymmetry')
        mat('amplitudes')
        py('cycle_check','',['baseline'])
        py('check_mixed','',['asymmetry'])
        py('mode_gap','',['optima'])
        py('floquet_grid','',['baseline','asymmetry','optima'])
        py('more_stability','floquet_grid',['extensions','branches','amplitudes'])
        py('modal_check','',['optima'])
        py('ports','modal_check')
        py('gravity_beam','modal_check ports')
        print('Numerical models completed.',flush=True)
    if args.mode in ('verify','full','all','figures'):
        subprocess.run([sys.executable,'-B',str(ROOT/'summarize.py'),str(home)],check=True,cwd=ROOT,env=env)
    if args.mode in ('figures','all'):
        subprocess.run([sys.executable,'-B',str(ROOT/'plots'/'draw.py'),str(home)],check=True,cwd=ROOT,env=env)
        if args.office_python:
            subprocess.run([args.office_python,'-B',str(ROOT/'plots'/'office.py'),str(home)],check=True,cwd=ROOT,env=env)
if __name__=='__main__':main()
