from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,datetime,sys,json,hashlib,os,time,platform,csv
from importlib.metadata import version
HERE=Path(__file__).resolve().parent;ROOT=HERE.parent
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def sha(p):
    with p.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def objid(s):return hashlib.sha256(json.dumps(s,sort_keys=True).encode()).hexdigest()
def inputs(home):
    names=('src','matching','acquisition','fixed_anchors','extension','guides','distinction','equal','verification','config','input','resolution')
    code=[p for d in names for p in (ROOT/d).rglob('*') if p.suffix in ('.json','.py','.m','.csv') and not p.name.startswith('plot')]
    code+=[HERE/v for v in ['branch.py','decisions.py','run_path.py']]
    fields=[home/'results/rotors.csv',home/'anchor_results/selection/winner.csv']
    fields.extend(f for f in (home/'anchor_results').rglob('*.csv')if f.stem in ('transfer','optimum','geometry'))
    return dict(code={p.relative_to(ROOT).as_posix():sha(p)for p in sorted(code)},
                data={p.relative_to(home).as_posix():sha(p)for p in sorted(fields)},
                python=_identity(sys.version),system=_identity(platform.platform()),processor=platform.processor(),
                seed=215021,blas_threads=1,versions={p:_identity(version(p))for p in ('numpy','scipy','pandas','matplotlib')})
def files(dest):
    return {f.relative_to(dest).as_posix():sha(f)for f in sorted(dest.rglob('*.csv'))}
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def run(home,out,workers):
    log=out/'family_log';results=out/'family_results';temp=out/'temporary'
    for p in (results,log,temp):
        if not p.resolve().is_relative_to(out):raise ValueError('Unsupported output redirect')
        p.mkdir(exist_ok=True,parents=True)
    os.environ.update(TMP=str(temp),TEMP=str(temp),TMPDIR=str(temp),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
             PYTHONDONTWRITEBYTECODE='1',PYTHONHASHSEED='215021',MPLCONFIGDIR=str(temp/'mpl'),PYTHONUTF8='1')
    state=inputs(home);signature=objid(state)
    (log/('inputs_'+signature+'.json')).write_text(json.dumps(state,indent=1),'utf8')
    def call(name,program='decisions.py',args=()):
        dest=results/name
        key=objid([signature,name,program,args])
        proof=log/(name+'.json');output=log/(name+'.log')
        if proof.is_file():
            prior=json.loads(proof.read_text('utf8'))
            if prior['key']==key and prior['files'] and prior['files']==files(dest):
                print('Reused after checking',name,flush=True);return
        if files(dest):
            raise ValueError('Mismatched previous output in '+str(dest)+'. Use fresh --work or archive this incomplete branch outside the work directory.')
        meta={'key':key,'start':stamp(),'shared':signature,'arguments':list(args)}
        print(stamp(),name,'started',flush=True);t=time.monotonic()
        with output.open('w',encoding='utf8')as fp:
            subprocess.run([sys.executable,'-B',str(HERE/program),str(home),str(dest),*map(str,args)],
                           check=True,stdout=fp,stderr=subprocess.STDOUT)
        data=files(dest)
        assert data
        meta.update(end=stamp(),elapsed=time.monotonic()-t,files=data,log=sha(output))
        tmp=proof.with_suffix('.part');tmp.write_text(json.dumps(meta,indent=1,sort_keys=True),'utf8')
        tmp.replace(proof)
        print(stamp(),name,'passed',flush=True)
    call('tests','branch.py')
    call('pilot',args=(8,600))
    grid=list(range(150,1201,150))
    def one(a):
        name='a%04d'%a
        call(name,args=(12,a))
        return rows(results/name/'decision.csv')[0]
    with ThreadPoolExecutor(min(workers,len(grid)))as pool:
        decisions=list(pool.map(one,grid))
    if inputs(home)!=state:raise RuntimeError('Sources changed')
    with (results/'amplitude.csv').open('w',encoding='utf8',newline='')as fp:
        wr=csv.DictWriter(fp,list(decisions[0]),lineterminator='\n')
        wr.writeheader();wr.writerows(decisions)
    print('Completed',len(decisions),'amplitudes, including the previous endpoint',flush=True)
if __name__=='__main__':
    home=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();workers=int(sys.argv[3])
    if workers<=0 or sys.flags.optimize:raise ValueError('Assertions and positive workers required')
    if out.is_relative_to(ROOT)or ROOT.is_relative_to(out):raise ValueError('Specify an isolated work directory')
    run(home,out,workers)

