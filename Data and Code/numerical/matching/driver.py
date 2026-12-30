from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import argparse,csv,json,hashlib,platform,sys,os,subprocess,time,datetime
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version

D=Path(__file__).resolve().parent
BASE=D.parent
def sha(f):
    with f.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def task(home,stage,case):
    result=home/'matched_routes'
    dest=result/stage/case
    logs=home/'logs'/'matched_routes'
    logs.mkdir(exist_ok=True,parents=True);dest.mkdir(exist_ok=True,parents=True)
    label=stage+'_'+case
    cfile=logs/(label+'.json')
    cfg=json.loads((D/'conditions.json').read_text('utf8'))
    source=[D/'conditions.json',D/'geometry.py',D/'minimax.py',D/'driver.py']
    if stage=='check':source.append(D/'refinement.py')
    for sub,patterns in [('input',['*.csv']),('config',['*.json']),('src',['*.py']),('extension',['*.py','*.json'])]:
        for pat in patterns:source.extend(sorted((BASE/sub).glob(pat)))
    required=[home/'results'/'rotors.csv']
    if stage=='check':
        required+=[home/'tables'/'port_results.csv',*sorted((result/'formal'/case).glob('*.csv'))]
    keys=dict(stage=stage,case=case,python=_identity(sys.version),platform=_identity(platform.platform()),
              packages={v:_identity(version(v)) for v in ['scipy','numpy','pandas']},
              driver='single thread BLAS',seed=cfg['seed'],
              sources={a.relative_to(BASE).as_posix():sha(a) for a in source},
              inputs={a.relative_to(home).as_posix():sha(a) for a in required})
    token=hashlib.sha256(json.dumps(keys,sort_keys=True).encode('utf8')).hexdigest()
    def outputs():return {f.name:sha(f)for f in sorted(dest.glob('*.csv'))}
    if cfile.exists():
        cache=json.loads(cfile.read_text('utf8'))
        if token==cache.get('key') and cache.get('outputs') and cache['outputs']==outputs():
            print('Verified matched-route checkpoint',label,flush=True)
            return
    start=time.perf_counter()
    if stage=='check':command=[D/'refinement.py',home,result,case]
    else:command=[D/'minimax.py',home,dest,case,stage]
    log=logs/(label+'.log')
    with log.open('w',encoding='utf8')as trace:
        subprocess.run([sys.executable,'-B',*map(str,command)],cwd=D,check=True,
                       stdout=trace,stderr=subprocess.STDOUT)
    files=outputs()
    assert len(files)=={'pilot':10,'formal':9,'check':7}[stage],files
    data=dict(key=token,signature=keys,outputs=files,elapsed_s=time.perf_counter()-start,utc=stamp())
    pending=cfile.with_suffix('.pending')
    pending.write_text(json.dumps(data,indent=2)+'\n','utf8')
    pending.replace(cfile)
    print('Calculated',label,'seconds',round(data['elapsed_s'],3),flush=True)
def main():
    p=argparse.ArgumentParser(description='Checkpoint controller for the two extra matched-route experiments.')
    p.add_argument('home',type=Path)
    p.add_argument('stage',choices=['tests','smoke','full'])
    args=p.parse_args()
    if sys.flags.optimize:raise RuntimeError('Run with assertions enabled')
    home=args.home.resolve()
    logs=home/'logs'/'matched_routes';logs.mkdir(exist_ok=True,parents=True)
    for var in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[var]='1'
    os.environ['PYTHONDONTWRITEBYTECODE']='1'
    cfg=json.loads((D/'conditions.json').read_text('utf8'))
    os.environ['PYTHONHASHSEED']=str(cfg['seed'])
    with (logs/'modules.log').open('w',encoding='utf8')as trace:
        subprocess.run([sys.executable,'-B',str(D/'geometry.py')],check=True,stdout=trace,stderr=subprocess.STDOUT)
    print('Matched-route analytic integration and geometry checks passed',flush=True)
    if args.stage=='tests':return
    task(home,'pilot','late')
    if args.stage=='smoke':return
    def one(key):
        task(home,'formal',key)
        task(home,'check',key)
    n=max(1,min(int(os.environ.get('BLADE_WORKERS','2')),2))
    with ThreadPoolExecutor(max_workers=n)as pool:
        list(pool.map(one,cfg['case_names']))
    print('Matched-route calculation and refinement complete',flush=True)
if __name__=='__main__':main()

