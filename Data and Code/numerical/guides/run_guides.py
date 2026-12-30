from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import argparse,sys,os,json,platform,datetime,time,subprocess,hashlib
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
cfg=json.loads((HERE/'protocol.json').read_text('utf-8'))

def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def digest(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True).encode('utf8')).hexdigest()
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def output_set(folder):
    return {str(f.name):sha(f)for f in sorted(folder.glob('*.csv'))}
def job(home,scenario,name='all'):
    base=home/'guided_routes'
    out=base/scenario/name
    logs=home/'logs'/'guided_routes'
    for f in (out,logs):f.mkdir(parents=True,exist_ok=True)
    own=[HERE/x for x in ['protocol.json','mechanics.py','run_guides.py','validate_guides.py']]
    sources=[]
    for d in ['input','config','src','extension','matching']:
        for ext in (['*.csv'] if d=='input' else ['*.py','*.json']):
            sources.extend(p for p in sorted((ROOT/d).glob(ext))if not p.name.startswith('plot'))
    req=[]
    if scenario=='module':
        args=['validate_guides.py',out]
    else:
        req=[home/'results'/'rotors.csv']
        own.append(HERE/'solve_pair.py')
        if scenario in ['pilot','primary','length']:
            args=['solve_pair.py',home,out,name,scenario]
        elif scenario=='check':
            args=['refine_pair.py',home,out,name]
            own.append(HERE/'refine_pair.py')
            req+=list(sorted((base/'primary'/name).glob('*.csv')))
        elif scenario=='inverse':
            args=['inverse.py',home,out]
            own.append(HERE/'inverse.py')
        else:raise KeyError(scenario)
    key=dict(case=name,analysis=scenario,system=_identity(platform.platform()),python=_identity(sys.version),
        dependencies={pkg:_identity(version(pkg))for pkg in ['numpy','scipy','pandas']},threads=1,
        seed=cfg['seed'],sources={p.relative_to(ROOT).as_posix():sha(p)for p in sources+own},
        inputs={p.relative_to(home).as_posix():sha(p)for p in req})
    info=logs/(scenario+'_'+name+'.json')
    token=digest(key)
    if info.exists():
        old=json.loads(info.read_text('utf8'))
        if old['key']==token and old['outputs'] and old['outputs']==output_set(out):
            print('Checked and reused',scenario,name,flush=True)
            return
    begin=stamp();start=time.monotonic()
    print(begin,'Start',scenario,name,flush=True)
    with info.with_suffix('.log').open('w',encoding='utf8')as log:
        subprocess.run([sys.executable,'-B',str(HERE/args[0]),*map(str,args[1:])],cwd=HERE,
                       check=True,stdout=log,stderr=subprocess.STDOUT)
    results=output_set(out)
    assert results,scenario
    finish=stamp()
    data=dict(key=token,signature=key,outputs=results,elapsed_s=time.monotonic()-start,started=begin,ended=finish)
    tmp=info.with_suffix('.pending')
    tmp.write_text(json.dumps(data,indent=2)+'\n',encoding='utf8')
    tmp.replace(info)
    print(finish,'Done',scenario,name,len(results),'files',round(data['elapsed_s'],3),'s',flush=True)
def main():
    ap=argparse.ArgumentParser(description='Rebuild the guide comparison in a separate directory, with checked jobs.')
    ap.add_argument('home',type=Path)
    ap.add_argument('stage',choices=['tests','smoke','primary','full'])
    a=ap.parse_args()
    home=a.home.resolve()
    if sys.flags.optimize or home.is_relative_to(ROOT):
        raise ValueError('Keep assertions enabled, use an external output directory')
    os.environ.update(PYTHONHASHSEED=str(cfg['seed']),PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',
        OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    job(home,'module')
    if a.stage=='tests':return
    job(home,'pilot','turn')
    if a.stage=='smoke':return
    jobs=[(stage,name)for stage in ('primary','length')for name in cfg['cases']]
    workers=min(len(jobs),max(1,int(os.environ.get('BLADE_WORKERS','3'))))
    def calculate(x):job(home,*x)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(calculate,jobs))
        if a.stage=='primary':return
        list(pool.map(calculate,[('check',n)for n in cfg['cases']]+[('inverse','all')]))
    print('Guide analyses complete',flush=True)
if __name__=='__main__':main()

