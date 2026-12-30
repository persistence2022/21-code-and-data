from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
import json,sys,argparse,datetime,platform,hashlib,os,time,subprocess

D=Path(__file__).resolve().parent
BASE=D.parent
cfg=json.loads((D/'acquisition.json').read_text('utf8'))
def hashfile(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def solve(home,stage,name,kind):
    log=home/'logs'/'acquisition'
    out=home/'acquisition_results'/stage/kind/name
    out.mkdir(parents=True,exist_ok=True)
    cache=log/(stage+'_'+kind+'_'+name+'.json')
    code=[]
    for directory in ['input','config','src','extension','matching','guides','acquisition']:
        for file in sorted((BASE/directory).iterdir()):
            if file.suffix in ('.csv','.py','.json') and not file.name.startswith(('plot','verify')):
                code.append(file)
    sources={f.relative_to(BASE).as_posix():hashfile(f)for f in code}
    inputs={'results/rotors.csv':hashfile(home/'results'/'rotors.csv')}
    signed=dict(sources=sources,inputs=inputs,seed=cfg['seed'],threads=1,stage=stage,
                case=name,protocol=kind,platform=_identity(platform.platform()),python=_identity(sys.version),
                packages={v:_identity(version(v))for v in ['numpy','scipy','pandas']})
    token=hashlib.sha256(json.dumps(signed,sort_keys=True).encode('utf8')).hexdigest()
    def data():return {p.name:hashfile(p)for p in sorted(out.glob('*.csv'))}
    if cache.is_file():
        old=json.loads(cache.read_text('utf8'))
        if token==old['key'] and old['outputs']==data() and old['outputs']:
            print('Checked acquisition job',stage,kind,name,flush=True)
            return
    start=utc();begin=time.monotonic()
    print(start,'Start',stage,kind,name,flush=True)
    with cache.with_suffix('.log').open('w',encoding='utf8') as file:
        subprocess.run([sys.executable,'-B',str(D/'decision.py'),str(home),str(out),stage,name,kind],
                       check=True,stdout=file,stderr=subprocess.STDOUT,cwd=D)
    outfiles=data()
    assert len(outfiles)==(12 if stage=='pilot'else 11)
    elapsed=time.monotonic()-begin
    report=dict(signature=signed,key=token,outputs=outfiles,elapsed_s=elapsed,started=start,ended=utc())
    temp=cache.with_suffix('.pending')
    temp.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    temp.replace(cache)
    print(report['ended'],'Done',stage,kind,name,len(outfiles),'tables',round(elapsed,2),'s',flush=True)
def main():
    p=argparse.ArgumentParser(description='Recover the joint loading boundary, then bound the cost of ambiguity.')
    p.add_argument('home',type=Path);p.add_argument('mode',choices=['tests','smoke','full'])
    ap=p.parse_args()
    home=ap.home.resolve()
    if sys.flags.optimize or home.is_relative_to(BASE):raise ValueError('Separate working folder and active assertions required')
    os.environ.update(PYTHONHASHSEED=str(cfg['seed']),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
        OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    log=home/'logs'/'acquisition';log.mkdir(parents=True,exist_ok=True)
    with (log/'modules.log').open('w',encoding='utf8')as fp:
        subprocess.run([sys.executable,'-B',str(D/'measurement.py')],stdout=fp,stderr=subprocess.STDOUT,check=True)
    print('Measurement interval checks passed',flush=True)
    if ap.mode=='tests':return
    solve(home,'pilot','turn','common')
    if ap.mode=='smoke':return
    jobs=[('primary',k,p)for p in cfg['models']for k in cfg['cases']]
    jobs+=[('refined',n,cfg['fine_model'])for n in cfg['cases']]
    workers=max(1,min(len(jobs),int(os.environ.get('BLADE_WORKERS','3'))))
    with ThreadPoolExecutor(max_workers=workers)as pool:
        list(pool.map(lambda k:solve(home,*k),jobs))
    print('Acquisition analyses complete',flush=True)
if __name__=='__main__':main()

