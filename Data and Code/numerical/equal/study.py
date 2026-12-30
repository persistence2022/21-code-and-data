from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
import json,sys,argparse,datetime,platform,hashlib,os,time,subprocess
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
cfg=json.loads((HERE/'equality.json').read_text('utf8'))
def sha(p):
    with p.open('rb')as t:return hashlib.file_digest(t,'sha256').hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def job(home,stage,index=None):
    design=index is None
    root=home/'equal_observations'
    code='design_'+stage if design else stage+'/'+str(round(100*cfg['tip_projection_m'][index]))
    dest=root/code;dest.mkdir(parents=True,exist_ok=True)
    file=home/'logs'/'equal'/(code.replace('/','_')+'.json')
    files=[s for d in ['input','config','src','extension','matching','guides','acquisition','equal']
           for s in sorted((BASE/d).iterdir())if s.suffix in ['.csv','.json','.py']and not s.name.startswith(('plot','verify'))]
    if design:
        sources=[]
        cmd=[str(HERE/'construction.py'),'search',str(dest),str(cfg['mesh'][stage][0])]
    else:
        batch='pilot' if stage=='pilot'else'primary'
        sources=[home/'results'/'rotors.csv',root/('design_'+batch)/'selected.csv']
        cmd=[str(HERE/'solve.py'),str(home),str(dest),stage,str(index)]
    sig=dict(stage=stage,case=index,sources={p.relative_to(BASE).as_posix():sha(p)for p in files},
        inputs={p.relative_to(home).as_posix():sha(p)for p in sources},threads=1,seed=cfg['seed'],
        platform=_identity(platform.platform()),python=_identity(sys.version),packages={q:_identity(version(q))for q in ['numpy','pandas','scipy']})
    token=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
    def outputs():return {f.name:sha(f)for f in sorted(dest.glob('*.csv'))}
    if file.exists():
        hit=json.loads(file.read_text('utf8'))
        if hit['key']==token and hit['outputs']==outputs():print('Reuse',code,flush=True);return
    print(utc(),'Start',code,flush=True)
    t=time.monotonic();begin=utc()
    with file.with_suffix('.log').open('w',encoding='utf8')as fp:
        subprocess.run([sys.executable,'-B',*cmd],check=True,cwd=HERE,stdout=fp,stderr=subprocess.STDOUT)
    out=outputs()
    assert len(out)==(4 if design else (14 if stage=='pilot'else 13)),list(out)
    note=dict(signature=sig,key=token,outputs=out,elapsed_s=time.monotonic()-t,started=begin,ended=utc())
    f=file.with_suffix('.partial');f.write_text(json.dumps(note,indent=2)+'\n','utf8');f.replace(file)
    print(note['ended'],'Done',code,round(note['elapsed_s'],2),'seconds',flush=True)

if __name__=='__main__':
    home=Path(sys.argv[1]).resolve();mode=sys.argv[2]
    if sys.flags.optimize or home.is_relative_to(BASE):raise ValueError('Enable checks and use separate output folder')
    assert mode in ['tests','smoke','full']
    os.environ.update(PYTHONHASHSEED=str(cfg['seed']),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
        OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    log=home/'logs'/'equal';log.mkdir(exist_ok=True,parents=True)
    with (log/'modules.log').open('w',encoding='utf8')as fp:
        subprocess.run([sys.executable,'-B',str(HERE/'construction.py'),'tests'],check=True,cwd=HERE,stdout=fp,stderr=subprocess.STDOUT)
    print('Analytic and geometric controls passed',flush=True)
    if mode!='tests':
        job(home,'pilot')
        job(home,'pilot',1)
    if mode=='full':
        job(home,'primary')
        jobs=[(stage,i) for stage in ['primary','refined'] for i in range(len(cfg['tip_projection_m']))]
        with ThreadPoolExecutor(max_workers=max(1,min(len(jobs),int(os.environ.get('BLADE_WORKERS','3')))))as pool:
            list(pool.map(lambda z:job(home,*z),jobs))
    print('Matched measurements',mode,'finished',flush=True)

