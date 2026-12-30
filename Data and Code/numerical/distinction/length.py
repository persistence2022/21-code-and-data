from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
import json,sys,argparse,datetime,platform,hashlib,os,time,subprocess
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
cfg=json.loads((BASE/'equal'/'equality.json').read_text('utf8'))
def sha(p):
    with p.open('rb')as t:return hashlib.file_digest(t,'sha256').hexdigest()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def job(home,stage,index=None):
    root=home/'length_effect'
    code=stage+'/'+str(round(100*cfg['tip_projection_m'][index]))
    dest=root/code;dest.mkdir(parents=True,exist_ok=True)
    file=home/'logs'/'length_effect'/(code.replace('/','_')+'.json')
    files=[s for d in ['input','config','src','extension','matching','guides','acquisition','equal']
           for s in sorted((BASE/d).iterdir())if s.suffix in ['.csv','.json','.py']and not s.name.startswith(('plot','verify'))]
    files+=[HERE/'extension.py',HERE/'factors.py',HERE/'length.py']
    batch='pilot'if stage=='pilot'else'refined'
    sources=[home/'results'/'rotors.csv',home/'equal_observations'/batch/code.split('/')[-1]/'geometry.csv']
    if stage.startswith('tight_'):
        orig=home/('exact_control'if stage[6:]in ['length','integral']else 'length_effect')/stage[6:]/code.split('/')[-1]
        sources.extend([orig/'device.csv',orig/'optimum.csv'])
    cmd=[str(HERE/'factors.py'),str(home),str(dest),stage,str(index)]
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
    assert len(out)==(6 if stage.startswith('tight_') else 10),list(out)
    note=dict(signature=sig,key=token,outputs=out,elapsed_s=time.monotonic()-t,started=begin,ended=utc())
    f=file.with_suffix('.partial');f.write_text(json.dumps(note,indent=2)+'\n','utf8');f.replace(file)
    print(note['ended'],'Done',code,round(note['elapsed_s'],2),'seconds',flush=True)

def tighten(home,stages):
    import csv
    tasks=[]
    for stage in stages:
        for i,h in enumerate(cfg['tip_projection_m']):
            orig=home/('exact_control'if stage in ['length','integral']else'length_effect')/stage/str(round(h*100))
            with (orig/'optimum.csv').open(encoding='utf8')as f:r=list(csv.DictReader(f))[2]
            if 100*(float(r['lower'])-1)<=.1<=100*(float(r['upper'])-1):
                tasks.append(('tight_'+stage,i))
    return tasks
if __name__=='__main__':
    home=Path(sys.argv[1]).resolve();mode=sys.argv[2]
    if sys.flags.optimize or home.is_relative_to(BASE):raise ValueError('Enable checks and use separate output folder')
    assert mode in ['tests','smoke','full']
    os.environ.update(PYTHONHASHSEED=str(cfg['seed']),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
        OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    log=home/'logs'/'length_effect';log.mkdir(exist_ok=True,parents=True)
    if mode!='tests':job(home,'pilot',1)
    if mode=='full':
        jobs=tighten(home,['integral','length'])+[(stage,i)for stage in ['stiffness','mass','area']for i in range(len(cfg['tip_projection_m']))]
        with ThreadPoolExecutor(max_workers=max(1,min(len(jobs),int(os.environ.get('BLADE_WORKERS','3')))))as pool:
            list(pool.map(lambda z:job(home,*z),jobs))
            list(pool.map(lambda z:job(home,*z),tighten(home,['stiffness','mass','area'])))
    print('Length controls',mode,'finished',flush=True)

