from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import hashlib,json,os,sys,platform,shutil
from importlib.metadata import version
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def filekey(f):
    with f.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()

def graph(matlab):
    code=('acquisition','distinction','equal','extension','fixed_anchors','guides','matching','precision','src','verification')
    files=[p for d in code for p in (ROOT/d).iterdir() if p.suffix in ('.py','.m','.json') and not p.name.startswith('plot')]
    files+=[p for d in ['input','config']for p in (ROOT/d).rglob('*') if p.is_file()]
    files+=[ROOT/f for f in ['study_guard.py','run_project.py','run_study.py','summarize.py']]
    binary=shutil.which(matlab)
    if not binary:raise FileNotFoundError(matlab)
    exe=Path(binary).resolve()
    info=exe.parent.parent/'VersionInfo.xml'
    return dict(sources={p.relative_to(ROOT).as_posix():filekey(p)for p in sorted(files)},
        matlab=filekey(exe),version_xml=filekey(info) if info.is_file()else None,
        python=_identity(sys.version),platform=_identity(platform.platform()),cpu=platform.processor(),
        dependencies={k:_identity(version(k))for k in ('numpy','scipy','pandas','matplotlib')},
        threads={k:os.getenv(k)for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')})

def guard(home,matlab,check=False):
    now=graph(matlab)
    path=home/'logs'/'source_graph.json'
    if path.exists():
        before=json.loads(path.read_text('utf8'))
        if before!=now:
            changed=sorted(k for k in now if before.get(k)!=now[k])
            raise ValueError('Changed computation graph '+str(changed)+'. Rebuild in an empty --work directory.')
    else:
        if check or (home.exists() and any(home.iterdir())):
            raise ValueError('Missing computation fingerprint. Use a fresh --work directory.')
        path.parent.mkdir(exist_ok=True,parents=True)
        with path.open('x',encoding='utf8')as fp:
            json.dump(now,fp,indent=1,sort_keys=True)
    key=filekey(path)
    os.environ['P21_SOURCE_GRAPH']=key
    return key
