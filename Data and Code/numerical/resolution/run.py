from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from importlib.metadata import version
import os,sys,hashlib,json,csv,time,platform,datetime,subprocess,argparse
HERE=Path(__file__).resolve().parent
CODE=HERE.parent
def digest(f):
    with f.open('rb')as stream:return hashlib.file_digest(stream,'sha256').hexdigest()

def signature(d):return hashlib.sha256(json.dumps(d,sort_keys=True).encode('utf8')).hexdigest()
def clock():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def listdigests(root):return {p.relative_to(root).as_posix():digest(p)for p in sorted(root.rglob('*.csv'))}
def source(home,post):
    scripts=[f for d in ['src','matching','acquisition','fixed_anchors','extension','guides','distinction','equal','verification','config','input','resolution']
        for f in sorted((CODE/d).rglob('*'))if f.suffix in ['.py','.m','.csv','.json'] and not f.name.startswith('plot')]
    fields=[f for d in ['guided_routes','acquisition_results','anchor_results','precision_results','equal_observations','exact_control','length_effect']
            for f in sorted((home/d).rglob('*.csv'))if f.stem in ['geometry','device','transfer','winner','station','checks','sensor','optimum','calibration']]
    fields+=[home/'results'/'rotors.csv']
    return dict(source={f.relative_to(CODE).as_posix():digest(f)for f in scripts},
        input={f.relative_to(home).as_posix():digest(f)for f in fields},
        periodic=digest(post/'periodic/full/checks.csv'),python=_identity(sys.version),
        platform=_identity(platform.platform()),cpu=platform.processor(),seed=215021,threads=1,
        versions={k:_identity(version(k))for k in ['scipy','numpy','pandas','matplotlib']})

def run(home,post,w,workers):
    if sys.flags.optimize or workers<1:raise ValueError('Enable assertions and request a positive worker count')
    home=home.resolve();post=post.resolve();w=w.resolve()
    if w.is_relative_to(CODE) or CODE.is_relative_to(w):raise ValueError('Use an isolated workspace')
    out=w/'resolution_results';log=w/'resolution_log';temp=w/'temporary'
    for folder in (out,log,temp):
        if not folder.resolve().is_relative_to(w):raise ValueError(folder)
        folder.mkdir(parents=True,exist_ok=True)
    os.environ.update(OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',
        PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',PYTHONHASHSEED='215021',MPLCONFIGDIR=str(temp/'mpl'),
        TMPDIR=str(temp),TMP=str(temp),TEMP=str(temp))
    meta=source(home,post)
    common=signature(meta);start=tic=time.monotonic()
    (log/('inputs_'+common+'.json')).write_text(json.dumps(meta,indent=1,sort_keys=True),'utf8')
    def call(program,name,pattern,needs=()):
        nonlocal tic
        dest=out/name
        path=log/(name.replace('/','_')+'.json')
        args=[x if x!='DEST'else dest for x in pattern]
        dep={key:signature(listdigests(out/key))for key in needs}
        state=dict(common=common,program=program,name=name,dependencies=dep,
                   command=[str(x)for x in pattern if not isinstance(x,Path)])
        key=signature(state)
        if path.is_file():
            old=json.loads(path.read_text('utf8'))
            if old['key']==key and old['outputs'] and old['outputs']==listdigests(dest):
                print('Reused after verification',name,flush=True)
                return
        stamp=clock()
        line=[sys.executable,'-B',str(HERE/(program+'.py')),*map(str,args)]
        logfile=path.with_suffix('.log')
        print(stamp,program,name,flush=True)
        tic=time.monotonic()
        with logfile.open('w',encoding='utf8') as logstream:
            subprocess.run(line,check=True,stdout=logstream,stderr=subprocess.STDOUT)
        outputs=listdigests(dest)
        if not outputs:raise ArithmeticError('No CSV files for '+name)
        info=dict(key=key,outputs=outputs,**state,started=stamp,ended=clock(),seconds=time.monotonic()-tic,log_sha=digest(logfile))
        part=path.with_suffix('.part')
        part.write_text(json.dumps(info,sort_keys=True,indent=1),'utf8')
        part.replace(path)

    call('module_tests','tests/identities',['DEST'])
    call('test_cache','tests/cache',[home,'DEST'])
    call('operator_check','tests/operators',[home,'DEST'])
    call('factorized','tests/factors',[home,'DEST'])
    call('preload','tests/length',[home,'DEST','--tests'])
    for pilot in (True,False):
        base='pilot/'if pilot else''
        tag=['--small']if pilot else []
        call('geometry_test',base+'geometry',[home,'DEST',*tag])
        call('reference',base+'readout',[home,'DEST',*tag])
        call('points',base+'verification',[home,post,'DEST',workers,*tag])
        call('switches',base+'coupling',[home,'DEST',workers,*tag])
        call('transport',base+'transfer',[home,out/(base+'coupling'),'DEST',workers,*tag],[base+'coupling'])
        call('decomposition',base+'ports',[home,'DEST',workers,*tag])
        call('speed',base+'speed',[home,'DEST',workers,*tag])
        call('preload',base+'preload',[home,'DEST',workers,*tag])
    call('audit_fields','fields',[home,post,out],['verification'])
    if source(home,post)!=meta:raise RuntimeError('Inputs changed during execution. Recheck affected branches.')
    print('Full additional analysis',clock(),'s',time.monotonic()-start,flush=True)

if __name__=='__main__':
    run(*map(Path,sys.argv[1:4]),int(sys.argv[4]))

