from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
import sys,time,subprocess,os,datetime,platform,json,hashlib
from importlib.metadata import version
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
STAGES=['tests','smoke','full']
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def clock():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
def inputs(home):
    files={f for name in ['config','input','src','guides','extension','verification','matching','acquisition','equal','distinction','fixed_anchors']
           for f in (ROOT/name).rglob('*') if f.is_file() and f.suffix in ('.m','.py','.json','.csv') and not f.name.startswith(('plot','verify'))}
    prev={home/'results'/'rotors.csv',home/'displacement'/'formal'/'designs.csv'}
    for i in ['15','30','45','60']:
        prev.update(home/'exact_control'/'length'/i/f for f in ['static.csv','geometry.csv'])
        prev.add(home/'equal_observations'/'refined'/i/'geometry.csv')
        prev.add(home/'exact_control'/'integral'/i/'optimum.csv')
        prev.add(home/('exact_control/length'if i!='60'else'length_effect/tight_length')/i/'optimum.csv')
    return dict(source={f.relative_to(ROOT).as_posix():sha(f)for f in sorted(files)},
        baseline={f.relative_to(home).as_posix():sha(f)for f in sorted(prev)},
        platform=_identity(platform.platform()),python=_identity(sys.version),versions={n:_identity(version(n))for n in ('scipy','numpy','pandas')})
def run(home,work):
    dest=work/'anchor_results'
    if work.resolve().is_relative_to(ROOT)or ROOT.is_relative_to(work.resolve()):raise ValueError('Use an isolated work directory')
    log=work/'logs'/'fixed_anchors'
    log.mkdir(parents=True,exist_ok=True)
    common=inputs(home)
    def invoke(program,task,subdirs,needs=()):
        pre={p:sha(dest/p)for p in needs}
        state=dict(**common,dependencies=pre,program=program,mode=task)
        key=hashlib.sha256(json.dumps(state,sort_keys=True).encode()).hexdigest()
        rec=log/(program+'_'+task+'.json')
        def outputs():
            return {f.relative_to(dest).as_posix():sha(f) for key0 in subdirs for f in sorted((dest/key0).rglob('*.csv'))}
        if rec.is_file():
            old=json.loads(rec.read_text('utf8'))
            if old['key']==key and old['outputs']==outputs() and old['outputs']:
                print('Reused',rec.name,flush=True)
                return
        started=clock();t=time.monotonic()
        opts=[sys.executable,'-B',str(HERE/(program+'.py')),str(home),str(dest if program!='policy'else dest/subdirs[0]),task]
        print('Start',program,task,started,flush=True)
        subprocess.run(opts,check=True)
        end=clock()
        d=dict(started=started,ended=end,elapsed_s=time.monotonic()-t,outputs=outputs(),key=key,**state)
        if not d['outputs'] and task!='tests':raise RuntimeError('No outputs for '+rec.name)
        part=rec.with_suffix('.partial')
        part.write_text(json.dumps(d,ensure_ascii=False,indent=1)+'\n','utf8')
        part.replace(rec)
    invoke('evaluate','tests',['tests'])
    invoke('policy','tests',['policy_tests'])
    invoke('evaluate','smoke',['pilot'])
    invoke('locked','tests',['locked/tests'],['pilot/winner.csv'])
    invoke('locked','smoke',['locked/pilot','discrete/pilot'],['pilot/winner.csv'])
    invoke('policy','smoke',['policy_smoke'])
    invoke('policy','full',['policy'])
    invoke('evaluate','full',['selection','primary','refined','primary_tight','refined_tight'])
    invoke('locked','full',['locked/primary','locked/refined','discrete/refined','locked/primary_tight',
      'locked/refined_tight','discrete/refined_tight'],['selection/winner.csv'])
    print('Complete',clock(),flush=True)

if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError('Keep assertions enabled.')
    run(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())

