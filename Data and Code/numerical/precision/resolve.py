from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
import os,csv,sys,json,time,hashlib,platform,subprocess
from concurrent.futures import ThreadPoolExecutor
from importlib.metadata import version
HERE=Path(__file__).resolve().parent;BASE=HERE.parent
sys.path.insert(0,str(BASE/'acquisition'))
from run import hashfile,utc,cfg
RULE=dict(target_pct=cfg['peak_loss_pct'],margin_pp=.01,band=8.e-8,rectangle=1.e-6,anchor_order=10)
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
def required(stage,kind,name,rows):
    v=rows[2];line=RULE['target_pct'];r=RULE['margin_pp']
    a=100*(float(v['lower'])-1)
    b=100*(float(v['upper'])-1)
    return (a<=line+r and b>=line-r)or(kind=='common'and name=='stations'and stage=='refined')
def process(home,stage,kind,name):
    from decision import Bound,assemble,sr,dump,shared_configuration
    path=home/'acquisition_results'/stage/kind/name
    out=home/'precision_results'/stage/kind/name
    out.mkdir(parents=True,exist_ok=True)
    p=sr.params(home,5)
    shared_configuration(p)
    pair,evidence=assemble(name,stage,kind)
    prior=read(path/'contact.csv')[0]
    assert abs(evidence['critical_pct']-float(prior['critical_pct']))<1.e-12
    first=read(path/'optimum.csv')
    opt=Bound(p,pair,evidence['N'],False)


    from measurement import mm
    opt.system=mm.setup(pair,p,evidence['N'],order=RULE['anchor_order'])
    opt.cut_tol=RULE['rectangle'];opt.tol=RULE['band']
    for i,s in enumerate(first):opt.bound(i,[float(s['k_kNm']),float(s['d_kNsm'])])
    for owner in (0,1,2):
        for j in (0,1):opt.register(0,owner,j,opt.winners[owner])
    for i in range(3):
        x,y=opt.estimates[i]
        assert max(x,float(first[i]['lower']))<=min(y,float(first[i]['upper']))
    dump(out,'bands',opt.bands)
    dump(out,'witnesses',opt.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(out,'boxes',opt.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(out,'moves',opt.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(out,'optimum',opt.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(out,'transfer',opt.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    print('Loss at first contact (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1))
def job(home,stage,kind,name):
    log=home/'logs'/'acquisition'
    stem=stage+'_'+kind+'_'+name
    result=home/'precision_results'/stage/kind/name
    note=log/('precision_'+stem+'.json')
    previous=log/(stem+'.json')
    parent=home/'acquisition_results'/stage/kind/name
    inputs=[parent/'optimum.csv',parent/'contact.csv']
    upstream=json.loads(previous.read_text('utf8'))
    sig={**upstream['signature'],'rule':RULE,'resolver':hashfile(Path(__file__)),
          'job':upstream['key'],'parents':{p.relative_to(home).as_posix():hashfile(p)for p in inputs},
          'run_python':_identity(sys.version),'run_platform':_identity(platform.platform()),
          'run_packages':{p:_identity(version(p)) for p in ['numpy','scipy','pandas']}}
    for k,v in sig['sources'].items():assert hashfile(BASE/k)==v
    for k,v in sig['inputs'].items():assert hashfile(home/k)==v
    for p in inputs:assert upstream['outputs'][p.name]==hashfile(p)
    token=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
    def outputs():return {p.name:hashfile(p)for p in sorted(result.glob('*.csv'))}
    if note.is_file():
        old=json.loads(note.read_text('utf8'))
        if old['key']==token and old['outputs']==outputs() and len(old['outputs'])==6:
            print('Verified precision job',stem,flush=True);return
    start=utc();t=time.monotonic()
    print(start,'Resolving',stem,flush=True)
    with note.with_suffix('.log').open('w',encoding='utf8')as fp:
        subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),str(home),'solve',stage,kind,name],
               stdout=fp,stderr=subprocess.STDOUT,check=True,cwd=HERE)
    values=outputs();assert len(values)==6
    report=dict(signature=sig,key=token,outputs=values,elapsed_s=time.monotonic()-t,started=start,ended=utc())
    temp=note.with_suffix('.pending')
    temp.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    temp.replace(note)
    print(report['ended'],stem,'finished',round(report['elapsed_s'],2),'s',flush=True)
if __name__=='__main__':
    home=Path(sys.argv[1]).resolve()
    if sys.flags.optimize or home.is_relative_to(BASE):raise ValueError('Enable checks and separate the run folder')
    os.environ.update(PYTHONHASHSEED=str(cfg['seed']),OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
        OMP_NUM_THREADS='1',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    if len(sys.argv)>2 and sys.argv[2]=='solve':
        process(home,*sys.argv[3:])
    else:
        records=[]
        for p in sorted((home/'acquisition_results').glob('*/*/*/optimum.csv')):
            stage,kind,name=p.parts[-4:-1]
            if stage=='pilot':continue
            if required(stage,kind,name,read(p)):records.append((stage,kind,name))
        assert len(records)>0
        with ThreadPoolExecutor(max_workers=max(1,min(len(records),int(os.environ.get('BLADE_WORKERS','3')))))as pool:
            list(pool.map(lambda task:job(home,*task),records))
        print(len(records),'near-reference comparisons complete.')

