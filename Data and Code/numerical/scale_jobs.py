from pathlib import Path
import time,os,subprocess,json,sys
from concurrent.futures import ThreadPoolExecutor
from balance_jobs import inputs,objid,files,stamp,sha,ROOT
from scale_window import name,FULL,PILOT,evaluate,unit

def run(home,w,workers,limited):
    log=w/'scale_log';tables=w/'scale_results'
    for path in [log,tables]:
        if not path.resolve().is_relative_to(w):raise ValueError(path)
        path.mkdir(parents=True,exist_ok=True)
    dep=inputs(home)
    dep['scripts']={s:sha(ROOT/s)for s in ['balance_static.py','balance_rotor.py','balance_jobs.py',
        'tangent_controls.py','peak_budget.py','scale_window.py','scale_jobs.py']}
    dep['threads']={v:os.environ.get(v)for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')}
    sid=objid(dep)
    (log/('inputs_'+sid+'.json')).write_text(json.dumps(dep,sort_keys=True,indent=1),'utf8')
    def compute(tag):
        target=tables/tag;meta=log/(tag+'.json');file=log/(tag+'.log')
        spec=PILOT if tag in ('unit','pilot')else next(t for t in FULL if name(t)==tag)
        p=spec[-1]
        upstream={}
        if p:
            b=w/'balance_results'/('n576_H8_T%d'%p)
            upstream=files(b)
            check=json.loads((w/'balance_log'/(b.name+'.json')).read_text('utf8'))
            if not upstream or upstream!=check['files']:raise ValueError('Unverified pair '+b.name)
        if tag!='unit':
            ref=w/'peak_results'/tag
            local=files(ref)
            checked=json.loads((w/'peak_log'/(tag+'.json')).read_text('utf8'))
            if not local or local!=checked['files']:raise ValueError('Unverified peak data '+tag)
            upstream=dict(balance=upstream,peak=local)
        key=objid([tag,sid,upstream])
        if meta.exists()and file.exists():
            cache=json.loads(meta.read_text('utf8'))
            if cache['key']==key and cache['files']and files(target)==cache['files']and sha(file)==cache['log']:
                print(stamp(),'Verified and resumed',tag,flush=True)
                return
        if files(target):raise ValueError('Changed inputs or incomplete outputs. Use a fresh workspace for '+str(target))
        start=stamp();clock=time.perf_counter()
        print(start,'Running',tag,flush=True)
        with file.open('w',encoding='utf8')as fp:
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'job',str(home),str(w),tag],
                    check=True,stdout=fp,stderr=subprocess.STDOUT)
        rec=dict(key=key,inputs=sid,upstream=upstream,start=start,finish=stamp(),
                elapsed=time.perf_counter()-clock,files=files(target),log=sha(file))
        tmp=meta.with_suffix('.part')
        tmp.write_text(json.dumps(rec,sort_keys=True,indent=1),'utf8');tmp.replace(meta)
        print(stamp(),'Finished',tag,round(rec['elapsed'],3),flush=True)
    compute('unit');compute('pilot')
    if limited:return
    with ThreadPoolExecutor(max_workers=min(3,max(1,workers)))as pool:
        list(pool.map(compute,[name(q)for q in FULL]))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Enable assertions')
    mode,a,b,tag=sys.argv[1:]
    home=Path(a).resolve();w=Path(b).resolve()
    if w.is_relative_to(ROOT)or ROOT.is_relative_to(w):raise ValueError(w)
    if mode in ('run','pilot'):
        run(home,w,int(tag),mode=='pilot')
    elif mode=='job':
        dest=w/'scale_results'/tag
        if tag=='unit':unit(dest)
        else:
            spec=PILOT if tag=='pilot'else next(t for t in FULL if name(t)==tag)
            evaluate(home,w,dest,spec)
    else:raise ValueError(mode)

