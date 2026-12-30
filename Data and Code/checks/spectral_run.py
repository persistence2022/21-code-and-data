from pathlib import Path
import argparse
import json
import tempfile
import shutil
import os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from demand_scan import BASE,identity,sha,digest,cached
from spectral_angles import require
from spectral_search import OPTIONS,TOL,run_block
from spectral_stationary import validate,read
from spectral_review import collect,save_results

HERE=Path(__file__).resolve().parent
ARCHIVE=BASE.parent/'spectral'

def files(folder):
    return {p.relative_to(folder).as_posix():sha(p) for p in sorted(folder.rglob('*'))if p.is_file()}

def signature(data,source):
    packages=('spectral_angles.py','spectral_search.py','spectral_stationary.py','spectral_review.py',
              'spectral_run.py','spectral_split.py')
    keys={s:sha(HERE/s) for s in packages}
    keys.update({p.name:sha(p)for p in sorted(Path(BASE.parent/'checks').glob('demand_*.py'))})
    return {'inputs':identity(data,'full'),'programs':keys,'demand':digest(files(source)),
            'settings':digest([OPTIONS,TOL])}

def checkpoint(job):
    data,root,t,meta=job
    stage=root/('strain'+str(t))
    key=digest([meta,t])
    if stage.exists():
        require(stage.resolve()==stage and cached(stage,key), 'Incompatible spectral checkpoint')
        print('Reusing checked block',t,flush=True)
        return stage/'data'
    with tempfile.TemporaryDirectory(dir=root)as tmp:
        place=Path(tmp)/'block'
        run_block(data,t,place/'data')
        record=dict(signature=key,dependencies=meta,outputs=files(place))
        (place/'complete.json').write_text(json.dumps(record,sort_keys=True,indent=2),encoding='utf8')
        require(cached(place,key),'Invalid completed block')
        place.rename(stage)
    return stage/'data'

def equal_files(a,b):
    first=files(a)
    second=files(b)
    require(set(first)==set(second),('Different spectral file sets',sorted(set(first)^set(second))[:3]))
    for name,value in first.items():
        if value==second[name]:continue
        if name.endswith('.npz'):
            with np.load(a/name,allow_pickle=False)as x,np.load(b/name,allow_pickle=False)as y:
                require(set(x.files)==set(y.files) and all(np.array_equal(x[z],y[z]) for z in x.files),
                        ('Different spectral bound arrays',name))
        else:
            raise ArithmeticError('Changed spectral result '+name)
    print('Matching spectral files',len(first),flush=True)

def audit(path,source,repeat=True):
    ans=collect(source,[path/'strain100',path/'strain500'])
    require([len(ans[k])for k in ('comparison','outcome','overlap')]==[5544,36,144],'Peak pairing counts')
    with tempfile.TemporaryDirectory()as tmp:
        trial=Path(tmp)
        save_results(trial,ans)
        for stem in ans:
            name=stem+'.csv'
            require(sha(trial/name)==sha(path/name),('Regenerated summary',name))
        if repeat:
            validate(source,trial/'independent')
            equal_files(trial/'independent',path/'independent')
    print('Reviewed 72 full and 16 split trees with 11088 and 2464 peaks',flush=True)

def build(work,data,source,workers=2):
    dest=work/'spectral'
    require(not dest.exists() and not dest.is_symlink(),'Existing spectral study')
    cache=work/'spectral_cache'
    require(cache.resolve()==cache and not cache.is_symlink(),'Redirected spectral cache')
    cache.mkdir(exist_ok=True)
    meta=signature(data,source)
    jobs=[(data,cache,t,meta)for t in (100,500)]
    with tempfile.TemporaryDirectory(dir=work)as tmp:
        out=Path(tmp)/'study'
        out.mkdir()
        if workers>1:
            with ProcessPoolExecutor(max_workers=2)as pool:
                paths=list(pool.map(checkpoint,jobs))
        else:
            paths=list(map(checkpoint,jobs))
        for t,p in zip((100,500),paths,strict=True):
            shutil.copytree(p,out/('strain'+str(t)))
        validate(source,out/'independent')
        results=collect(source,[out/'strain100',out/'strain500'])
        save_results(out,results)
        audit(out,source,False)
        require(meta==signature(data,source),'Spectral dependencies changed')
        out.rename(dest)
    print('Spectral subset checks finished',flush=True)

def main():
    ap=argparse.ArgumentParser(description='Independent angular extrema and peak-frequency checks for all output subsets.')
    ap.add_argument('mode',choices=['build','compare','audit','replay','calculate'])
    ap.add_argument('--work',type=Path)
    ap.add_argument('--workers',type=int,default=2)
    args=ap.parse_args()
    if args.mode=='audit':
        return audit(ARCHIVE,BASE.parent/'demand')
    require(args.work is not None and args.workers>=1,'Target and worker count are required')
    w=args.work.resolve()
    for root in (HERE,BASE.parent):
        require(not w.is_relative_to(root)and not root.is_relative_to(w),'Choose separate output and input folders')
    w.mkdir(exist_ok=True,parents=True)
    if args.mode in ['calculate','replay']:
        source=BASE.parent/'demand'
        data=BASE
    else:
        from validation import project
        data=project(w)
        source=w/'demand'
    require(source.is_dir()and source.resolve()==source,'Missing response evidence')
    if args.mode=='compare':
        audit(w/'spectral',source)
    else:
        build(w,data,source,args.workers)
    if args.mode in ['compare','replay']:
        equal_files(ARCHIVE,w/'spectral')

if __name__=='__main__':
    main()
