import argparse
import json
import tempfile
import shutil
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from demand_scan import BASE,cached,digest,sha
from spectral_stationary import write
from spectral_run import signature,files,equal_files
from spectral_order import run_grid,summary,MESHES,SIZE,SHARED,LEVELS,PROBES
from spectral_angles import require

HERE=Path(__file__).resolve().parent
ARCHIVE=BASE.parent/'common_orders'

def identity(data,source,study):
    code={z:sha(HERE/z) for z in ('spectral_order.py','spectral_convergence.py')}
    return dict(source=signature(data,source),reference=sha(study/'comparison.csv'),extra=code,
                design=digest([MESHES,LEVELS,PROBES,SIZE,SHARED]))

def compute(task):
    data,source,cache,n,t,deps=task
    tag=f'grid_{n}_{t}'
    key=digest([deps,n,t])
    path=cache/tag
    if path.exists():
        require(path.resolve()==path and cached(path,key),'Order comparison checkpoint mismatch')
        print('Reused verified signed-order results',tag,flush=True)
        return path
    with tempfile.TemporaryDirectory(dir=cache)as tmp:
        pack=Path(tmp)/'pack'
        run_grid(data,source,n,t,pack/'results')
        info=dict(signature=key,dependencies=deps,outputs=files(pack))
        (pack/'complete.json').write_text(json.dumps(info,sort_keys=True,indent=2),encoding='utf8')
        require(cached(pack,key),'Invalid signed-order checkpoint')
        pack.rename(path)
    return path

def assemble(work,data,source,study,workers):
    dest=work/'common_orders'
    cache=work/'common_cache'
    require(cache.resolve()==cache and not cache.is_symlink() and not dest.exists()and
            not dest.is_symlink(),'Use a fresh signed-order directory')
    cache.mkdir(exist_ok=True)
    deps=identity(data,source,study)
    jobs=[(data,source,cache,n,t,deps)for n in MESHES for t in (100,500)]
    with tempfile.TemporaryDirectory(dir=work)as tmp:
        block=Path(tmp)/'controls'
        block.mkdir()
        if workers==1:
            results=list(map(compute,jobs))
        else:
            with ProcessPoolExecutor(max_workers=min(workers,3))as pool:
                results=list(pool.map(compute,jobs))
        for path in results:shutil.copytree(path/'results',block/path.name)
        tables=summary(source,study,block,True)
        for label,items in tables.items():
            write(block/(label+'.csv'),items)
        require(deps==identity(data,source,study),'Changed sources during resolution study')
        block.rename(dest)

def audit(source,study,root):
    res=summary(source,study,root)
    with tempfile.TemporaryDirectory()as scratch:
        for label,items in res.items():
            f=Path(scratch)/(label+'.csv')
            write(f,items)
            require(sha(f)==sha(root/f.name),'Control summary mismatch')
    print('Checked the complete common-order comparisons',flush=True)

def main():
    ap=argparse.ArgumentParser(description='Recompute the common signed-order comparisons at fixed physical commands.')
    ap.add_argument('mode',choices=('calculate','replay','audit','build','compare'))
    ap.add_argument('--work',type=Path)
    ap.add_argument('--workers',type=int,default=2)
    cfg=ap.parse_args()
    if cfg.mode=='audit':
        return audit(BASE.parent/'demand',BASE.parent/'spectral',ARCHIVE)
    require(cfg.work is not None and cfg.work.resolve()==cfg.work.absolute()and cfg.workers>0,
            'Separate work area')
    w=cfg.work.resolve()
    require(not w.is_relative_to(BASE.parent)and not BASE.parent.is_relative_to(w),'Use a separate folder')
    w.mkdir(parents=True,exist_ok=True)
    if cfg.mode in ('replay','calculate'):
        source=BASE.parent/'demand'
        data=BASE
    else:
        from validation import project
        source=w/'demand'
        data=project(w)
    target=w/'common_orders'
    study=w/'spectral'
    require(all(f.is_dir()and f.resolve()==f for f in (source,study)),'Peak data required')
    if cfg.mode=='compare':
        require(target.is_dir()and target.resolve()==target,'Missing resolution study')
        audit(source,study,target)
    else:
        assemble(w,data,source,study,cfg.workers)
    if cfg.mode in ('replay','compare'):
        equal_files(ARCHIVE,target)
if __name__=='__main__':
    main()
