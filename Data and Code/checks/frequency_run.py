from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import shutil
import tempfile
from spectral_run import signature, files, equal_files
from spectral_angles import require
from spectral_stationary import write
from demand_scan import BASE, digest, sha, cached
from frequency_span import test, GRID, MARGIN, LIMIT
from frequency_conditions import all_inputs, block, MESHES, STRAINS
from frequency_verify import check, summarize

HERE = Path(__file__).resolve().parent
ARCHIVE = BASE.parent/'carrier'


def dependencies(data, source):
    return dict(inputs=signature(data,source/'demand'),
                program={f:sha(HERE/f)for f in ('frequency_span.py','frequency_conditions.py',
                          'frequency_verify.py','frequency_run.py')},
                selection=sha(BASE.parent/'checks'/'spectral_order.py'),
                study=[sha(source/n)for n in ('spectral/comparison.csv','common_orders/paired.csv')],
                controls=digest([GRID,MARGIN,LIMIT,MESHES,STRAINS]))


def one(task):
    data,source,cache,n,t,deps = task
    folder = cache/f'case_{n}_{t}'
    mark = digest([deps,n,t])
    if folder.exists():
        require(folder.resolve()==folder and cached(folder,mark),'Incompatible carrier checkpoint')
        print('Reused checked carrier cells',n,t,flush=True)
        return folder
    cases = all_inputs(source)
    with tempfile.TemporaryDirectory(dir=cache)as tmp:
        sub = Path(tmp)/'block'
        block(data,cases,n,t,sub/'data')
        doc = dict(signature=mark,dependencies=deps,outputs=files(sub))
        (sub/'complete.json').write_text(json.dumps(doc,indent=2,sort_keys=True),encoding='utf8')
        require(cached(sub,mark),'Invalid carrier checkpoint')
        sub.rename(folder)
    return folder


def calculate(work,data,source,workers):
    target=work/'carrier'
    cache=work/'carrier_cache'
    require(not target.exists()and not target.is_symlink()and cache.resolve()==cache,'Fresh carrier folder')
    cache.mkdir(exist_ok=True)
    deps=dependencies(data,source)
    tasks=[(data,source,cache,n,t,deps)for n in MESHES for t in STRAINS]
    if workers>1:
        with ProcessPoolExecutor(max_workers=min(workers,3))as pool:
            refs=list(pool.map(one,tasks))
    else:
        refs=list(map(one,tasks))
    with tempfile.TemporaryDirectory(dir=work)as tmp:
        out=Path(tmp)/'frequency'
        for folder in refs:
            shutil.copytree(folder/'data',out/folder.name)
        for label,records in summarize(source,out).items():
            write(out/(label+'.csv'),records)
        require(deps==dependencies(data,source),'Carrier inputs changed')
        out.rename(target)


def main():
    p=argparse.ArgumentParser(description='Recompute robustness to using any admissible pair of peak locations.')
    p.add_argument('mode',choices=['audit','compare','build','replay','calculate'])
    p.add_argument('--work',type=Path)
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    test()
    if args.mode=='audit':
        return check(BASE.parent,ARCHIVE)
    require(args.work and args.work.resolve()==args.work.absolute() and args.workers>=1,'Working folder')
    w=args.work.resolve()
    require(not w.is_relative_to(BASE.parent)and not BASE.parent.is_relative_to(w),'Separate folder')
    w.mkdir(exist_ok=True,parents=True)
    if args.mode in ('build','compare'):
        from validation import project
        data,source=project(w),w
    else:
        data,source=BASE,BASE.parent
    require(all((source/n).is_dir()and(source/n).resolve()==source/n
                for n in ('demand','spectral','common_orders')),'Upstream evidence')
    if args.mode=='compare':
        require((w/'carrier').is_dir()and(w/'carrier').resolve()==w/'carrier','Missing common-frequency study')
        check(source,w/'carrier')
    else:
        calculate(w,data,source,args.workers)
    if args.mode in ('compare','replay'):
        equal_files(ARCHIVE,w/'carrier')


if __name__=='__main__':
    main()

