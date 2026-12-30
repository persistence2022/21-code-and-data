from pathlib import Path
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import shutil
import tempfile
from demand_scan import BASE, sha, digest, cached
from spectral_run import files, equal_files
from spectral_stationary import write, read
from spectral_angles import require
from frequency_conditions import MESHES, STRAINS, all_inputs
from frequency_run import dependencies
from frequency_refine import compute, review, reference, PHASES, MODES, WIDTH

HERE=Path(__file__).resolve().parent
ARCHIVE=BASE.parent/'peak_position'


def sign(data, source, work):
    return dict(upstream=dependencies(data,source), location=digest(files(work/'carrier')),
                programs={s:sha(HERE/s)for s in ('frequency_refine.py','frequency_finish.py')},
                controls=[PHASES,MODES,WIDTH])


def solve(task):
    data,source,cache,n,t,deps=task
    dest=cache/f'case_{n}_{t}'
    key=digest([deps,n,t])
    if dest.exists():
        require(dest.resolve()==dest and cached(dest,key),'Incomplete or changed peak position checkpoint')
        print('Checked locations',n,t,flush=True)
        return dest
    with tempfile.TemporaryDirectory(dir=cache)as tmp:
        sub=Path(tmp)/'checkpoint'
        compute(data,all_inputs(source),n,t,reference(source),sub/'data')
        payload=dict(signature=key,dependencies=deps,outputs=files(sub))
        (sub/'complete.json').write_text(json.dumps(payload,indent=2,sort_keys=True),encoding='utf8')
        require(cached(sub,key),'Invalid peak checkpoint')
        sub.rename(dest)
    return dest


def combine(source, work, out):
    rows=review(all_inputs(source),work,out,reference(source))
    meta={(r['P'],r['mask']):r for r in read(work/'carrier/classified.csv') if r['area']=='hull'}
    require(len(meta)==14376 and all(meta[r['P'],str(r['mask'])]['status']==r['old']for r in rows),
            'Agreement on original carrier bands')
    print('Restricted L3 comparisons',Counter((r['old'],r['status'])for r in rows),flush=True)
    return rows


def run(data,source,w,workers):
    cache=w/'position_cache'
    target=w/'peak_position'
    require(cache.resolve()==cache and not target.exists() and not target.is_symlink(),'Fresh location output')
    cache.mkdir(exist_ok=True)
    deps=sign(data,source,w)
    jobs=[(data,source,cache,n,t,deps)for n in MESHES for t in STRAINS]
    if workers>1:
        with ProcessPoolExecutor(max_workers=min(3,workers))as pool:
            refs=list(pool.map(solve,jobs))
    else:refs=list(map(solve,jobs))
    with tempfile.TemporaryDirectory(dir=w)as tmp:
        out=Path(tmp)/'fine'
        for p in refs:shutil.copytree(p/'data',out/p.name)
        write(out/'between.csv',combine(source,w,out))
        require(sign(data,source,w)==deps,'Changed peak position inputs')
        out.rename(target)


def check(source, w):
    out=w/'peak_position'
    with tempfile.TemporaryDirectory()as tmp:
        f=Path(tmp)/'between.csv'
        write(f,combine(source,w,out))
        require(sha(f)==sha(out/f.name),'Changed intervening frequencies')


def main():
    p=argparse.ArgumentParser(description='Follow up outer-hull reversals by refining the unmasked peak locations.')
    p.add_argument('mode',choices=['audit','compare','build','replay','calculate'])
    p.add_argument('--work',type=Path)
    p.add_argument('--workers',type=int,default=2)
    args=p.parse_args()
    if args.mode=='audit':
        return check(BASE.parent,BASE.parent)
    require(args.work and args.work.resolve()==args.work.absolute() and args.workers>=1,'Working folder')
    w=args.work.resolve()
    require(not w.is_relative_to(BASE.parent)and not BASE.parent.is_relative_to(w),'Separate folder')
    require((w/'carrier').is_dir()and(w/'carrier').resolve()==w/'carrier','Missing broad comparison')
    if args.mode in ('build','compare'):
        from validation import project
        data,source=project(w),w
    else:
        data,source=BASE,BASE.parent
    if args.mode=='compare':
        require((w/'peak_position').is_dir()and(w/'peak_position').resolve()==w/'peak_position',
                'Missing refinement')
        check(source,w)
    else:
        run(data,source,w,args.workers)
    if args.mode in ('compare','replay'):
        equal_files(ARCHIVE,w/'peak_position')


if __name__=='__main__':
    main()

