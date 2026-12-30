from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import os
for var in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS']:
    os.environ[var]='1'
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import argparse,sys,json,hashlib,platform,time
from cross_grid import unit,solve,LABELS,FORMAL,read,write,sha,stamp,need
from cross_validate import assemble,review,confirm,support
from cross_replay import create_files
ROOT=Path(__file__).resolve().parent
def compute(w,label):
    out=w/'cross_results'
    solve(w,out,label)
    review(w,out,label)
    create_files(w,out,w/'temporary'/'cross_reassembly',label)
    support(w,out,label)
def inventory(path):
    return {p.relative_to(path).as_posix():sha(p)for p in sorted(path.rglob('*.csv'))}
def signature(w):
    a={}

    for folder in ('input','config'):
        for f in sorted((ROOT/folder).rglob('*')):
            if f.is_file():a[f.relative_to(ROOT).as_posix()]=sha(f)
    for f in sorted(ROOT.rglob('*.py')):
        if f.relative_to(ROOT).parts[0]!='plots':a[f.relative_to(ROOT).as_posix()]=sha(f)
    return a
def parents(w):
    home=w if w==ROOT else w/'run'
    data=[]
    for tag in LABELS:
        for folder,files in [
                ('peak','denominators'),('sharpen','comparison'),('border','comparison optimum'),
                ('radius','comparison stationary geometry reassembled device spectrum length_checks metric fourier slabs interior transfer'),
                ('mesh','path_Q geometry reassembled device spectrum length_checks metric fourier slabs interior transfer')]:
            for k in files.split():data.append((w,folder+'_results/'+tag+'/'+k+'.csv'))
    for f in ['results/rotors.csv','anchor_results/locked/refined/geometry.csv','anchor_results/selection/winner.csv']:
        data.append((home,f))
    for l in ('100','500'):
        data.extend((w,x.relative_to(w).as_posix())for x in sorted((w/'balance_results'/('n576_H8_T'+l)).glob('*.csv')))
    return {p:sha(base/p)for base,p in data}
def receipt(w,save=False):
    import numpy,scipy
    root=w/'cross_results'
    f=root/'inputs.json'
    q={'source':signature(w),'upstream':parents(w),'files':inventory(root)}
    env={'python':_identity(platform.python_version()),'numpy':_identity(numpy.__version__),'scipy':_identity(scipy.__version__)}
    if save:
        f.write_text(json.dumps(dict(q,versions=env),sort_keys=True,ensure_ascii=False,indent=1)+'\n','utf8')
    if w==ROOT:
        expected=json.loads((root/'dependencies.json').read_text('utf8'))
        need(expected==q,'Cross-grid dependency graph')
        return
    r=json.loads(f.read_text('utf8'))
    need(all(q[k]==r[k]for k in q)and set(q)|{'versions'}==set(r),'Cross-grid run receipt')
    print('Cross-grid case inputs, outputs and versions',len(q['upstream']),len(q['files']),r['versions'],flush=True)
def main():
    parser=argparse.ArgumentParser(description='Compare peak tolerance with one shared command across meshes.')
    parser.add_argument('action',choices=['unit','audit','run','compare'])
    parser.add_argument('work',type=Path,nargs='?')
    parser.add_argument('--workers',type=int,default=1)
    a=parser.parse_args()
    if a.action=='unit':unit();return
    if a.action=='audit':
        receipt(ROOT)
        confirm(ROOT,ROOT/'cross_results')
        return
    need(a.work is not None and a.workers>=1,'Specify external work path and positive workers')
    w=a.work.resolve();dest=w/'cross_results'
    need(w.is_dir()and not w.is_relative_to(ROOT)and not ROOT.is_relative_to(w)and
         dest.resolve().is_relative_to(w)and (w/'temporary').resolve().is_relative_to(w),'Work outside archive')
    if a.action=='compare':
        receipt(ROOT);receipt(w)
        confirm(w,dest)
        need(inventory(ROOT/'cross_results')==inventory(dest),'Cross-grid differences')
        return
    need(not dest.exists()or not any(dest.iterdir()),'Use a fresh result directory')
    print(stamp(),'Begin cross-grid checks',flush=True)
    unit()
    compute(w,'pilot')
    if a.workers>1:
        with ProcessPoolExecutor(max_workers=min(3,a.workers))as pool:
            jobs=[pool.submit(compute,w,t)for t in FORMAL]
            for job in jobs:job.result()
    else:
        for label in FORMAL:compute(w,label)
    assemble(w,dest,True)
    confirm(w,dest)
    receipt(w,True)
    print(stamp(),'Checks complete',flush=True)
if __name__=='__main__':main()

