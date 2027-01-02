import os
import sys
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import tempfile
import time

for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
sys.dont_write_bytecode=True
from proofs import *

def tasks(root, workers, items, fn):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        pending=[pool.submit(fn,root,*args) for args in items]
        return [t.result() for t in pending]

def evaluate_and_check(root,n,tag):
    folder=Path(root)/str(n)
    evaluate(n//48,tag,root)
    witness(root,n,tag)

def collect(root,target):
    import shutil
    grids=[str(d*48) for d,H in GRIDS]
    target=Path(target)
    target.mkdir(exist_ok=True)
    for field in ('reference','witness','nominal','bounds','channels','blocks','direct','storage'):
        files=[Path(root)/n/(t+'_'+field+'.csv') for n in grids for t in ('nodal','curvature')]
        if field=='storage':
            files=[Path(root)/n/'storage.csv' for n in grids]
        records=[r for f in files for r in load(f)]
        write_csv(target, 'summary' if field=='bounds' else field, records)
    for field in ('lower','cuts'):
        shutil.copyfile(Path(root)/(field+'.csv'),target/(field+'.csv'))

def prove(root,workers):
    args=[((576,'curvature'),(2304,'nodal'),b) for b in (53,54)]
    groups=tasks(root,workers,args,lower)
    for field,parts in zip(('lower','cuts'),zip(*groups)):
        write_csv(root,field,[row for rows in parts for row in rows])

def run(root,target,workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        completed=[pool.submit(assemble,n,root) for n,H in reversed(GRIDS)]
        for r in completed:r.result()
    grids=[(48*n,) for n,h in GRIDS]
    tasks(root,workers,[(n,t) for n, in grids for t in ('nodal','curvature')],evaluate_and_check)
    tasks(root,workers,grids,check_grid)
    prove(root,workers)
    collect(root,target)

if __name__=='__main__':
    destination=Path(sys.argv[1]).resolve()
    if destination.exists() and any(destination.iterdir()):
        raise ValueError('Use an empty output directory')
    threads=int(os.environ.get('ROTOR_JOBS','1'))
    with tempfile.TemporaryDirectory() as tmp:
        run(tmp,destination,threads)
