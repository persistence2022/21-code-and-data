from pathlib import Path
import os
import sys
import subprocess
import hashlib
import csv

if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable Python assertions.')
    root=Path(__file__).resolve().parent
    with (root/'Files.csv').open('r',encoding='utf-8-sig',newline='')as f:
        for r in csv.DictReader(f):
            p=(root.parent/r['file']).resolve()
            if not p.is_relative_to(root.parent) or hashlib.sha256(p.read_bytes()).hexdigest()!=r['sha256']:
                raise ValueError('Check '+r['file'])
    env=dict(os.environ)
    for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[key]='1'
    env['PYTHONHASHSEED']='216021'
    env['MPLBACKEND']='Agg'
    for entry in ['Station','Targets','Delivery','Contrasts']+['Figure_'+str(i) for i in range(13,19)]:
        subprocess.run([sys.executable,'-X','utf8','-B',str(root/(entry+'.py'))],check=True,env=env)

