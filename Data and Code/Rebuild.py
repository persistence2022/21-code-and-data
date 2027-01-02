from pathlib import Path
import argparse
import csv
import json
import os
import shutil
import subprocess
import sys
from Vector_check import compare,rawhash,preserve_spacing

base=Path(__file__).resolve().parent
source=base/'numerical'
art=base.parent/'Figures'
if (art/'Supplementary_Information').is_dir():
    art=art/'Supplementary_Information'
rules=json.loads((base/'Drawing.json').read_text(encoding='utf-8'))

def check(condition,label):
    if not condition:
        raise ValueError(str(label))

def place(work):
    for target,item in rules['inputs'].items():
        src=base/item
        dst=work/target
        check((base.resolve() in src.resolve().parents) and (work in dst.resolve().parents),item)
        dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dst)
    (work/'run/logs').mkdir(exist_ok=True)
    (work/'scratch').mkdir(exist_ok=True)

def run(work):
    env=dict(os.environ,OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
             PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',MPLCONFIGDIR=str(work/'scratch'/'mpl'),
             TEMP=str(work/'scratch'),TMP=str(work/'scratch'),TMPDIR=str(work/'scratch'))
    for program in rules['programs']:
        f=base/program[0]
        args=[str(work/q[1:]) if q.startswith('!') else q for q in program[1:]]
        check(base in f.resolve().parents and f.suffix=='.py',f)
        script="from exchange_figure import render;from pathlib import Path;import sys;render(Path(sys.argv[1]),Path(sys.argv[2]))"
        cmd=[sys.executable,'-B','-X','utf8']
        if f.name=='exchange_figure.py':
            cmd+=['-c',script,str(base/'observations'),str(work/'figures/Figure_S64')]
            parent=f.parent
        else:
            cmd+=[str(f),*args]
            parent=source
        print('Running',program[0],flush=True)
        with (work/'scratch'/('-'.join(f.relative_to(base).parts)+'.log')).open('wb')as log:
            subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,cwd=parent,check=True)

def compare_notes(work):
    for stem in ('numerical/paper_tables/study_tables.json','decision_table/Table_S16.json','decision_table/Table_S17.json'):
        expected=base/stem
        actual=work/stem.removeprefix('numerical/')
        check(rawhash(actual)==rawhash(expected),stem)
    print('Checked tabulated values, source records, headings and notes.')

def finish(work):
    compare_notes(work)
    out=work/'Supplement'
    result=[]
    for name,folder in rules['outputs']:
        d=out/'Figures'/name
        d.mkdir(parents=True,exist_ok=True)
        for ext in ('.svg','.pdf','.emf'):
            raw,=(work/folder).glob('*'+ext)
            dest=d/(name+ext)
            shutil.copyfile(raw,dest)
            preserve_spacing(dest)
            reference=art/name/dest.name
            status,difference=compare(reference,dest)
            result.append([name,ext,status,difference,rawhash(dest)])
    check(len(result)==225,'Quantitative drawing count')
    for n in (8,38):
        name='Figure_S'+str(n)
        shutil.copytree(art/name,out/'Figures'/name)
        for ext in ('.pptx','.pdf','.emf','.svg'):
            a=art/name/(name+ext)
            check(rawhash(a)==rawhash(out/'Figures'/name/a.name),a)
            result.append([name,ext,'native illustration retained',0,rawhash(a)])
    (out/'Tables').mkdir()
    for n in range(1,24):
        key='Table_S'+str(n)
        src=work/('paper_tables' if n<=15 else 'decision_table')/(key+'.csv')
        status,difference=compare(base.parent/'Tables'/src.name,src)
        shutil.copyfile(src,out/'Tables'/src.name)
        result.append([key,'.csv',status,difference,rawhash(src)])
    with (work/'Comparison.csv').open('w',encoding='utf-8-sig',newline='')as file:
        writer=csv.writer(file)
        writer.writerow(['Object','Format','Comparison','Device records','SHA256'])
        writer.writerows(result)
    print('Reconstructed 75 numerical figures and 23 tables. Retained 2 editable illustrations.')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep Python assertions enabled')
    parser=argparse.ArgumentParser(description='Reconstruct the quantitative plates and the unformatted tables from the numerical records.')
    parser.add_argument('--work',type=Path,required=True)
    target=parser.parse_args().work.resolve()
    check(os.name=='nt','The EMF exporter requires Windows')
    check(not target.is_relative_to(base.parent) and not base.parent.is_relative_to(target),'Use a separate work folder')
    target.mkdir(exist_ok=True,parents=True)
    check(not list(target.iterdir()),'Use an empty work folder')
    place(target)
    run(target)
    finish(target)
