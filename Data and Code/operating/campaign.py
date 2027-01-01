from pathlib import Path
import hashlib,os,sys,subprocess,json,platform,argparse
import numpy,scipy
B=Path(__file__).resolve().parent
C=B.parent
groups=[
 ('projection','reaction.py',[],['force_test','loads','governing']),
 ('objectives','decisions.py',[],['targets','cuts','target_bands','candidates']),
 ('inertance','joint.py',[],['joint','joint_channels','joint_slabs','joint_vertices','exclusions','support_pairs','tradeoffs']),
 ('periodic','stability.py',[],['stability'])]
for s in ('sector','local','equal','combined'):
    groups.append((s,'coherent.py',['--family',s],[s+x for x in ['_bands','_peaks','_limits']]))
groups.append(('allowances','sizing.py',[],['pure_limits','allocation','sizing']+[s+'_realization'for s in ('sector','local','equal','combined')]))
def digest(f):
    with f.open('rb')as a:return hashlib.file_digest(a,'sha256').hexdigest()
def inputs():
    roots=[C/i for i in ('numerical','checks','demand/primary','allowance')]
    paths=[f for r in roots for f in r.rglob('*')if f.is_file()and 'plots'not in f.parts and f.name not in {'placements.json','Figure_map.csv','layout.csv','figure_values.py','finish_figures.py'}and f.suffix in ('.py','.json','.csv','.m','.npz','.txt')]
    paths.extend(f for f in B.glob('*.py')if f.name not in ['illustrate.py','inventory.py','review.py'])
    h=hashlib.sha256()
    for f in sorted(paths):
        h.update(f.relative_to(C).as_posix().encode())
        h.update(bytes.fromhex(digest(f)))
    return [h.hexdigest(),sys.version,numpy.__version__,scipy.__version__,platform.platform(),str(Path(sys.executable).resolve()),os.environ.get('PYTHONHASHSEED','')]
def run(w,workers,resume=False):
    if sys.flags.optimize or workers<1:raise ValueError('Keep checks active and assign at least one worker')
    w=w.resolve()
    if w.is_relative_to(C.parent)or C.parent.is_relative_to(w):raise ValueError('Use a separate calculation folder')
    if w.exists()and any(w.iterdir())and not resume:raise ValueError('Use an empty working folder')
    w.mkdir(parents=True,exist_ok=True)
    manifest=w/'campaign.json'
    signature=inputs()
    if manifest.exists():
        info=json.loads(manifest.read_text(encoding='utf-8'))
        if info['inputs']!=signature:raise ValueError('Inconsistent campaign inputs. Choose a separate directory.')
    else:
        if any(w.iterdir()):raise ValueError('The campaign record is missing')
        info={'inputs':signature,'done':{}}
        manifest.write_text(json.dumps(info),encoding='utf-8')
    env=os.environ.copy()
    env.update(ROTOR_JOBS=str(workers),PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1',PYTHONPATH=str(B),
        OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',BLIS_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
    restart=False
    for name,path,args,results in groups:
        dest=[w/(i+'.csv')for i in results]
        if any(a.is_symlink()or a.resolve()!=a for a in dest):raise ValueError('Redirected result path')
        if not restart and name in info['done']and all(f.is_file()and digest(f)==info['done'][name].get(f.name)for f in dest):
            print('Reusing completed group',name,flush=True)
            continue
        restart=True
        print('Solving',name,flush=True)
        subprocess.run([sys.executable,'-B','-u',str(B/path),*args],env=env,cwd=w,check=True)
        info['done'][name]={f.name:digest(f)for f in dest}
        temp=w/'campaign.tmp'
        temp.write_text(json.dumps(info,indent=2),encoding='utf-8')
        os.replace(temp,manifest)
    if inputs()!=signature:raise RuntimeError('Inputs changed during the calculation')
    print('Completed',len(groups),'groups',flush=True)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--resume',action='store_true')
    a=parser.parse_args()
    run(a.work,a.workers,a.resume)