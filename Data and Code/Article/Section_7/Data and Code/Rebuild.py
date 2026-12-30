from pathlib import Path
import os,sys,csv,hashlib,subprocess
def main():
    base=Path(__file__).resolve().parent
    env=dict(os.environ)
    if not __debug__:raise ValueError('Run with assertions enabled')
    with (base/'Files.csv').open('r',encoding='utf-8-sig',newline='')as f:
        rows=list(csv.DictReader(f))
    names={r['file']for r in rows}
    paths=[*base.glob('*.py'),*(base/'Inputs').rglob('*.csv'),*(base.parent/'Figures/Figure_19/data').glob('*.csv'),base.parent/'Tables/Table_7.csv']
    if len(names)!=len(rows)or names!={v.relative_to(base.parent).as_posix()for v in paths}:raise ValueError('Input inventory')
    for r in rows:
        p=(base.parent/r['file']).resolve()
        if not p.is_relative_to(base.parent)or hashlib.sha256(p.read_bytes()).hexdigest()!=r['sha256']:
            raise ValueError('Check '+r['file'])
    print('Verified inputs and programs',len(names),flush=True)
    for key in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
        env[key]='1'
    env['PYTHONHASHSEED']='216021'
    env['MPLBACKEND']='Agg'
    for entry in ['Comparisons','Limits','Evidence','Spectra','Figure_19']:
        subprocess.run([sys.executable,'-X','utf8','-B',str(base/(entry+'.py'))],check=True,env=env,cwd=base)
    target=base/'Rendered'
    for ext in ['.pdf','.svg']+(['.emf'] if os.name=='nt'and env.get('EXPORT_EMF','1')!='0'else[]):
        a=target/'Figure_19'/('Figure_19'+ext)
        if not a.is_file()or a.stat().st_size<1000:raise ValueError('Missing graphic '+str(a))
    print('Results',target)
if __name__=='__main__':main()
