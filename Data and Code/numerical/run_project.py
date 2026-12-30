from pathlib import Path
import argparse,shutil,sys,os,tempfile,subprocess

BASE=Path(__file__).resolve().parent

def call(file,*args):
    subprocess.run([sys.executable,'-B',str(BASE/file),*map(str,args)],check=True,cwd=Path.cwd())

def main():
    if sys.flags.optimize:raise RuntimeError('Keep assertions enabled')
    ap=argparse.ArgumentParser(description='Unified entry for the rotor study, including route identification and minimax tuning.')
    ap.add_argument('--mode',choices=['tests','smoke','full','figures','verify','all'],default='all')
    ap.add_argument('--run-dir',required=True,type=Path,help='Separate output directory, new or resumed')
    ap.add_argument('--temp',type=Path,default=Path(tempfile.gettempdir())/'blade_phase_study')
    ap.add_argument('--matlab',default=os.environ.get('MATLAB_EXE','matlab'))
    ap.add_argument('--office-python',default=os.environ.get('OFFICE_PYTHON',''))
    ap.add_argument('--only',nargs='+',help='Force the listed base jobs to run again')
    ap.add_argument('--force',action='store_true',help='Force the base jobs to run again')
    a=ap.parse_args()
    home=a.run_dir.resolve();temp=a.temp.resolve()
    if home==BASE or home.is_relative_to(BASE) or temp.is_relative_to(BASE):
        raise ValueError('Use a separate working directory outside the distributed code')
    temp.mkdir(exist_ok=True,parents=True)
    os.environ.update(TMPDIR=str(temp),TEMP=str(temp),TMP=str(temp),OPENBLAS_NUM_THREADS='1',
        MKL_NUM_THREADS='1',OMP_NUM_THREADS='1',MPLCONFIGDIR=str(temp/'mpl'),
        PYTHONHASHSEED='215021',PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1')
    if a.mode in ('tests','smoke','full','all'):
        from study_guard import guard
        guard(home,a.matlab)
        os.environ['P21_OPEN_OPERATORS']=str(temp/'open_operators')
    mode={'all':'full','figures':'verify'}.get(a.mode,a.mode)
    args=['--mode',mode,'--run-dir',home,'--temp',temp,'--matlab',a.matlab]
    if a.only:args+=['--only',*a.only]
    if a.force:args+=['--force']

    call('run_study.py',*args)
    def contact(root,step):
        file=root/'logs'/'guided_routes'/('measurement_'+step+'.log')
        with file.open('w',encoding='utf8')as trace:
            subprocess.run([sys.executable,'-B',str(BASE/'guides'/'observability.py'),
                    str(root),step],check=True,stdout=trace,stderr=subprocess.STDOUT)
        print('Straight-family test',step,'passed',flush=True)
    def equal(root,task):
        call('equal/study.py',root,task)
        call('distinction/compute.py',root,task)
        call('distinction/length.py',root,task)


        if task=='full':
            for file in ['distinction/station.py','distinction/dynamics.py']:
                call(file,root,'smoke')
        call('distinction/station.py',root,task)
        call('distinction/dynamics.py',root,task)
        if task=='full':
            call('distinction/exchange.py',root)
            call('distinction/verify.py',root)
    if a.mode=='tests':
        call('matching/driver.py',home,'tests')
        call('matching/readout.py',home,'--mode','tests')
        call('guides/run_guides.py',home,'tests')
        contact(home,'tests')
        call('acquisition/run.py',home,'tests')
        equal(home,'tests')
        return
    if a.mode=='smoke':
        smoke=home/'logs'/'matched_pilot'
        (smoke/'results').mkdir(parents=True,exist_ok=True)
        shutil.copyfile(home/'logs'/'smoke'/'rotors.csv',smoke/'results'/'rotors.csv')
        call('matching/driver.py',smoke,'smoke')
        call('matching/readout.py',smoke,'--mode','smoke')
        call('guides/run_guides.py',smoke,'smoke')
        from guides.run_guides import job
        job(smoke,'inverse')
        for step in ['tests','smoke']:contact(smoke,step)
        call('acquisition/run.py',smoke,'smoke')
        equal(smoke,'smoke')
        return
    call('matching/driver.py',home,'full')
    call('matching/inspect_results.py',home)
    call('matching/readout.py',home,'--mode','full')
    call('guides/run_guides.py',home,'full')
    for step in ['tests','smoke','full']:contact(home,step)
    call('guides/verify.py',home)
    call('acquisition/run.py',home,'full')
    call('precision/resolve.py',home)
    call('acquisition/verify.py',home)
    equal(home,'full')
    if a.mode in ('figures','all'):
        for file in ['plots/draw.py','matching/plot.py','matching/plot_readout.py','guides/plots.py','acquisition/plots.py','distinction/plots.py']:
            call(file,home)
        if a.office_python:
            subprocess.run([a.office_python,'-B',str(BASE/'plots'/'office.py'),str(home)],check=True)
        else:print('Native diagrams omitted. Supply --office-python to run Microsoft PowerPoint.',flush=True)
    print('All requested branches finished.',flush=True)
if __name__=='__main__':main()
