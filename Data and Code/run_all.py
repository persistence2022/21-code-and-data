from pathlib import Path
import argparse
import csv
import datetime as dt
import hashlib
import os
import subprocess
import sys

HERE=Path(__file__).resolve().parent
SOLVER=HERE/'numerical'
CHECK=HERE/'checks'

def sha(file):
    with file.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()

def verify_archive():
    from Verify import audit
    audit()

def verify_device_table(work):


    work=Path(work).resolve(strict=True)
    dest=work/'decision_table'
    if dest.resolve()!=dest or not dest.is_dir():
        raise ValueError('Missing or redirected decision table')
    for name in ('Table_7.csv','Table_7.json','Table_S16.csv','Table_S16.json','Table_S17.csv','Table_S17.json'):
        f=dest/name
        ref=HERE/'decision_table'/name
        if f.resolve()!=f or not f.is_file() or sha(f)!=sha(ref):
            raise ValueError('Stored device table differs from the checked table '+name)
    print('Checked three generated device tables and input records',flush=True)

def verify_drawing_set(work):
    import json
    work=Path(work).resolve(strict=True)
    expected=json.loads((CHECK/'placements.json').read_text(encoding='utf8'))
    root=work/'figures'
    manifest=work/'figure_manifest.csv'
    if root.resolve()!=root or manifest.resolve()!=manifest:
        raise ValueError('Redirected artwork or manifest')
    with manifest.open(encoding='utf-8-sig',newline='')as fp:
        rows=list(csv.DictReader(fp))
    if {x.name for x in root.iterdir()if x.is_dir()}!={'Figure_'+s['id'] for s in expected}:
        raise ValueError('Artwork set')
    for r,spec in zip(rows,expected,strict=True):
        seq=spec['id']
        if (r['figure'],r['source_plot'],r['section'])!=(seq,spec['plot'],spec['section']):
            raise ValueError('Figure order or placement '+seq)
        tag='Figure_'+seq
        suffix='.pptx' if spec['plot'] in ('1','2','3','15','19')else '.svg'
        files=dict(native=tag+suffix,pdf=tag+'.pdf',emf=tag+'.emf',caption='caption.txt')
        if r['native']!=tag+'/'+files['native']:
            raise ValueError('Unexpected drawing master '+seq)
        for item,path in files.items():
            target=root/tag/path
            if target.resolve()!=target or not target.is_file() or r[item+'_sha']!=sha(target):
                raise ValueError('Figure export or caption changed '+seq+' '+item)
        if (root/tag/files['caption']).read_text(encoding='utf-8-sig').strip()!=spec['plain']:
            raise ValueError('Caption text differs from its registered wording '+seq)
    print('Checked drawing inventory and recorded output digests',len(rows),flush=True)

def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')

def call(script,*args,working_dir=HERE):
    print(stamp(),script.name,*args,flush=True)
    subprocess.run([sys.executable,'-B','-u',str(script),*map(str,args)],check=True,cwd=working_dir)

def main():
    if sys.flags.optimize:
        raise ValueError('Leave assertions enabled')
    p=argparse.ArgumentParser(description='Public entry for the cable path and tuning study.')
    p.add_argument('--task',default='audit',choices=['cross-study','cross-check','cross-figures','joint-study','joint-check','damping-audit','damping-transfer','speed-coverage','speed-audit','information','policy-transfer','policy-controls','distance','information-audit','information-figure','compare-information','compare-design','mechanisms','periodic-response','precision','concentration','frontier','operating','graphical-abstract','evidence','artwork','gravity','article','supplement','audit','environment','modules','smoke',
        'solve','controls','compare','rebuild','tower','tables','figures','plot-values','arithmetic','run-step','demand','spectral','carrier','endpoints','blades','channels','allowance','curvature','calibration','sensitivity'])
    p.add_argument('--work',type=Path)
    p.add_argument('--caps',type=Path,help='Directory with the outputs of the concentration task')
    p.add_argument('--inputs',type=Path,help='Directory containing upstream results for the requested task')
    p.add_argument('--matlab',default=os.getenv('MATLAB_EXE','matlab'))
    p.add_argument('--office-python',default=os.getenv('OFFICE_PYTHON',''))
    p.add_argument('--workers',type=int,default=4)
    p.add_argument('--artwork',type=Path,help='Folder holding the finished figure sources and data')
    p.add_argument('--resume',action='store_true',help='Resume an interrupted spectral, carrier or operating task')
    p.add_argument('--step',help='One numerical component from the execution guide')
    a=p.parse_args()
    if a.workers<1:
        p.error('At least one worker is required')
    os.environ.update(PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',PYTHONHASHSEED='215021',
          OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',
          BLIS_NUM_THREADS='1',BLAS_NUM_THREADS='1',BLADE_WORKERS=str(a.workers),P21_EMF='1')
    for name in ['CABLE_ANALYSIS_TREE','CABLE_CONTROLS']:
        os.environ.pop(name,None)
    task=a.task
    if a.resume and task not in ('spectral','carrier','operating'):
        p.error('Resume applies to spectral, carrier and operating tasks')
    w=None if a.work is None else a.work.resolve()
    if w is not None and (w.is_relative_to(HERE.parent) or HERE.parent.is_relative_to(w)):
        p.error('Choose an isolated work directory away from the supplied data')
    if task in ('cross-study','cross-check','cross-figures'):
        if task=='cross-check':
            call(HERE/'cross_loaded'/'check_design.py')
            return
        if w is None or w.exists():
            p.error('Use --work with a new destination outside the data archive')
        if task=='cross-figures':
            call(HERE/'design'/'cross_panels.py',w)
            return
        w.mkdir(parents=True)
        base=w/'cross_loaded'/'results'
        for model in ('fixed','refit'):
            for stage in ('demand','tip','interior','verify'):
                call(HERE/'cross_loaded'/'transfer.py',stage,model,base,'--workers',a.workers)
        call(HERE/'cross_loaded'/'summarize.py',base)
        for script in ('independent.py','tower.py'):
            call(HERE/'blade_errors'/script,w/'blade_errors'/'results')
        call(HERE/'cross_loaded'/'check_design.py',w)
        return
    if task in ('joint-study','joint-check'):
        if task=='joint-check':
            call(HERE/'fine_grid'/'verify.py')
            call(HERE/'loaded_demand'/'demand_check.py')
            call(HERE/'design'/'joint_checks.py')
            return
        if w is None or (w.exists() and any(w.iterdir())) or a.workers<1:
            p.error('Choose an empty independent directory with --work and a positive worker count')
        w.mkdir(exist_ok=True,parents=True)
        os.environ['ROTOR_JOBS']=str(a.workers)
        for var in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS'):
            os.environ[var]='1'
        load=w/'loaded_tuning'
        demand_dir=w/'loaded_demand/results'
        cmd=load/'commands.csv'
        call(HERE/'loaded_tuning/loaded.py',load,'--workers',a.workers)
        call(HERE/'loaded_tuning/replay.py',load)
        call(HERE/'sector_check/sector_norm.py',w/'sector_check','--source',load)
        demand_dir.parent.mkdir(exist_ok=True)
        for entry in ['demands','allocation']:
            call(HERE/'loaded_demand'/(entry+'.py'),'--commands',cmd,'--jobs',min(6,a.workers),'--output',demand_dir)
        call(HERE/'loaded_demand/demand_check.py','--source',demand_dir,'--commands',cmd,'--interior',demand_dir)
        call(HERE/'loaded_demand/joint_check.py','--source',demand_dir,'--output',demand_dir,'--tuning',load)
        (w/'fine_grid').mkdir(exist_ok=True)
        call(HERE/'fine_grid/fine_compute.py',w/'fine_grid/results')
        call(HERE/'design/joint_checks.py',w)
        return
    if task in ('damping-transfer','damping-audit'):
        area=HERE/'design'
        if task=='damping-audit':
            call(area/'damping_check.py',w or area/'independent')
            return
        if w is None or (w.exists() and any(w.iterdir())):p.error('Choose a new or empty work directory')
        w.mkdir(parents=True,exist_ok=True)
        call(area/'reading_reassembly.py',w/'reassembly')
        dest=w/'calibrated'
        dest.mkdir()
        os.environ['ROTOR_JOBS']=str(a.workers)
        call(area/'damping_transfer.py',area/'results',working_dir=dest)
        call(area/'damping_check.py',w)
        return
    if task in ('speed-coverage','speed-audit','information','policy-transfer','policy-controls','distance','information-audit','information-figure','compare-information'):
        area=HERE/'design'
        if task=='compare-information':
            if not w or not w.is_dir():p.error('Supply a completed information run')
            call(area/'compare.py',w,'information')
            return
        if task=='speed-audit':
            call(area/'speed_check.py',w or area/'results')
            return
        if task=='information-audit':
            call(area/'policy_check.py',w or area/'results')
            call(area/'distance_check.py',w or area/'results')
            return
        if task=='information-figure':
            results=(a.inputs or area/'results').resolve()
            charts={'information':('policy_ends','policy_boxes'),
                    'policy-controls':('control_slopes',),
                    'policy-transfer':('transfer_boxes',),
                    'distance':('distance_channels','distance_interior','distance_information','distance_outcomes'),
                    'speed-coverage':('speed_channels','speed_vertices')}
            missing=[name+'.csv ('+step+')' for step,names in charts.items() for name in names if not (results/(name+'.csv')).is_file()]
            if missing:
                p.error('Missing plot inputs. Collect outputs from the listed tasks in one directory. '+', '.join(missing))
        if w is None or (w.exists() and any(w.iterdir())):p.error('Choose a new or empty work directory')
        w.mkdir(parents=True,exist_ok=True)
        os.environ['ROTOR_JOBS']=str(a.workers)
        if task=='information-figure':
            call(area/'policy_plot.py',results,w,working_dir=w)
            return
        if task=='speed-coverage':
            rows=(a.inputs or area/'results').resolve(strict=True)
            call(area/'speed_coverage.py',rows,working_dir=w)
            return
        if task=='distance':
            rows=(a.inputs or area/'results').resolve(strict=True)
            call(area/'separation.py',rows,working_dir=w)
            return
        if task.startswith('policy-'):
            rows=(a.inputs or area/'results').resolve(strict=True)
            if not (rows/'policy_ends.csv').is_file():p.error('Provide information outputs')
            call(area/'receiving.py',rows,*(['--transfer']if task=='policy-transfer'else []),working_dir=w)
            if task=='policy-controls':call(area/'peak_derivative.py',rows,working_dir=w)
        else:call(area/'information.py',working_dir=w)
        return
    if task=='compare-design':
        if w is None or not w.is_dir():p.error('Provide the parent folder of the eleven numerical tasks')
        verify_archive()
        call(HERE/'design'/'compare.py',w)
        return
    if task=='mechanisms':
        if w is None or (w.exists()and any(w.iterdir())):p.error('Choose a new or empty work directory')
        rows=(a.inputs or HERE/'operating'/'results').resolve(strict=True)
        caps=(a.caps or HERE/'design'/'results').resolve(strict=True)
        if not all((rows/(f+'.csv')).is_file()for f in ['loads','sizing','combined_limits']):p.error('Missing blade response data')
        w.mkdir(parents=True,exist_ok=True)
        os.environ['ROTOR_JOBS']=str(a.workers)
        call(HERE/'design'/'resolution.py',rows,caps,working_dir=w)
        call(HERE/'design'/'interference.py',rows,working_dir=w)
        return
    if task in ('concentration','periodic-response'):
        if w is None or (w.exists()and any(w.iterdir())):p.error('Choose a new or empty work directory')
        w.mkdir(parents=True,exist_ok=True)
        os.environ['ROTOR_JOBS']=str(a.workers)
        rows=(a.inputs or HERE/'operating'/'results').resolve(strict=True)
        files=['equal_limits','combined_limits'] if task=='concentration' else ['combined_peaks','combined_limits']
        if not all((rows/(f+'.csv')).is_file()for f in files):p.error('Missing coherent response data')
        call(HERE/'design'/('concentration.py' if task=='concentration' else 'periodic_response.py'),rows,working_dir=w)
        return
    if task in ('precision','frontier'):
        if w is None or (w.exists()and any(w.iterdir())):p.error('Choose a new or empty work directory')
        rows=(a.inputs or HERE/'operating'/'results').resolve(strict=True)
        if not all((rows/f).is_file()for f in ['joint.csv','joint_slabs.csv']):p.error('Missing inertance response data')
        w.mkdir(parents=True,exist_ok=True)
        os.environ['ROTOR_JOBS']=str(a.workers)
        if task=='precision':
            if not (rows/'tradeoffs.csv').is_file():p.error('Missing adjacent integer tests')
            call(HERE/'design'/'precision.py',rows,working_dir=w)
            return
        call(HERE/'design'/'interior.py',rows,working_dir=w)
        call(HERE/'design'/'frontier.py',working_dir=w)
        call(HERE/'design'/'frontier_display.py',working_dir=w)
        return
    if task=='operating':
        if w is None:p.error('Set --work for the operating calculations')
        call(HERE/'operating/campaign.py','--work',w,'--workers',a.workers,*(['--resume']if a.resume else []))
        return
    if task=='graphical-abstract':
        if not w or (w.exists() and (not w.is_dir() or any(w.iterdir()))):
            p.error('Choose a new or empty --work directory')
        verify_archive()
        exe=Path(a.office_python or sys.executable).resolve(strict=True)
        target=w/'Graphical Abstract'
        script=HERE/'Graphical Abstract'/'Graphical_Abstract.py'
        subprocess.run([str(exe),'-B',str(script),str(target)],check=True,cwd=HERE)
        return
    if task in ('evidence','artwork','gravity','article','supplement'):
        if task=='evidence':
            call(HERE/'Verify.py')
            call(HERE/'Figure_1/check_figure.py')
            return
        if w is None or (w.exists() and any(w.iterdir())):
            p.error('Provide --work and select a new or empty directory')
        verify_archive()
        if task in ('article','artwork'):
            call(HERE/'Article.py','--work',w/'article')
        if task in ('supplement','artwork'):
            call(HERE/'Rebuild.py','--work',w/'supplement')
        if task=='artwork':
            call(CHECK/'figure_values.py',w)
            import shutil
            source = HERE/'Captions.csv'
            target = w/'Captions.csv'
            shutil.copyfile(source,target)
            if sha(source)!=sha(target):
                raise IOError('Caption transfer failed')
        if task=='gravity':
            call(HERE/'Gravity.py','--smoke','--work',w/'small')
            call(HERE/'Gravity.py','--work',w/'all')
        return
    if task=='sensitivity':
        verify_archive()
        call(CHECK/'sensitivity.py', *([w] if w else []))
        return
    if task not in ['audit','environment','arithmetic','plot-values'] and w is None:
        p.error('Specify --work')
    if task in ['solve','rebuild'] and w.exists() and any(w.iterdir()):
        p.error('Use an empty work directory. Use run-step for a targeted repeat')
    if task in ['solve','rebuild','figures','controls'] and not a.office_python:
        p.error('Supply --office-python for the native PowerPoint figures')
    if w is not None and task not in ['audit','arithmetic','environment']:
        tmp=w/'temporary'
        tmp.mkdir(exist_ok=True,parents=True)
        if tmp.resolve()!=tmp:p.error('A redirected temporary directory is not supported')
        os.environ.update(TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp),MPLCONFIGDIR=str(tmp/'mpl'))
    if task in ('curvature','calibration'):
        verify_archive()
        call(CHECK/(task+'_study.py'), w/task)
        return
    job=['--workers',a.workers,'--matlab',a.matlab]
    if a.office_python:
        job.extend(['--office-python',str(Path(a.office_python).resolve())])
    def numerical(mode):
        args=['--task',mode,*job]
        if w is not None:args+=['--work',w]


        local=w/'temporary' if w is not None and mode in ('rebuild','method') else HERE
        call(SOLVER/'run_all.py',*args,working_dir=local)
    def demand(action):
        if action=='audit':call(CHECK/'demand_run.py',action)
        else:call(CHECK/'demand_run.py',action,'--work',w,'--workers',a.workers)
    def spectral(action):
        for name in ('spectral_run.py','spectral_convergence.py'):
            if action=='audit':
                call(CHECK/name,action)
            elif (action in ('build','replay') and a.resume
                  and name=='spectral_run.py' and (w/'spectral').is_dir()):
                call(CHECK/'resume_orders.py',w,action)
            else:
                call(CHECK/name,action,'--work',w,'--workers',a.workers)
        if action in ('audit','compare','replay') or (action=='build' and task=='controls'):
            call(CHECK/'partition_check.py',HERE if action=='audit' else w)
    def carrier(action):
        for name,sub in [('frequency_run.py','carrier'),('frequency_finish.py','peak_position'),
                         ('frequency_display.py','carrier_readings')]:
            if action=='audit':
                call(CHECK/name,action)
            elif (a.resume and action in ('build','replay') and sub!='carrier_readings'
                  and (w/sub).is_dir()):
                call(CHECK/'resume_carrier.py',w,sub,action)
            else:
                call(CHECK/name,action,'--work',w,'--workers',a.workers)
    def output_tables(folder):
        for name in ('spectral_table.py','spectral_table_control.py'):
            call(CHECK/name,folder)
    def switches(action):
        args=[] if action=='audit' else ['--work',w]
        call(CHECK/'channel_release.py',action,*args)
    def confirm_inputs():
        if (w/'run').exists():
            demand('compare')
            return
        for rel in ('primary/settings.csv','refined/fine_peaks.csv',
                    'tip/local_tiles.csv','evidence/capacity.csv'):
            f=w/'demand'/rel
            if f.resolve()!=f or sha(f)!=sha(HERE/'demand'/rel):
                raise ValueError('Unverified channel selection input '+rel)
    def allowance(action):
        args=[] if action in ('units','audit') else ['--work',w]
        call(CHECK/'input_limits.py',action,*args)
    if task=='allowance':


        verify_archive()
        if (w/'switch_review').exists():
            if (w/'run').exists() or (w/'demand').exists():
                confirm_inputs()
                switches('compare')
            else:
                released=HERE/'switch_review'
                picked=w/'switch_review'
                if ({f.name for f in picked.iterdir()}!={f.name for f in released.iterdir()}
                    or any((picked/f.name).resolve()!=picked/f.name or
                           sha(picked/f.name)!=sha(f) for f in released.iterdir())):
                    raise ValueError('Check the retained channels before sizing')
            allowance('build')
            allowance('compare')
        elif any(item.name!='temporary' for item in w.iterdir()):
            raise ValueError('Run channels first or select an empty work folder')
        else:
            switches('audit')
            allowance('replay')
    if task=='channels':
        verify_archive()
        if (w/'demand').is_dir():
            confirm_inputs()
            switches('build')
            switches('compare')
        elif (w/'run').exists():
            raise ValueError('Complete the demand run in this work area first')
        else:
            switches('replay')
        allowance('build')
        allowance('compare')
        call(CHECK/'channel_figure.py',w,'--new-results')
    if task=='blades':
        verify_archive()
        action='build' if (w/'run/results/rotors.csv').is_file() else 'replay'
        if action=='build':
            call(CHECK/'endpoint_check.py','compare','--work',w)
        call(CHECK/'blade_review.py',action,'--work',w,'--workers',a.workers)
        if action=='build':
            call(CHECK/'blade_review.py','compare','--work',w)
    if task=='endpoints':
        verify_archive()
        action='build' if (w/'run/results/rotors.csv').is_file() else 'replay'
        if action=='build':
            carrier('compare')
        call(CHECK/'endpoint_check.py',action,'--work',w)
        if action=='build':
            call(CHECK/'endpoint_check.py','compare','--work',w)
    if task=='carrier':
        verify_archive()
        if (w/'run/results/rotors.csv').is_file():
            demand('compare')
            spectral('compare')
            carrier('build')
            carrier('compare')
        else:
            carrier('replay')
        call(CHECK/'frequency_figure.py',w,'--new-results')
    if task=='spectral':
        verify_archive()
        if (w/'run/results/rotors.csv').is_file():
            demand('compare')
            spectral('build')
            spectral('compare')
        else:
            spectral('replay')
        output_tables(w)
        call(CHECK/'spectral_figure.py',w,'--new-results')
    if task=='demand':
        verify_archive()
        demand('replay')
        call(CHECK/'demand_table.py',w)
    if task=='environment':
        call(CHECK/'environment.py',*job)
    if task in ('modules','smoke'):
        allowance('units')
        for stage in (['tests'] if task=='modules' else ['tests','smoke']):
            call(SOLVER/'run_project.py','--mode',stage,'--run-dir',w/'run','--temp',w/'temporary','--matlab',a.matlab)
    if task=='run-step':
        if not a.step or a.step in ('rebuild','compare','audit'):
            p.error('Specify one numerical step')
        if a.step=='windows':
            inputs={'margins':('decision_checks/limits.csv','decision_checks/sources.csv'),
                    'family':('family_results/amplitude.csv','family_results/focus/focus.csv')}
            needed=[branch for branch,paths in inputs.items() if not all((w/path).is_file() for path in paths)]
            if needed:
                p.error('The windows calculation requires these steps in the same work directory. Run '+', '.join('--step '+s for s in needed)+' first.')
        numerical(a.step)
    if task=='plot-values':
        if a.artwork is None:p.error('Supply --artwork for plot-values')
        verify_archive()
        call(CHECK/'figure_values.py',a.artwork.resolve(strict=True))
    if task=='audit':
        verify_archive()
        numerical('audit')
    if task in ('audit','arithmetic'):
        call(CHECK/'sensitivity.py')
        call(CHECK/'validation.py','audit')
        demand('audit')
        switches('audit')
        allowance('audit')
        call(CHECK/'demand_table.py','audit')
        spectral('audit')
        carrier('audit')
        call(CHECK/'endpoint_check.py','audit')
        call(CHECK/'blade_review.py','audit')
        output_tables('audit')
    if task in ('solve','rebuild'):
        numerical('rebuild')
    if task in ('tower','controls','rebuild'):
        call(CHECK/'tower_report.py','--matlab',a.matlab,'--work',w)
    if task in ('controls','rebuild'):
        for item in ('curvature','calibration'):
            call(CHECK/(item+'_study.py'),w/item)
        demand('build')
        switches('build')
        allowance('build')
        spectral('build')
        carrier('build')
        call(CHECK/'endpoint_check.py','build','--work',w)
        call(CHECK/'blade_review.py','build','--work',w,'--workers',a.workers)
        output_tables(w)
        call(CHECK/'demand_table.py',w)
        call(CHECK/'validation.py','build','--work',w,'--workers',a.workers)
        subprocess.run([str(Path(a.office_python).resolve()),'-B',str(CHECK/'finish_figures.py'),str(w)],check=True)
    if task in ('compare','rebuild'):
        verify_archive()
        numerical('compare')
        call(CHECK/'sensitivity.py',w)
        demand('compare')
        switches('compare')
        allowance('compare')
        spectral('compare')
        carrier('compare')
        call(CHECK/'endpoint_check.py','compare','--work',w)
        call(CHECK/'blade_review.py','compare','--work',w)
        verify_device_table(w)
        call(CHECK/'validation.py','compare','--work',w)
        verify_drawing_set(w)
    if task=='tables':
        verify_archive()
        if (w/'run/results/rotors.csv').exists():
            numerical('tables')
        else:call(CHECK/'render.py','--work',w,'--tables')
        call(CHECK/'demand_table.py',w)
        output_tables(w)
    if task=='figures':
        verify_archive()
        call(CHECK/'render.py','--work',w,'--office-python',str(Path(a.office_python).resolve()))
        call(CHECK/'figure_values.py',w/'figures')
        verify_drawing_set(w)
    print(stamp(),task,'finished',flush=True)
if __name__=='__main__':
    main()
