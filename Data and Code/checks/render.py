import argparse,csv,os,shutil,subprocess,sys
from pathlib import Path
from validation import sha,require,source_layout,BASE,SOURCE,REFERENCE,HERE

def stage(work):


    for row in source_layout():
        if row['tree']=='source' and not row['path'].startswith(('input/','config/')):continue
        name=row['path']
        if name.startswith(('paper_tables/','logs/')):continue
        if name in {'cross_results/inputs.json','readout/audit.json',
                    'postanalysis/periodic/full/checkpoint.json',
                    'postanalysis/periodic/smoke/checkpoint.json'}:continue
        src=SOURCE/row['path']
        if src.suffix.lower()not in ('.npz','.csv','.json'):continue
        dst=(work if row['tree']=='work' else work/'run')/row['path']
        require(dst.resolve()==dst,'No links in plotting workspace')
        if dst.exists():
            require(sha(dst)==sha(src),'Existing staged data differ '+str(dst))
        else:
            dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,dst)
    (work/'run/logs').mkdir(parents=True,exist_ok=True)

def main():
    ap=argparse.ArgumentParser(description='Regenerate the writing figures or tables from the checked numerical records.')
    ap.add_argument('--work',required=True,type=Path)
    ap.add_argument('--office-python')
    ap.add_argument('--tables',action='store_true')
    args=ap.parse_args()
    w=args.work.resolve()
    require(not w.is_relative_to(BASE)and not BASE.is_relative_to(w),'Use an isolated work path')
    require(all(p.name=='temporary'for p in w.iterdir()),'Use a new work directory')
    (w/'temporary').mkdir(exist_ok=True)
    require((w/'temporary').resolve()==w/'temporary','Redirected temporary path')
    r=w/'run'
    log=w/'render_logs'
    log.mkdir(parents=True)
    stage(w)
    def start(s,*options,office=False):
        script=(HERE/s[7:] if s.startswith('checks/') else SOURCE/s)
        q=log/(s.replace('/','_').split('.')[0]+'.log')
        print('Drawing or table module',s,flush=True)
        with q.open('wb')as fp:
            rc=subprocess.run([args.office_python if office else sys.executable,'-B','-u',str(script),*map(str,options)],
                              cwd=(w/'temporary' if office else SOURCE),stdout=fp,stderr=subprocess.STDOUT).returncode
            if rc:raise RuntimeError('Inspect '+str(q))
    if args.tables:
        require(not (w/'paper_tables').exists(),'Precomputed table in reconstruction')
        start('plots/paper_tables.py','--work',w)
        files=[p for p in (SOURCE/'paper_tables').glob('*')if p.is_file()]
        require(len(files)==23 and all(sha(p)==sha(w/'paper_tables'/p.name)for p in files),'Table match')
        print('Checked 21 tables with source and metadata files')
        return
    require(args.office_python,'An Office Python environment is required')
    for script in ['plots/draw','matching/plot','matching/plot_readout','guides/plots',
                   'acquisition/plots','distinction/plots','fixed_anchors/plots']:
        start(script+'.py',r)
    start('plots/review.py',r,w/'resolution_results')
    for name in ['lengths','continuum','positive','objectives','implementation','robust','coupling','joint']:
        start('plots/'+name+'.py',w)
    start('plots/office.py',r,office=True)
    start('plots/compose.py',w)
    from exchange_figure import render
    render(REFERENCE,w/'figures/Figure_S64')
    start('checks/station_figure.py',w)
    start('checks/device_figure.py',w)
    start('checks/demand_figure.py',w)
    start('checks/spectral_figure.py',w)
    start('checks/frequency_figure.py',w)
    start('checks/channel_figure.py',w)
    start('checks/finish_figures.py',w,office=True)
    print('Figure manifest',w/'figure_manifest.csv')
if __name__=='__main__':main()

