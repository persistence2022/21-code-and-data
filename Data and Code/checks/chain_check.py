from pathlib import Path
import argparse,collections,csv,hashlib,json,math
from datetime import datetime

def require(ok,msg):
    if not ok:raise ValueError(msg)
def rows(f):
    with f.open(encoding='utf-8-sig',newline='')as fh:return list(csv.DictReader(fh))
def obj(p):return json.loads(p.read_text('utf-8-sig'))
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def stamp(x):return hashlib.sha256(json.dumps(x,sort_keys=True,ensure_ascii=False).encode('utf8')).hexdigest()
def safe(base,s):
    p=(base/s).resolve()
    require(p.is_relative_to(base.resolve())and p.is_file(),s)
    return p
def outputs(base,data):
    require(data and all(sha(safe(base,k))==v for k,v in data.items()),'Output signatures '+str(base))
    return len(data)

def main_chain(code,run):
    logs=run/'logs'
    meta=obj(logs/'environment.json')
    def scanned(folder,glob):return {p.relative_to(code).as_posix():sha(p)for p in (code/folder).glob(glob)if p.is_file()and '__pycache__'not in p.parts and not p.name.startswith('.')}
    for name,folder,glob,n in [('matlab_sources','src','*.m',44),('python_sources','src','*.py',12),('inputs','input','**/*',10),('config','config','**/*',2)]:
        require(meta[name]==scanned(folder,glob)and len(meta[name])==n,name)
    base={k:meta[k]for k in ('inputs','config','runtime','runner')}
    require(sha(code/'run_study.py')==base['runner'],'Identity of main study runner')
    matlab=meta['matlab_sources']
    def filekey(names):
        return {k:meta['python_sources'][k]for k in ('src/'+n+'.py' for n in names.split())}
    warm='preflight cycle_check modal_check ports gravity_beam'
    mnames='baseline optima enclosures mechanism branches extensions capacity variants asymmetry amplitudes'.split()
    py={'continuous':'','branch':'','cycle_check':'','check_mixed':'','mode_gap':'','floquet_grid':'','more_stability':'floquet_grid','modal_check':'','ports':'modal_check','gravity_beam':'modal_check ports'}
    jobs={'modules':matlab|filekey(warm),'pilot':matlab|filekey(warm+' branch more_stability floquet_grid pilot')}
    jobs.update({k:matlab for k in mnames})
    jobs.update({k:filekey(name)for k,name in ((k,k+' cycle_check '+v)for k,v in py.items())})
    req=dict(modules='',pilot='modules',continuous='baseline',optima='continuous',enclosures='optima',mechanism='optima',
             branches='branch',variants='baseline',cycle_check='baseline',check_mixed='asymmetry',mode_gap='optima',
             floquet_grid='baseline asymmetry optima',more_stability='extensions branches amplitudes',modal_check='optima')
    sequence=rows(logs/'execution.csv')
    checked={};proof=[];used=collections.Counter();ndata=0
    require(set(jobs)=={p.stem for p in (logs/'checkpoints').glob('*.json')},'Job list')
    for line in sequence:
        name=line['job'];state=line['state'];used[name,state]+=1
        dep=(['pilot']if name not in ('modules','pilot')else [])+req.get(name,'').split()
        require(set(dep)<=set(checked),'Dependencies must precede '+name)
        d={k:stamp(checked[k]['outputs'])for k in dep}
        marker=stamp(dict(base=base,dependencies=d,source=jobs[name],job=name))
        receipt=obj(logs/'checkpoints'/(name+'.json'))
        require(receipt['fingerprint']==line['fingerprint']==marker and receipt['dependencies']==d,'Job signature '+name)
        require(line['status']=='0' and int(line['outputs'])==len(receipt['outputs']),'Output count '+name)
        if state=='executed':
            require(name not in checked and 0<float(line['seconds'])==receipt['seconds'],'Execution '+name)
            require(receipt['started']==line['utc'] and datetime.fromisoformat(receipt['ended'])>=datetime.fromisoformat(line['utc']),'Ordering '+name)
            require(sha(logs/(name+'.log'))==receipt['log_sha256'],'Log signature '+name)
            target=logs/'smoke'if name in ('modules','pilot')else run/'results'
            ndata+=outputs(target,receipt['outputs'])
            checked[name]=receipt
        else:
            require(state=='reused' and name in checked and float(line['seconds'])==0 and checked[name]==receipt,'Prior job '+name)
        proof.append((name,state,marker,' '.join(dep),stamp(receipt['outputs']),len(receipt['outputs']),receipt['log_sha256']))
    require(set(checked)==set(jobs) and sum(v for (k,s),v in used.items()if s=='reused')==3 and used['modules','reused']==2 and used['pilot','reused']==1,'Main sequence')
    for rec,base in [('enclosure/cover_full.json',run/'results/enclosure'),('enclosure/cover_pilot.json',logs/'enclosure/pilot'),('frequency/pilot.json',logs/'frequency/pilot')]:
        ndata+=outputs(base,obj(logs/rec)['outputs'])
    return proof,ndata
def paper(code,run,outer):
    sources=rows(outer/'paper_tables/sources.csv')
    storage=obj(outer/'paper_tables/study_tables.json')
    source_rows=[]
    for item in storage:
        table=item['id']
        for rel,n,h in item['origins']:
            place=code if rel=='config/study.json' else run if rel.split('/')[0] in {'acquisition_results','anchor_results','displacement','equal_dynamics','equal_observations','exact_control','guided_routes','length_effect','logs','matched_routes','precision_results','readout','results','tables'} else outer
            file=safe(place,rel)
            require(sha(file)==h,'Table origin '+table+' '+rel)
            if file.suffix=='.csv':require(len(rows(file))==int(n),'Table source size '+rel)
            source_rows.append(dict(table=table,section=item['section'],source=rel,rows=str(n),sha256=h))
        with (outer/'paper_tables'/('Table_'+table+'.csv')).open(encoding='utf-8-sig',newline='')as fp:
            cells=list(csv.reader(fp))
        require(cells[1:]==item['data']and cells[0]==item['headers'],'Table values '+table)
        if table=='S6':
            timed=rows(outer/'resolution_results/tests/operators/operator_tests.csv')
            for row,v in zip(timed,cells[1:],strict=True):
                a,b=float(row['direct_s']),float(row['iterative_s'])
                require(a>0 and b>0 and math.isfinite(a+b),'Positive runtimes')
                require([format(a,'.4f'),format(b,'.4f'),format(a/b,'.2f')]==v[4:7],'Timing geometry in S6')
    require(sources==source_rows,'Table source index')
    total=0
    for scenario in ('smoke','full'):
        place=outer/'postanalysis/periodic'/scenario
        total+=outputs(place,obj(place/'checkpoint.json')['files'])
    return len(storage),len(sources),total
def verify(code,work=None,report=None):
    code=Path(code).resolve()
    outer=Path(work).resolve()if work else code
    run=outer/'run' if work else code
    proof,count=main_chain(code,run)
    ns,nf,p=paper(code,run,outer)
    details=(len(proof),len(set(r[0]for r in proof)),count,ns,nf,p)
    print('Execution rows, executed jobs, checkpoint output links, tables, source links, periodic records',*details)
    if report:
        report=Path(report).resolve()
        require(not report.is_relative_to(code)and not report.is_relative_to(outer),'Use a separate report path')
        with report.open('w',encoding='utf-8-sig',newline='')as fp:
            w=csv.writer(fp);w.writerow('job state fingerprint dependencies output_signature outputs log_signature'.split());w.writerows(proof)
    return details

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Independently re-derive the main study cache and table keys.')
    ap.add_argument('--code',type=Path,default=Path(__file__).resolve().parents[1]/'numerical')
    ap.add_argument('--work',type=Path)
    ap.add_argument('--report',type=Path)
    args=ap.parse_args()
    verify(args.code,args.work,args.report)
