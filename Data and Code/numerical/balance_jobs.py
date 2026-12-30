from pathlib import Path
import sys,os,subprocess,time,json,csv
from concurrent.futures import ThreadPoolExecutor
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'continuation'))
from run_path import inputs,stamp,sha,objid,files,rows
PILOT=(4,5,100)
PLAN=[(8,6,100),(8,6,500),(12,8,100),(12,8,500),(16,8,500)]
def name(t):return 'n%d_H%d_T%d'%(48*t[0],t[1],t[2])
def tests(home,dest):
    from balance_static import OffsetMatch,save,top,geometry,np
    from balance_rotor import phasor,Rotor,check_force,ports_at,iterative
    from preload import unit
    unit()
    item=OffsetMatch(home,2).checked(500,dest)
    z=Rotor(item,3,dest)
    out=[]
    for i in (0,1):
        w=7.1
        Y=z.system[i][1.]
        u,e,skew,it=iterative(Y,w,r=8)
        assert max(e,skew)<1.e-10
        for j in range(3):
            for k,d in ((0.,80.),(555.,110.),(2000.,210.)):
                F=ports_at(Y,w,j,z.sets[i],u,k,d)
                data,_,_=check_force(Y,w,z.sets[i],k,d,F)
                out.append(dict(role=i,sector=j+1,k_kNm=k,d_kNsm=d,error=data['reaction_error'],
                                residual=e,skew=skew,iterations=it))
    save(dest,'checks',out)
    ref=np.array([.7+0j,0.,.5*np.exp(1j*np.pi/69)])
    lo,hi=phasor(ref,np.arange(-1,2))
    assert lo<=1.2/np.sqrt(3)<=hi+1e-15
    print('Analytical phase peak bracket',lo,hi,'reaction tests',len(out))
def process(home,stage,task):
    from balance_rotor import calculate
    if task=='unit':
        tests(home,stage)
    elif task=='pilot':
        calculate(home,stage,*PILOT)
    elif task in ('drift100','drift500'):
        from balance_static import check_fixed
        check_fixed(home,stage.parent/name((12,8,int(task[5:]))),stage)
    else:
        entry=next(v for v in PLAN if name(v)==task)
        calculate(home,stage,*entry)
def run(home,w,workers):
    d=w/'balance_results'
    log=w/'balance_log'
    for pt in [d,log]:
        if not pt.resolve().is_relative_to(w):raise ValueError(pt)
        pt.mkdir(exist_ok=True,parents=True)
    par=inputs(home)
    par['incremental']={f.name:sha(f)for f in ROOT.glob('balance_*.py')if f.name!='balance_checks.py'}
    par['threads']={v:os.environ.get(v)for v in ('MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS')}
    sid=objid(par)
    (log/('inputs_'+sid+'.json')).write_text(json.dumps(par,sort_keys=True,indent=1),'utf8')
    def work(label):
        out=d/label;report=log/(label+'.json');detail=log/(label+'.log')
        source=None
        if label.startswith('drift'):
            source=files(d/name((12,8,int(label[5:]))))
            if not source:raise ArithmeticError(label)
        key=objid([label,sid,source])
        if report.exists()and detail.exists():
            r=json.loads(report.read_text('utf8'))
            if r['key']==key and r['files']and files(out)==r['files']and sha(detail)==r['log']:
                print(stamp(),'Checked and resumed',label,flush=True)
                return
        if files(out):raise ValueError('Choose a new work directory or archive the changed output at '+str(out))
        print(stamp(),'Running',label,flush=True)
        started=stamp();clock=time.perf_counter()
        with detail.open('w',encoding='utf8')as fp:
            subprocess.run([sys.executable,'-B',str(Path(__file__).resolve()),'job',str(home),str(out),label],
                         stdout=fp,stderr=subprocess.STDOUT,check=True)
        r=dict(key=key,inputs=sid,start=started,finish=stamp(),elapsed=time.perf_counter()-clock,
               files=files(out),log=sha(detail))
        tmp=report.with_suffix('.partial')
        tmp.write_text(json.dumps(r,sort_keys=True,indent=1),'utf8')
        tmp.replace(report)
        print(stamp(),'Done',label,round(r['elapsed'],1),'s',flush=True)
    work('unit')
    work('pilot')
    with ThreadPoolExecutor(max_workers=min(3,max(1,workers)))as pool:
        list(pool.map(work,[name(t)for t in PLAN]))
        list(pool.map(work,['drift100','drift500']))
    for col,labels,file in [('result',[name(t) for t in PLAN],'summary'),('mesh_change',['drift100','drift500'],'drift')]:
        raw=[rows(d/l/(col+'.csv'))[0]for l in labels]
        out=d/(file+'.csv')
        tmp=out.with_suffix('.part')
        with tmp.open('w',encoding='utf8',newline='') as fp:
            writer=csv.DictWriter(fp,fieldnames=list(raw[0]))
            writer.writeheader();writer.writerows(raw)
        tmp.replace(out)
if __name__=='__main__':
    if __debug__ is False:raise RuntimeError('Assertions must be enabled')
    cmd,home,d,other=sys.argv[1:]
    home=Path(home).resolve();d=Path(d).resolve()
    if d.is_relative_to(ROOT)or ROOT.is_relative_to(d):raise ValueError(d)
    if cmd=='run':run(home,d,int(other))
    elif cmd=='job':process(home,d,other)
    else:raise ValueError(cmd)

