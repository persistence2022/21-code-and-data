from pathlib import Path
import argparse,os,sys,csv,time,json,shutil,hashlib,platform
from fractions import Fraction as F
from itertools import product
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v]='1'
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
from locations import NUMERICAL as C, SOURCE
X=C/'cross_results'
sys.path.insert(0,str(SOURCE))
from cross_grid import (create,load_ref,FORMAL,LABELS,PAIRS,SIGNS,CORNERS,parameters,
                         read,write,sha,stamp,need,disp,realized,unit)
from cross_replay import port
import numpy as np,scipy
T=F(1001,1000)

def excess(a,b,ref):
    need(0<a<=b and 0<ref[0]<=ref[1],'Positive ordered bounds')
    return (a/ref[1]-T)*10**6,(b/ref[0]-T)*10**6

def state(x):
    return 'exceeds'if x[0]>0 else'below or equal'if x[1]<=0 else'open'

def environment():
    values={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__}
    return {k:hashlib.sha256(v.encode()).hexdigest() for k,v in values.items()}

def check_inputs():
    meta=json.loads((X/'inputs.json').read_text(encoding='utf8'))
    need(all((C/k).resolve().is_relative_to(C)and sha(C/k)==v for k,v in meta['source'].items()),'Source hash')
    need(all((X/k).resolve().is_relative_to(X)and sha(X/k)==v for k,v in meta['files'].items()),'Data hash')
    need(meta['versions']==environment(),'Use the numerical environment')
    return meta
def tests():
    unit()
    need(state(excess(F(1000),F(1001),(F(1000),F(1001))))=='below or equal','Equality on the cap')
    need(state(excess(F(1002),F(1003),(F(1000),F(1001))))=='open','Straddling interval')
    need(state(excess(F(1003),F(1004),(F(1000),F(1001))))=='exceeds','Adverse point')
    need(SI([1,3],[2,5])==[2,3],'Interval intersection')
    need(SI([1,3],[4,5])==[],'Disjoint interval')
    check_inputs()
    print(stamp(),'Module checks passed',flush=True)
def SI(x,y):
    a,b=max(x[0],y[0]),min(x[1],y[1])
    return [a,b]if a<=b else []
def setup(w):
    meta=check_inputs()
    need('anchor_results/selection/winner.csv' in meta['upstream'],'Selection dependency')
    for key,digest in meta['upstream'].items():
        f=(C/key).resolve()
        need(f.is_relative_to(C)and sha(f)==digest,'Unchanged upstream file')
        target=(w/'run'if key.startswith(('results/','anchor_results/'))else w)/key
        target.parent.mkdir(exist_ok=True,parents=True)
        shutil.copyfile(f,target)
        need(sha(target)==digest,key)
def calc_points(models,label):
    import limits,peak_budget as api
    src=X/label
    policy={t['policy']:t for t in read(X/'comparison.csv') if t['case']==label}
    active=read(src/'joint/witnesses.csv')[-2:]
    out=[]
    for code,m in models.items():
        for i,row in enumerate(active):
            direction=SIGNS[i][:2]
            need((int(row['u']),int(row['v']))==direction and row['route']==str(i),'Corner direction')
            s=port(m,row)
            omega=float(row['omega']);om=float(row['Omega']);sector=int(row['sector'])-1
            for which,z in policy.items():
                t=parameters(z)
                tags={'adverse':direction,'reverse':tuple(-v for v in direction),'nominal':(0,0)}
                for name,direct in tags.items():
                    k,d=realized(t,direct,int(z['feasible_ppm']))
                    q=limits.System(m.rot.system[i][om],m.rot.sets[i],1.,api.mm.rv,k,d,sector)
                    ok,stats=limits.bc.interval(q,omega,0.)
                    need(ok and stats[-1]>=0,'Retained system check')
                    low=F(str(stats[0]))-F(str(stats[-1]))
                    high=max(F(str(stats[1])),F(str(stats[0]))+F(str(stats[-1])))
                    gain=F(str(s.gain(np.array([[k,d]]))[0]))
                    slack=F(1,10**10)*gain
                    need(low-slack<=gain<=high+slack,'Direct port comparison')


                    low-=slack;high+=slack
                    pair=excess(low,high,m.ref)
                    swap=excess(low,high,models['F'if code=='C'else'C'].ref)
                    out.append(dict(case=label,command=which,grid=code,route=i,signs=name,
                        radius=z['feasible_ppm'],k_kNm=k,d_kNsm=d,omega=omega,Omega=om,sector=sector+1,
                        direct_um_per_N=disp(gain),retained_um_per_N=stats[0],omitted_um_per_N=stats[-1],
                        low_um_per_N=disp(low),high_um_per_N=disp(high),
                        low_ppm=disp(pair[0]),high_ppm=disp(pair[1]),decision_at_point=state(pair),
                        other_reference_low_ppm=disp(swap[0]),other_reference_high_ppm=disp(swap[1]),
                        other_reference_decision=state(swap)))
                    if which=='joint'or PAIRS[which][0]==code:
                        need(state(pair)!='exceeds','Previously accepted candidate violated')
    need(len(out)==36,'Crossed observations')
    return out
def one(label,wd,points_only=False):
    need(label in LABELS,'Case')
    begin=stamp()
    print(begin,label,'begin',flush=True)
    dst=wd/label
    dst.mkdir(exist_ok=False,parents=True)
    home=dst/'work'
    setup(home)
    models={k:create(home,home/'new',label,k) for k in ('C','F')}
    for k,m in models.items():
        m.root=X/label/k
        load_ref(m)
        need(not m.rot.scans and m.rot.tol==1.e-8,'Independent scan state')
    pts=calc_points(models,label)
    write(dst/'fixed_frequency.csv',pts)
    print(stamp(),label,len(pts),'matched points',flush=True)
    if points_only:return
    checks=[];bands=[];cost=[]
    for which,pair in PAIRS.items():
        trial=read(X/label/which/'trials.csv')[-1]
        for g in sorted(set(pair)):
            m=models[g]
            p=X/label/which/('test'+trial['attempt'])/g
            old=read(p/'bands.csv')
            cases=read(p/'transfer.csv')
            start=read(p/'points.csv')
            seen={}
            for t,r in zip(cases,start,strict=True):
                i=int(t['receiver']);pt=parameters(t)
                run=t['scan'];key=(i,*pt)
                need(key not in m.rot.scans and run==r['run'],'Unexpected cached point')
                mark=time.perf_counter()
                lo,hi,detail,sid=m.rot.scan(i,pt)
                elapsed=time.perf_counter()-mark
                x,y=[F(t[n])for n in ['gain_low','gain_high']]
                a,b=F(str(lo)),F(str(hi))
                meet=SI([a,b],[x,y])
                need(meet and max(b/a,y/x)<=1+F(10002,10**12),'Full peak agreement')
                u,v=excess(a,b,m.ref),excess(x,y,m.ref)
                need(state(u)==state(v),'Different full peak decision')
                if r['checked']=='1':
                    need(a==F(r['original_lower'])and b==F(r['original_upper']),'Original control')
                meta=dict(case=label,command=which,grid=g,route=i,scan=run)
                count=0
                for row in detail:
                    pre,=[h for h in old if h['run']==run and float(h['Omega'])==row['Omega']and int(h['sector'])==row['sector']]


                    q=[F(str(row[z]))for z in ('lo','hi')]
                    other=[F(pre[z])for z in ('lo','hi')]
                    need(SI(q,other)and row['left']==5 and row['right']==9 and row['gap']==0,'Channel interval')
                    count+=row['evals']
                    bands.append(dict(**meta,Omega=row['Omega'],sector=row['sector'],base_low=row['lo'],
                        base_high=row['hi'],fast_low=pre['lo'],fast_high=pre['hi'],base_calls=row['evals'],
                        fast_calls=pre['evals']))
                need(len(detail)==9 and (r['checked']=='0'or count==int(r['original_evals'])),'Channel count')
                checks.append(dict(**meta,k_kNm=pt[0],d_kNsm=pt[1],base_low=lo,base_high=hi,fast_low=t['gain_low'],
                    fast_high=t['gain_high'],intersection_low=disp(meet[0]),intersection_high=disp(meet[1]),
                    base_low_ppm=disp(u[0]),base_high_ppm=disp(u[1]),decision=state(u),base_calls=count,
                    fast_calls=r['screened_evals'],local_calls=r['search_evals'],residual_checks=1,earlier_control=r['checked']))
                cost.append(dict(**meta,seconds=elapsed,base_id=sid))
                seen[run]=[a,b]
            for branch in read(p/'decision.csv'):
                i=int(branch['route'])
                hs=[t for t in cases if int(t['receiver'])==i]
                chosen=realized(parameters(trial),(int(branch['u']),int(branch['v'])),int(branch['ppm']))
                q,=[s['scan']for s in hs if parameters(s)==chosen]
                rival=max(seen[s['scan']][1]for s in hs if s['scan']!=q)
                need(seen[q][0]>rival+F(branch['four_remainders'])and seen[q][1]<=T*m.ref[0],'Adverse corner or decision changed')
            print(stamp(),label,which,g,'checked',len(checks),flush=True)
    need(len(checks)==32 and len(bands)==288,'Complete case inventory')
    for n,out in [('peaks',checks),('all_sectors',bands),('cost',cost)]:
        write(dst/(n+'.csv'),out)
    records=dict(start=begin,finish=stamp(),source=sha(Path(__file__)),cross=sha(X/'inputs.json'),
        csv={p.name:sha(p)for p in dst.glob('*.csv')},environment=environment())
    (dst/'run.json').write_text(json.dumps(records,indent=2,sort_keys=True),encoding='utf8')
    print(stamp(),label,'done',flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Check the warm-start acceleration and exchange model-specific commands.')
    ap.add_argument('mode',choices=['unit','points','pilot','formal','all',*FORMAL])
    ap.add_argument('--work',type=Path)
    cfg=ap.parse_args()
    tests()
    if cfg.mode!='unit':
        wd=cfg.work.resolve()
        need(not wd.is_relative_to(ROOT)and not ROOT.is_relative_to(wd),'Choose a fresh work path outside the study')
        for label in (LABELS if cfg.mode=='all' else FORMAL if cfg.mode=='formal' else ('pilot',) if cfg.mode=='points'else (cfg.mode,)):
            one(label,wd,cfg.mode=='points')
