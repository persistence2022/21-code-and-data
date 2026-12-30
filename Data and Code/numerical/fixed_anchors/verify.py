from pathlib import Path
import argparse,hashlib,math,json,csv,collections,sys,itertools
ROOT=Path(__file__).resolve().parents[1]

def reference(folder,recursive=False):
    import csv,hashlib
    root=Path(__file__).resolve().parents[2]
    with (root/'Files.csv').open(encoding='utf-8-sig',newline='') as stream:
        expected={r['File']:r['SHA256'] for r in csv.DictReader(stream)}
    selected=folder.rglob('*.csv') if recursive else folder.glob('*.csv')
    hashes={}
    for f in selected:
        with f.open('rb') as fp:
            val=hashlib.file_digest(fp,'sha256').hexdigest()
        assert f.resolve().is_relative_to(root) and val==expected[f.relative_to(root.parent).as_posix()]
        hashes[f.relative_to(folder).as_posix()]=val
    assert hashes
    return hashes

def read(directory,name):
    with (directory/(name+'.csv')).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(f):
    with f.open('rb')as s:return hashlib.file_digest(s,'sha256').hexdigest()
def num(t,items):return [float(t[k])for k in items.split()]
def near(a,b,err=1.e-10):
    assert math.isfinite(a) and math.isfinite(b) and abs(a-b)<err,(a,b)
def tallies(folder,reference):
    cases=read(folder/'selection','trials')
    assert len(cases)==7280==len({tuple(num(t,'x1_m x2_m x3_m x4_m amplitude_m')) for t in cases})
    valid=[]
    for i,r in enumerate(cases,1):
        assert i==int(r['attempt'])
        e=max(num(r,'residual obs_rel segment_rel'))<=1.e-10 and min(num(r,'rank rank0'))>1.e-10
        e=e and float(r['min_m'])>=0 and float(r['max_fraction'])<=.5 and float(r['angle_deg'])<=15.
        assert e==bool(int(r['eligible'])) and e==(not r['rejected_by'])
        if e:valid.append(r)
    chosen=read(folder/'selection','winner')[0]
    assert len(valid)==3610 and chosen==max(valid,key=lambda t:float(t['distance']))
    assert chosen['attempt']=='4268'
    for r in read(folder/'policy','groups'):
        p=read(reference/r['path'],'optimum')[-1]
        lower,upper=[100*(k-1.)for k in num(p,'lower upper')]
        near(lower,float(r['lower_pct']))
        near(upper,float(r['upper_pct']))
        assert float(r['threshold_pct'])==.1 and (lower>.1 or upper<=.1)
        assert (lower>.1)==bool(int(r['distinguish']))
    direct=read(folder/'policy','direct')
    assert len(direct)==12
    for r in direct:
        a,b,h,c=num(r,'guided_mm straight_mm strict_half_mm contact_mm')
        assert h>0
        near(abs(a-b)/2,h);near((a+b)/2,c)
    rows=read(folder/'policy','designs')
    ref=[r for r in read(reference/'displacement'/'formal','designs')if r['stage']=='refined'and r['match']=='integral']
    which={'all':'15 30 45 60','length':'15 30 45','integral':'15'}
    assert len(rows)==len({(r['goal'],r['eps_pct'])for r in rows})==153
    for label,code in which.items():
        series=[t for t in rows if t['goal']==label]
        assert len(series)==51
        for i,t in enumerate(series):
            assert t['required']==code
            x,ep,b,v,chk=num(t,'position_m eps_pct half_gap_nmN integral_half_nmN crosscheck_nmN')
            near(ep,i/10)
            near(b,v,1.e-5)
            near(2*b,min(float(t['gap_'+k+'_nmN'])for k in code.split()))
            assert chk<1.e-5 and b>0 and (i==0 or b<=float(series[i-1]['half_gap_nmN'])+1.e-9)
            if label=='all':
                r=next(a for a in ref if abs(float(a['eps_pct'])-ep)<1.e-10)
                near(float(r['position_m']),x,1.e-8)
                near(float(r['half_gap_nmN']),b,1.e-8)
    print('End conditions. 7280 attempts, 3610 admissible. Geometry and 153 station evaluations confirmed.')
    return chosen
def angles(path,chosen):
    d=read(path,'geometry');s=read(path,'static')
    equal=path.parent.name in ('locked','discrete')
    cols='Caa Cta' if path.parent.name=='discrete' else 'exact_aa exact_ta'
    for k in ('beta path_m '+cols).split():near(float(s[0][k])/float(s[1][k]),1.)
    row=read(path,'match')[0]
    assert float(row['rank'])>1.e-10 and float(row['residual'])<=1.e-10
    if equal:assert float(row['jac_error'])<1.e-7
    acts=[];stations=[]
    for i in (0,1):
        r=s[i];p=[v for v in d if v['profile']==str(i)]
        assert len(p)==7+int(equal)and max(num(r,'max_chord_fraction'))<=.5 and float(r['max_angle_deg'])<=15
        near(float(r['beta'])/float(chosen['beta']),1.)
        xy=[num(v,'x_m e_m')for v in p]
        stations.append([x for x,y in xy])
        assert min(e for x,e in xy)>=0 and all(p[0]['profile']==t['profile']for t in p)
        assert stations[-1][1+int(equal):-2]==num(chosen,'x1_m x2_m x3_m x4_m')
        assert max(abs(int(t['node'])-j)for j,t in enumerate(p))==0
        delta=[(r-l,y-x) for (l,x),(r,y)in zip(xy,xy[1:])]
        lens=[math.hypot(*x)for x in delta]
        near(sum(lens),float(r['path_m']))
        vec=[(0.,0.)]+[(a/h,b/h)for (a,b),h in zip(delta,lens)]+[(0.,0.)]
        for j,t in enumerate(p):
            fx,fy,m=num(t,'fx fy M_m')
            near(fx,vec[j+1][0]-vec[j][0])
            near(fy,vec[j+1][1]-vec[j][1])
            near(m,-xy[j][1]*fx)
        acts.append((lens,p))
    assert stations[0]==stations[1]
    for a,b in zip(acts[0][0],acts[1][0]):near(a,b,1.e-12)
    for j in (0,-1):
        for k in ('e_m fx fy M_m'if equal else'e_m').split():
            near(float(acts[0][1][j][k]),float(acts[1][1][j][k]),1.e-12)
    for r in read(path,'crosscheck'):
        assert float(r['gauss24_rel'])<1.e-10 and float(r['beta_fd_rel'])<2.e-7
    par=read(path,'device')
    for k in 'kc_Nm mc_kg mi_kg'.split():near(float(par[0][k])/float(par[1][k]),1.,1.e-12)
    if equal:
        a=read(path,'station')
        assert len(a)==2
        for t in a:
            x,y,b,g,eps=num(t,'plus_integral_nmN minus_integral_nmN direct_half_nmN half_gap_nmN eps_pct')
            near((max(x,y)/(1+eps/100)-min(x,y)/(1-eps/100))/2,b)
            near(b,g,5.e-4)
def band(path):
    moves=read(path,'optimum')
    last=[v for v in read(path,'boxes') if int(v['final'])]
    assert len(last)==len(moves)==3
    for i,(m,b) in enumerate(zip(moves,last)):
        assert int(m['owner'])==i and float(m['area'])==260000.
        assert int(b['boxes'])==2*int(b['leaves'])-1
        assert float(m['lower'])>=float(b['threshold']) and float(m['lower'])<=float(m['upper'])
        for k in 'lower upper leaves depth area'.split():assert float(m[k])==float(b[k])
    starts=read(path,'starts')
    assert len(starts)==42 and all(t['success']=='1'for t in starts)
    assert {(int(t['method']),int(t['owner']),int(t['start']))for t in starts}==set(itertools.product([7,11],range(3),range(7)))
    scans=collections.defaultdict(list)
    for t in read(path,'bands'):
        left,right,gap,lo,hi=num(t,'left right gap lo hi')
        assert left==5. and right==9. and gap<1.e-12 and 0<lo<=hi
        scans[t['run']].append(t)
    for u in scans.values():
        assert len(u)==9 and {(float(t['Omega']),int(t['sector']))for t in u}==set(itertools.product((.75,1.,1.27),(1,2,3)))
        assert max(float(t['hi'])for t in u)/max(float(t['lo'])for t in u)-1.<2.0001e-6
    witness=read(path,'witnesses')
    for t in witness:
        lo,hi,v,res,sym=num(t,'lower upper complete residual symmetry')
        assert lo-1.e-9<=v<=hi+1.e-9 and max(res,sym)<1.e-8
    tr=read(path,'transfer')
    lookup={(t['method'],t['owner'],t['receiver']):t for t in tr}
    assert len(tr)==len(lookup)==18
    for t in tr:
        lo,hi,b0,b1,x,y=num(t,'gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct')
        v=scans[t['scan']]
        near(max(float(a['lo'])for a in v),lo);near(max(float(a['hi'])for a in v),hi)
        m=moves[int(t['receiver'])]
        near(b0,float(m['lower']));near(b1,float(m['upper']))
        near(x,max(0.,100*(lo/b1-1)));near(y,100*(hi/b0-1))
    final=read(path,'checks')
    assert final==[t for t in read(path,'convergence')if t['last']=='1']
    assert len(final)==len({(r['method'],r['owner'],r['receiver'],r['Omega'])for r in final})==54
    assert sum(int(t['controlling'])for t in final)==18
    for t in final:
        r=lookup[(t['method'],t['owner'],t['receiver'])]
        for k in ('k_kNm','d_kNsm'):near(float(r[k]),float(t[k]))
        rho,m,s=num(t,'rho mode_change step_change')
        assert m<=5.e-4 and s<=5.e-5 and 0<rho<1-m-s and t['within_diagnostics']=='1'
        assert (t['controlling']=='1')==(float(r['Omega'])==float(t['Omega']))
        if t['controlling']=='1':
            near(float(r['omega']),float(t['omega']))
            assert abs(float(t['mbc_um_N'])/float(r['gain_low'])-1.)<=2.e-5
    return (len(scans),len(witness),100*(float(moves[2]['lower'])-1.),100*(float(moves[2]['upper'])-1.))
def verify(run,ref,compare=False):
    dest=run/'anchor_results'
    chosen=tallies(dest,ref)
    if run==ROOT:
        allfiles=set(reference(dest,recursive=True))
    else:
        logs=list((run/'logs'/'fixed_anchors').glob('*.json'))
        assert len(logs)==9
        allfiles=set()
        for log in logs:
            state=json.loads(log.read_text('utf8'))
            for key,b in [('source',ROOT),('baseline',ref),('dependencies',dest),('outputs',dest)]:
                for rel,digest in state[key].items():
                    f=(b/rel).resolve()
                    assert f.is_relative_to(b.resolve())and sha(f)==digest,rel
            allfiles.update(state['outputs'])
    assert {p.relative_to(dest).as_posix() for p in dest.rglob('*.csv')}==allfiles
    if compare:
        assert all(sha(dest/q)==sha(ROOT/'anchor_results'/q)for q in allfiles)
    values=[]
    for label in ['primary','refined','locked/primary','locked/refined','discrete/refined']:
        z=dest/label
        angles(z,chosen)
        result=band(z)
        assert (result[2]>.1 or result[3]<=.1) and 0<=result[3]-result[2]<.0051
        values.append(result)
        print(label,'scans, checks, lower and upper (%)',*result)
    print('Anchor controls passed',len(allfiles),'tables',sum(a[0]for a in values),'scans',
          sum(a[1]for a in values),'witness solutions, 270 periodic checks')
if __name__=='__main__':
    if sys.flags.optimize:raise RuntimeError('Re-enable assertions.')
    p=argparse.ArgumentParser(description='Read-only, standard library consistency tests of the fixed-end controls.')
    p.add_argument('--run',type=Path,default=ROOT)
    p.add_argument('--baseline',type=Path)
    p.add_argument('--compare',type=Path)
    args=p.parse_args()
    verify(args.compare or args.run,args.baseline or args.compare or args.run,args.compare is not None)

