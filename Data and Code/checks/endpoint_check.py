from pathlib import Path
import argparse, csv, itertools, math, os, re, sys, tempfile
from collections import Counter, defaultdict

for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

EPS=1.e-9

def require(flag,text):
    if not flag:
        raise ArithmeticError(text)

def read(path):
    with path.open(encoding='utf-8-sig',newline='')as fp:
        return list(csv.DictReader(fp))

def emit(path,seq):
    with path.open('x',encoding='utf8',newline='')as fp:
        writer=csv.DictWriter(fp,list(seq[0]))
        writer.writeheader()
        writer.writerows(seq)

def angle(z,size):



    a=np.abs(z)
    n=np.arange(len(z),dtype=float)
    dd=np.sum(np.outer(a,a)*(n[:,None]-n[None,:])**2)
    sampled=float(np.max(np.abs(np.fft.fft(z,n=size))))
    delta=dd*((2*np.pi/size)**2/8)
    return sampled*(1-EPS),math.sqrt(sampled**2+delta)*(1+EPS)

def cut(z,selection):
    if selection=='complete':
        return z.copy()
    centre=len(z)//2
    t={int(v)for v in re.findall(r'[+-]\d+',selection)}
    require(len(z)==2*centre+1 and all(0<abs(q)<=centre for q in t),'Unexpected order index')
    if selection.startswith('add(') or selection=='carrier':
        return np.array([x if (i-centre in t or i==centre)else 0. for i,x in enumerate(z)])
    require(selection.startswith('drop(') and len(t)==1,'Unsupported selection')
    w=z.copy()
    w[centre+t.pop()]=0.
    return w

def compare(p,q,selection):
    p,q=cut(p,selection),cut(q,selection)
    for n in [8192,16384,32768,65536]:
        a,b=angle(p,n)
        c,d=angle(q,n)
        require(0<a<=b and 0<c<=d,'Angular magnitude')
        low=(a/d-1.)*1.e6
        high=(b/c-1.)*1.e6
        sign=int(low>0.)-int(high<0.)
        if sign:
            break
    return dict(P_low=a,P_high=b,Q_low=c,Q_high=d,lower_ppm=low,upper_ppm=high,sign=sign,angles=n)

def unit():
    rng=np.random.default_rng(3731)
    count=0
    for h in [6,8,10]:
        for size in [16*2,128,8192]:
            for case in range(30):
                z=np.zeros(2*h+1,dtype=complex)
                idx=rng.choice(len(z),size=1+(case%2),replace=False)
                z[idx]=rng.normal(size=len(idx))+1j*rng.normal(size=len(idx))
                x,y=angle(z,size)
                require(x<=np.abs(z).sum()<=y,'Single or double order')
                count+=1
            z=rng.normal(size=2*h+1)+1j*rng.normal(size=2*h+1)
            x,y=angle(z,size)
            direct=np.abs(np.exp(1j*np.arange(size*8)[:,None]*(2*np.pi/(size*8))*np.arange(-h,h+1))@z).max()
            require(x<=direct<=y,'Squared interpolation')
            w=cut(z,'add(-2,+1)')
            require(np.array_equal(w[w!=0.],z[[h-2,h,h+1]])and cut(z,'drop(+2)')[h+2]==0.,'Index test')
            require(compare(w,w,'complete')['sign']==0,'Equality')
            count+=3
    print('Analytic, denser summation and signed-order tests',count,flush=True)

def sample_key(row):
    k=row['method']
    if k in ('complete','carrier'):
        return k
    a,b=int(row['n1']),int(row['n2'])
    if k=='omit':
        return f'drop({a:+d})'
    if k=='one':
        return f'add({a:+d})'
    require(k=='two','Unexpected mask')
    return f'add({a:+d},{b:+d})'

def choose(code):
    tasks=defaultdict(list)
    inputs={}
    cell=defaultdict(list)
    for folder in sorted((code/'carrier').glob('case_*')):
        for r in read(folder/'conditions.csv'):
            inputs[r['P']]=r
        for r in read(folder/'cells.csv'):
            if r['area']=='hull':
                cell[(r['P'],r['mask'])].append(r)
    peak={}
    for sub in ('common_orders/grid_*','spectral/strain*'):
        for path in sorted(code.glob(sub+'/peaks.csv')):
            for r in read(path):
                peak[r['id'],sample_key(r)]=r
    results=read(code/'carrier/classified.csv')
    chosen=Counter()
    def assign(r,tag,b,e,l,u):
        chosen[tag]+=1
        points=tasks[r['P']]
        for name,w in [('start',b),('mid',(b+e)/2),('end',e)]:
            points.append((r['selection'],tag,name,w,l,u,int(r['fixed']),None))
    for r in results:
        low,high=float(r['low']),float(r['high'])
        margin=low if r['fixed']=='1' else -high
        if (r['area']=='mean' or r['channel']!='L3') and margin<1.:
            require(margin>0.,'Unresolved reference sign')
            assign(r,'near_'+r['area'],float(r['a']),float(r['b']),low,high)
    for r in read(code/'peak_position/between.csv'):
        l,u=float(r['lower']),float(r['upper'])
        margin=l if r['fixed']=='1' else -u
        if margin<1.:
            require(margin>0.,'Unresolved refined sign')
            assign(r,'near_refined',float(r['outer_a']),float(r['outer_b']),l,u)
        if r['old']=='reversal':
            assign(r,'outside_test',float(r['outer_a']),float(r['outer_b']),l,u)
            affected=sorted([s for s in cell[r['P'],r['mask']]if int(s['direction'])!=1],key=lambda v:float(v['a']))
            s=affected[0]
            w=.5*(float(s['a'])+float(s['b']))
            require(w<float(r['outer_a']),'External control is not external')
            tasks[r['P']].append((r['selection'],'outside_test','outside',w,float(s['low']),float(s['high']),int(s['direction']),None))
    for r in read(code/'carrier_readings/branches.csv'):
        chosen['branch']+=1
        points=tasks[r['P']]
        for k in ['P','Q']:
            win=peak[r[k],r['selection']]
            for name,w in [(k+'_begin',float(r[k+'_first'])),(k+'_end',float(r[k+'_last'])),(k+'_witness',float(win['omega']))]:
                points.append((r['selection'],'branch',name,w,None,None,None,win if name.endswith('witness')else None))
    require(len(inputs)==132 and chosen==Counter(near_mean=67,near_hull=85,near_refined=170,outside_test=188,branch=188),'Diagnostic coverage')
    return tasks,inputs

def solve(source,data,work,pilot):
    from demand_scan import systems,change_order
    from demand_direct import port_reference,solve_one
    tasks,inputs=choose(source)
    finished=[]
    sites=[]
    for n,t in ([(384,100)] if pilot else itertools.product((384,576,768),(100,500))):
        with tempfile.TemporaryDirectory(dir=work)as root:
            _,rotor,_=systems(data,Path(root),n,t,(6,8,10))
        for key,studies in sorted(tasks.items()):
            r=inputs[key]
            if (int(r['n']),int(r['micro']))!=(n,t):
                continue
            args=float(r['k_kNm']),float(r['d_kNsm']),int(r['sector'])-1
            models=[change_order(rotor.system[i][float(r['speed'])],int(r['H']))for i in (0,1)]
            info={k:r[k]for k in ('P','Q','n','H','micro','command','channel')}
            pool={}
            for w in sorted({q[3]for q in studies}):
                values=[]
                for i,y in enumerate(models):
                    a,ea,ia,fa=solve_one(y,rotor.sets[i],*args,w)
                    b,eb,ib,fb=port_reference(y,rotor.sets[i],*args,w)
                    diff=float(np.linalg.norm(a[2]-b[2])/np.linalg.norm(a[2]))
                    require(diff<EPS,'Port displacement mismatch')
                    values.append(b[2])
                    sites.append(dict(**info,omega=w,route='PQ'[i],full_defect=ea,port_defect=eb,
                                      full_balance=fa,port_balance=fb,relative=diff))
                pool[w]=values
            for label,tag,name,w,l,u,sign,win in studies:
                res=compare(*pool[w],label)
                if l is not None:
                    require(max(l,res['lower_ppm'])<=min(u,res['upper_ppm']),'Interval mismatch')
                    require(not sign or sign*res['sign']>=0,'Incompatible signed result')
                flag=''
                if win is not None:
                    route=name[0]
                    value=float(win['full_witness'])
                    flag=int(res[route+'_low']<=value<=res[route+'_high'])
                    require(flag,'Frequency witness mismatch')
                finished.append(dict(**info,selection=label,diagnostic=tag,station=name,omega=w,reference_lower=l,
                                     reference_upper=u,reference_sign=sign,witness_agrees=flag,**res))
        print('Mesh and strain',n,t,'paired values',len(finished),'full path solves',len(sites),flush=True)
    emit(work/'site_checks.csv',sites)
    emit(work/'contrasts.csv',finished)
    print('Largest coefficient difference',max(r['relative']for r in sites))
    print('Directions by role',sorted(Counter((r['diagnostic'],r['station'],r['sign'])for r in finished).items()))
    require(pilot or len(finished)==(67+85+170)*3+188*4+188*6,'Coverage of cross checks')


def audit(source,folder):
    tasks,inputs=choose(source)
    counts={}
    for a,studies in tasks.items():
        c=inputs[a]
        for label,kind,role,w,l,u,sign,win in studies:
            key=a,label,kind,role
            require(key not in counts,'Duplicate planned assessment')
            counts[key]=(w,l,u,sign,win)
    require(folder.resolve(strict=True)==folder and not folder.is_symlink(),'Indirect diagnostic directory')
    require({p.name for p in folder.iterdir()}=={'contrasts.csv','site_checks.csv'},'Unexpected output')
    for p in folder.iterdir():
        require(p.resolve()==p and p.is_file(),'Unexpected file type')
    pairs=read(folder/'contrasts.csv')
    sites=read(folder/'site_checks.csv')
    expected=set()
    seen=set()
    distinct={}
    for r in pairs:
        a=r['P']
        k=a,r['selection'],r['diagnostic'],r['station']
        require(k in counts and k not in seen,'Diagnostic keys')
        seen.add(k)
        w,l,u,sign,win=counts[k]
        require(all(r[t]==inputs[a][t] for t in ('Q','channel','command','micro','n','H')),'Condition metadata')
        require(w==float(r['omega'])and int(r['angles'])in (8192,16384,32768,65536),'Frequency and phase')
        A,B,C,D=(float(r[t])for t in ('P_low','P_high','Q_low','Q_high'))
        require(0.<A<=B<math.inf and 0.<C<=D<math.inf,'Amplitude interval')
        g,h=(A/D-1.)*1.e6,(B/C-1.)*1.e6
        actual=int(g>0)-int(h<0)
        require((g,h,actual)==(float(r['lower_ppm']),float(r['upper_ppm']),int(r['sign'])),'Derived ratio')
        if sign is None:
            require(not any(r[t]for t in ('reference_lower','reference_upper','reference_sign')),'Unused reference')
        else:
            require((l,u,sign)==(float(r['reference_lower']),float(r['reference_upper']),int(r['reference_sign'])),
                    'Reference data')
            require(max(l,g)<=min(u,h) and actual*sign>=0,'Original range or direction')
        if win:
            mode=r['station'][0]
            require(r['witness_agrees']=='1' and float(r[mode+'_low'])<=float(win['full_witness'])
                    <=float(r[mode+'_high']),'Witness disposition')
        else:
            require(r['witness_agrees']=='','Witness label')
        sample=(a,r['selection'],w)
        vals=A,B,C,D
        if sample in distinct:
            require(distinct[sample]==vals,'Overlapping evaluations disagree')
        distinct[sample]=vals
        expected.update((a,w,t)for t in ('P','Q'))
    require(len(seen)==len(counts)==2846 and len(distinct)==2592,'Contrast count')
    present=set()
    for r in sites:
        a=r['P']
        k=a,float(r['omega']),r['route']
        require(k in expected and k not in present,'Station mismatch')
        present.add(k)
        require(all(r[t]==inputs[a][t] for t in ('Q','channel','command','micro','n','H')),'Model labels')
        for name,tol in [('full_defect',4.e-13),('port_defect',1.e-10),('full_balance',2.e-10),
                         ('port_balance',1.e-9),('relative',EPS)]:
            require(0<=float(r[name])<tol,'Full or port solver residual')
    require(len(sites)==508 and present==expected,'Incomplete coefficient checks')
    print('Distinct selection and frequency checks',len(distinct),'path solves',len(sites),flush=True)

def execute():
    ap=argparse.ArgumentParser(description='Independent checks of close contrasts and travelling-wave branch changes.')
    ap.add_argument('action',choices=['unit','pilot','audit','replay','build','compare'])
    ap.add_argument('--work',type=Path)
    args=ap.parse_args()
    code=Path(__file__).resolve().parents[1]
    archive=code/'endpoint_checks'
    if args.action=='unit':
        return unit()
    if args.action=='audit':
        unit()
        return audit(code,archive)
    if not args.work:
        ap.error('Select a separate work directory.')
    root=args.work.resolve()
    if root.is_relative_to(code)or code.is_relative_to(root):
        ap.error('Working and reference directories must be separate.')
    folder=root/'endpoint_checks'
    if args.action in ('build','compare'):
        source=root
        require((source/'run/results/rotors.csv').is_file(),'A fresh solve is required')
        if args.action=='build':
            from validation import project
            data=project(root)
    else:
        source=code
        data=code/'numerical'
    if args.action in ('build','replay','pilot'):
        folder.mkdir(parents=True)
        solve(source,data,folder,args.action=='pilot')
    if args.action!='pilot':
        audit(source,folder)
        if args.action in ('compare','replay'):
            from spectral_run import equal_files
            equal_files(archive,folder)
            print('Endpoint controls match the stored results')

if __name__=='__main__':
    execute()

