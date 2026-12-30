from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import sys,os,csv,json,time,hashlib,platform,shutil,tempfile,importlib.metadata,copy
from itertools import product
import numpy as np
from numpy.linalg import norm
from demand_bound import Band,measure,need,enclosure,NAMES,BASE,HERE
from demand_direct import solve_one,port_reference
from demand_test import unit
ANCHORS=((384,6,100),(384,6,500),(576,8,100),(576,8,500),(768,8,500))
SPEEDS=(.75,1.,1.27)
ORDERS=(6,8,10)
LABELS=('P','Q','joint','retain')
TOL=4.e-6
NPH=2048
FILES=('models','settings','leaves','channels','peaks','spectra','sampled','solver_check')
def read(file):
    with file.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def emit(file,values):
    need(values,('Empty output',file.name))
    with file.open('x',encoding='utf-8',newline='')as f:
        w=csv.DictWriter(f,list(values[0]))
        w.writeheader()
        w.writerows(values)
def sha(f):
    with Path(f).open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def digest(x):
    return hashlib.sha256(json.dumps(x,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
def tag(n,h,r):return f'n{n}_H{h}_T{r}'
def settings(data,n,h,r,tiny=False):

    def get(nn,hh,label):
        j=LABELS.index(label)
        f=data/'balance_results'/tag(nn,hh,r)/'spring.csv'
        group=sorted([row for row in read(f) if
                      (int(row['method']),int(row['owner']))==((0,j) if j<3 else (1,2))],
                     key=lambda row:int(row['receiver']))
        need([item['receiver'] for item in group]==['0','1'],('Matched records',f,j))
        need(all(group[0][k]==group[1][k]for k in ('k_kNm','d_kNsm')),'Different physical commands')
        return group
    local=(n,h,r)in ANCHORS
    for label in LABELS if local else ('retain',):
        if tiny and label!='retain':continue
        if local:group=get(n,h,label)
        else:group=get(576,8,label)
        if label=='retain':
            ref=get(576,8,label)
            need(all(ref[0][k]==group[0][k]for k in ('k_kNm','d_kNsm')),'Retained command drift')
        yield label,group,local,int(label=='retain' or (label=='joint' and n==576 and h==8))
    if (n,h)!=(576,8) and not tiny:yield 'reference',get(576,8,'joint'),False,1

def caseplan(profile):
    if profile=='pilot':return [(192,100,(5,))]
    if profile=='contrast':return [(576,500,(8,))]
    need(profile=='full','Profile')
    return [(n,t,ORDERS)for n,t in product((384,576,768),(100,500))]
def identity(data,profile):



    def files(folder,keys):
        return {p.relative_to(folder).as_posix():sha(p)for p in sorted(set(keys))if p.is_file()}
    impl=files(HERE,[HERE/f'demand_{q}.py'for q in ('bound','direct','test','scan')])
    need(len(impl)==4,'Missing source')
    codes=files(BASE,[x for x in BASE.rglob('*.py')if 'plots'not in x.relative_to(BASE).parts]+
                list((BASE/'input').rglob('*'))+list((BASE/'config').rglob('*'))+
                [x for x in BASE.rglob('*.json')if len(x.relative_to(BASE).parts)<=2 and x.parent.name!='logs'])

    sources=files(data,[p for p in data.rglob('*') if p.suffix in {'.csv','.json','.npz','.txt'}
                 and 'logs'not in p.relative_to(data).parts and 'plots'not in p.relative_to(data).parts])
    env={'system':platform.platform(),'py':sys.version,'exe':sha(sys.executable),
         'packages':{k:importlib.metadata.version(k)for k in ('scipy','numpy','pandas','mpmath')},
         'threads':[os.getenv(k)for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS')],
         'numerics':str(np.__config__.show(mode='dicts'))}
    return {'solver':digest(codes),'code':digest(impl),'tables':digest(sources),'runtime':digest(env),
            'design':digest([caseplan(profile),TOL,NPH,NAMES,SPEEDS,ANCHORS])}

def systems(data,folder,n,t,hset):
    sys.path.insert(0,str(BASE))
    from balance_rotor import OffsetMatch,Rotor,shared_configuration
    from model import mm
    trial=OffsetMatch(data,n//48).checked(t,folder)
    shared_configuration(trial.parameters)
    z=Rotor(trial,max(hset),folder)
    need(all(sorted(c)==list(SPEEDS)for c in z.system),'Speed grid change')
    for i,p in enumerate(z.sets):
        for a,b,key in ANCHORS:
            if (a,key)!=(n,t):continue
            ref=read(data/'balance_results'/tag(a,b,key)/'device.csv')
            v=next(row for row in ref if int(row['role'])==i)
            for name,s in zip(('kc_Nm','mc_kg','mi_kg'),(p.kc,p.mc,p.mi*mm.rv)):
                need(abs(float(v[name])/s-1.)<1e-10,('Physical parameters',i,name))
    need(trial.report['n_el']==n and trial.report['micro']==t,'Matched geometry')
    return trial,z,mm.rv

def change_order(original,h):

    y=copy.copy(original)
    y.N=h
    y.orders=np.arange(-h,h+1)
    y.L=len(y.orders)
    return y

def channel_code(n,h,t,name,i,io,j):
    return f'{n}_{h}_{t}_{name}_{i}_{io}_{j+1}'
def row_bounds(raw):
    down,up=measure(raw[None,:,:],np.arange(-(raw.shape[-1]//2),raw.shape[-1]//2+1),16384)
    return down[0],up[0]

def station(y,p,command,j,w,code,rows,perf,source=None,compare=False,repeat=1):
    k,d=command
    a=(y,p,k,d,j,w)
    def run(fun):
        t=time.perf_counter()
        raw=fun(*a)
        return raw,time.perf_counter()-t
    ti=[]
    for r in range(repeat):
        if not compare:
            (x,e,iterations,eff),one=run(solve_one)
            break
        if r%2==0:(legacy,ref,ia,ib),reference=run(port_reference)
        (x,e,iterations,eff),one=run(solve_one)
        if r%2!=0:(legacy,ref,ia,ib),reference=run(port_reference)
        diff=norm(legacy-x,axis=1)/norm(legacy,axis=1)
        need(diff.max()<1e-8,('Port and uncondensed solves',code,w,diff))
        ti.append((ref,ia,ib,diff))
        perf.append(dict(id=code,omega=w,replicate=r,first='single'if r%2 else 'port',
                         port_s=reference,single_s=one))
    lo,up=row_bounds(x)
    if compare:
        dd=np.max([t0[3]for t0 in ti],axis=0)
        rows['solver_check'].append(dict(id=code,omega=w,repeats=len(ti),tip_rel=dd[0],
            elastic_rel=dd[1],stroke_rel=dd[2],defect=e,balance=eff,port_residual=max(t0[0]for t0 in ti)))
    if source is not None:
        need(abs(lo[0]/float(source['gain_um_per_N'])-1)<1e-9,'Tip witness')
        for q,field,unit in [(1,'spring','N'),(2,'stroke','um')]:
            need(lo[q]<=float(source[field+'_high_'+unit+'_per_N'])*(1+1.e-9) and
                 up[q]>=float(source[field+'_low_'+unit+'_per_N'])*(1-1.e-9),'Device witness')
        rows['sampled'].append(dict(id=code,omega=w,tip=lo[0],elastic_lo=lo[1],elastic_hi=up[1],
                               stroke_lo=lo[2],stroke_hi=up[2],residual=e,balance=eff))
    return x,lo,up,e,iterations,eff

def scan_channel(y,p,command,j,code,rows,perf,old,compare,extra,tolerance):
    k,d=command
    kernel=Band(y,p,k,d,j,phases=NPH)
    leaves,L,U=enclosure(kernel,tolerance=tolerance)
    lo=L.max(0)
    hi=U.max(0)
    ii=np.argmax(L,axis=0)
    for z,(m0,lev,w,h,val)in enumerate(leaves):
        low,upper,gamma,den,err0,rem,proj,cl,ch,_=val
        out=dict(id=code,a=w-h,b=w+h,depth=lev,gamma=gamma,margin=den)
        for q,key in enumerate(NAMES):
            out[key+'_low']=low[q]
            out[key+'_high']=upper[q]
        rows['leaves'].append(out)
    if old is not None:
        station(y,p,command,j,float(old['omega']),code,rows,perf,old,True,2)
    if compare:

        station(y,p,command,j,extra,code,rows,perf,None,True,2)
    calls={}
    for q,key in enumerate(NAMES):
        idx=ii[q]
        i0,level,freq,hw,val=leaves[idx]
        eligible=U[:,q]>=lo[q]
        possible=np.flatnonzero(eligible)
        rows['channels'].append(dict(id=code,quantity=key,lower=lo[q],upper=hi[q],frequency=freq,
            first=leaves[possible[0]][2]-leaves[possible[0]][3],last=leaves[possible[-1]][2]+leaves[possible[-1]][3],
            possible_count=len(possible),disjoint_runs=1+sum(np.diff(possible)>1),leaves=len(leaves),
            centre_spatial=val[4][q],peak_tile_tail=val[5][q],peak_tile_spatial=val[6][q]))
        if q>=3:continue
        if freq not in calls:
            calls[freq]=station(y,p,command,j,freq,code,rows,perf)
            amps=calls[freq][0]
            for m,t1,f1,u1 in zip(y.orders,*amps,strict=True):
                rows['spectra'].append(dict(id=code,omega=freq,order=m,tip_re=t1.real,tip_im=t1.imag,
                    force_re=f1.real,force_im=f1.imag,stroke_re=u1.real,stroke_im=u1.imag))
        x,at,above,e,it,bal=calls[freq]
        delta=norm(val[-1]-x,axis=1)
        need(np.all(delta<=val[4][[0,5,6]]+norm(x,axis=1)*5e-10),('Full state projection',code,delta,val[4]))
        need(np.all(at<=val[1]*(1+5e-10)) and np.all(above>=val[0]*(1-5e-10)),('Recovered values',code,freq))
        rows['peaks'].append(dict(id=code,quantity=key,omega=freq,tip=at[0],
                elastic_lo=at[1],elastic_hi=above[1],stroke_lo=at[2],stroke_hi=above[2],
                error_tip=delta[0],error_force=delta[1],error_stroke=delta[2],
                bound_tip=val[4][0],bound_force=val[4][5],bound_stroke=val[4][6],
                residual=e,iterations=it,equilibrium=bal))
    if old is not None:need(float(old['gain_um_per_N'])<=hi[0]*(1+1.e-9),'Archived peak exceeds upper bound')
    return len(leaves)

def compute(data,folder,cfg,profile,tolerance):
    n,t,hset=cfg
    elapsed=time.perf_counter()
    assembly=folder/'equilibrium'
    assembly.mkdir()
    trial,z,rv=systems(data,assembly,n,t,hset)
    perf=[]
    rows={k:[]for k in FILES}
    print('Matched tangent',n,t,round(time.perf_counter()-elapsed,3),flush=True)
    for i,p in enumerate(z.sets):
        mat=trial.report
        rows['models'].append(dict(n=n,micro=t,receiver=i,tension_N=mat['tension_N'],kc_Nm=p.kc,mc_kg=p.mc,
                mi_kg=p.mi*rv,match_error=mat['scaled_residual'],min_stiffness=mat['min_stiffness'],
                static_defect=mat['max_independent'],height_m=mat['height_m'],length_m=mat['length_m']))
    for h in hset:
        start=time.perf_counter()
        for label,rr,is_local,on_grid in settings(data,n,h,t,profile=='pilot'):
            command=tuple(float(rr[0][w])for w in ('k_kNm','d_kNsm'))
            kt,dt=rr[0]['k_kNm'],rr[0]['d_kNsm']
            for i in (0,1):
                for io,om in enumerate(SPEEDS):
                    y=change_order(z.system[i][om],h)
                    for j in range(3):
                        code=channel_code(n,h,t,label,i,io,j)
                        old=rr[i] if is_local and (om,j+1)==(float(rr[i]['Omega']),int(rr[i]['sector']))else None
                        wide=(label=='retain'and h==hset[-1])
                        extra=(5.,7.,9.)[(j+io+i)%3]
                        count=scan_channel(y,z.sets[i],command,j,code,rows,perf,old,wide,extra,tolerance)
                        rows['settings'].append(dict(id=code,case=tag(n,h,t),n=n,H=h,micro=t,
                            tension_N=trial.report['tension_N'],command=label,
                            paired=int(is_local),reference=on_grid,receiver=i,Omega=om,sector=j+1,
                            k_kNm=kt,d_kNsm=dt,archived_tip=int(old is not None),
                            leaves=count,max_rel_gap=tolerance))
            print('Computed',tag(n,h,t),label,len(rows['settings']),'channels',round(time.perf_counter()-start,2),flush=True)
    for name,vals in rows.items():
        if name=='sampled'and not vals:
            need(not any((n,h,t) in ANCHORS for h in hset),'Missing archived witnesses')
            with (folder/'sampled.csv').open('x',encoding='utf8',newline='')as f:
                csv.writer(f).writerow(['id','omega','tip','elastic_lo','elastic_hi','stroke_lo','stroke_hi','residual','balance'])
            continue
        emit(folder/(name+'.csv'),vals)
    emit(folder/'profile.csv',perf)
    return dict(case=f'mesh{n}_T{t}',channels=len(rows['settings']),leaves=len(rows['leaves']),wall=time.perf_counter()-elapsed)

def cached(folder,signature):
    receipt=folder/'complete.json'
    if not receipt.is_file():return False
    rec=json.loads(receipt.read_text('utf8'))
    if rec['signature']!=signature:return False
    files={p.relative_to(folder).as_posix():sha(p) for p in sorted(folder.rglob('*')) if p.is_file()and p!=receipt}
    return bool(files)and files==rec['outputs']
def run_one(bundle):
    data,target,cfg,profile,source,tolerance=bundle
    n,t,h=cfg
    key=digest([source,cfg,profile,tolerance])
    location=target/f'mesh{n}_T{t}'
    if location.exists():
        if not cached(location,key):raise RuntimeError('Checkpoint mismatch. Use a separate cache for changed inputs.')
        print('Verified checkpoint',n,t,flush=True)
        return location
    with tempfile.TemporaryDirectory(prefix='tangent_',dir=target)as parent:
        work=Path(parent)/'build'
        work.mkdir()
        record=compute(data,work,cfg,profile,tolerance)
        checks={p.relative_to(work).as_posix():sha(p)for p in sorted(work.rglob('*'))if p.is_file()}
        record.update(signature=key,dependencies=source,outputs=checks)
        (work/'complete.json').write_text(json.dumps(record,indent=1),encoding='utf8')
        need(cached(work,key),'Cache self-test')
        work.rename(location)
    return location

def generate(data,output,cache,profile='full',workers=2,tolerance=TOL):
    data=Path(data).resolve(strict=True)
    output=Path(output).resolve()
    cache=Path(cache).resolve()
    need(not output.exists()or(output.is_dir()and not any(output.iterdir())),'Choose a new destination')
    for x in (output,cache):
        for source in (data,HERE.parent):
            need(not x.is_relative_to(source) and not source.is_relative_to(x),'Write outside the reference')
    need(not output.is_relative_to(cache) and not cache.is_relative_to(output),'Separate cache and result paths')
    need(0<tolerance<=1.e-5,'Resolution request')
    output.mkdir(exist_ok=True,parents=True)
    cache.mkdir(exist_ok=True,parents=True)
    tests=unit()
    sources=identity(data,profile)
    configs=caseplan(profile)
    jobs=[(data,cache,k,profile,sources,tolerance)for k in configs]
    if len(configs)>1 and workers>1:
        with ProcessPoolExecutor(max_workers=min(3,workers))as pool:
            futures=[pool.submit(run_one,job)for job in jobs]
            locations=[f.result()for f in futures]
    else:locations=list(map(run_one,jobs))
    need(sources==identity(data,profile),'Source changed during execution')
    emit(output/'benchmarks.csv',tests)
    for name in FILES:
        target=output/(name+'.csv')

        with target.open('xb')as dest:
            head=None
            for folder in locations:
                with (folder/(name+'.csv')).open('rb')as f:
                    keys=f.readline()
                    if head is None:
                        head=keys
                        dest.write(keys)
                    need(keys==head,('Table header',name))
                    shutil.copyfileobj(f,dest)
    print('Complete',profile,len(read(output/'settings.csv')),'channel cases',flush=True)
    return output

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Output-specific peak checks for a prescribed cyclic tip force, with a separate fixed-command mesh study.')
    p.add_argument('--data',type=Path,default=BASE)
    p.add_argument('--results',type=Path,required=True)
    p.add_argument('--cache',type=Path,required=True)
    p.add_argument('--workers',type=int,default=2)
    p.add_argument('--profile',choices=('pilot','contrast','full'),default='full')
    p.add_argument('--tol',type=float,default=TOL)
    a=p.parse_args()
    generate(a.data,a.results,a.cache,a.profile,a.workers,a.tol)

