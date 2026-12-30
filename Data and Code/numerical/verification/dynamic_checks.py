from __future__ import annotations
from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import argparse,csv,datetime,hashlib,json,os,platform,sys,time
from pathlib import Path
from multiprocessing import get_context
from functools import lru_cache
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[var]='1'
import numpy as np
import scipy
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'guides'))
import mechanics as mech
import multiblade as mb
PROTOCOL=json.loads(Path(__file__).with_name('dynamic_checks.json').read_text(encoding='utf8'))
def records(p):
    with p.open(encoding='utf-8-sig',newline='')as fp:
        return list(csv.DictReader(fp))
def save(file,rows):
    tmp=file.with_suffix('.partial')
    with tmp.open('w',encoding='utf8',newline='')as fp:
        wr=csv.DictWriter(fp,fieldnames=rows[0].keys())
        wr.writeheader()
        wr.writerows(rows)
    tmp.replace(file)
def digest(p):
    with p.open('rb')as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()
def resolve(base,branch):
    f=base/branch
    if branch.startswith('precision_results/'):
        f=base/'acquisition_results'/branch.split('/',1)[1]
    if branch.startswith('length_effect/tight_length/'):
        f=base/'exact_control'/'length'/f.name
    if branch.startswith('length_effect/tight_stiffness/'):
        f=base/'length_effect'/'stiffness'/f.name
    return f
def branches(base):
    return sorted(f.parent.relative_to(base).as_posix() for group in PROTOCOL['groups']
             for f in (base/group).rglob('transfer.csv') if 'pilot' not in f.relative_to(base).parts)
def signatures(base,keys):
    fields={p for key in keys for p in [base/key/'transfer.csv',resolve(base,key)/'geometry.csv',resolve(base,key)/'device.csv']}
    programs=sorted(set([f for s in ['src','extension','guides','matching','verification','config','input']
              for f in (ROOT/s).rglob('*') if f.is_file() and '__pycache__' not in f.parts and not f.name.startswith('.')]))
    meta={'runs':{p.relative_to(base).as_posix():digest(p) for p in sorted(fields)},
          'code_and_inputs':{p.relative_to(ROOT).as_posix():digest(p)for p in programs},
          'python':_identity(platform.python_version()),'machine':platform.machine(),'platform':_identity(platform.platform()),
          'numpy':_identity(np.__version__),'scipy':_identity(scipy.__version__),'threads':1}
    return hashlib.sha256(json.dumps(meta,sort_keys=True).encode()).hexdigest(),meta
@lru_cache(2)
def blade(div):
    b=mb.assemble_rotor(div)
    z=mech.sr.data(5)[:,0]
    st=z-z[0]
    mesh=np.r_[(st[:-1,None]+np.diff(st)[:,None]*np.arange(div)/div).ravel(),st[-1]]
    assert abs(mesh[-1]-61.5)<1.e-11 and len(b['H'])==2*(len(mesh)-1)
    return b,mesh
@lru_cache(6)
def modes(div,speed):
    return mb.Dynamic(blade(div)[0],speed)
def torque(f,receiver):
    pts=[r for r in records(f/'geometry.csv')if int(r['profile'])==receiver and r.get('calibration','fe')=='fe']
    div=int(pts[0]['div'])
    assert all(int(v['node'])==j and int(v['div'])==div for j,v in enumerate(pts))
    x,e,fy,M=np.array([[float(t[k])for t in pts]for k in ['x_m','e_m','fy','M_m']])
    v=mech.actions(x,e)
    assert np.allclose(v.F[:,1],fy,atol=1.e-12,rtol=0.)and np.allclose(v.M,M,atol=1.e-12,rtol=0.)
    u,d=mech.values(blade(div)[1],x)
    return u.T@fy+d.T@M,div
def system(Y,om,device,k,d):


    original=mb.kc,mb.mc
    try:
        mb.kc=float(device['kc_Nm'])
        mb.mc=float(device['mc_kg'])
        return mb.MBC(Y,om,float(device['mi_kg']),1000*k,1000*d)
    finally:
        mb.kc,mb.mc=original
def process(job):
    base,key,speed,sample=job
    start=time.perf_counter()
    f=resolve(base,key)
    device={int(r['role']):r for r in records(f/'device.csv')}
    transfers=records(base/key/'transfer.csv')
    out=[]
    for receiver in [0,1]:
        g,div=torque(f,receiver)
        F=modes(div,speed)
        cache={}
        for t in transfers:
            if int(t['receiver'])!=receiver or (sample and int(t['method'])!=0):
                continue
            k,d,w,omega,lower=[float(t[k]) for k in ['k_kNm','d_kNsm','omega','Omega','gain_low']]
            sector=int(t['sector'])
            r=[0,1,-1][sector-1]
            target=bool(speed==omega)
            previous=None
            for keep in PROTOCOL['modes']:
                if keep not in cache:
                    cache[keep]=mb.build(F,g,keep)
                Y,rank,err=cache[keep]
                model=system(Y,speed,device[receiver],k,d)
                n1,n2=PROTOCOL['steps'][:2]
                a,b=model.period([n1,n2])
                radii=[a,b]
                for nstep in PROTOCOL['steps'][2:]:
                    if abs(radii[-1]-radii[-2])<=PROTOCOL['step_limit']:
                        break
                    radii.append(model.period([nstep])[0])
                jump=abs(radii[-1]-radii[-2])
                rb=radii[-1]
                diff=abs(previous-rb) if previous is not None else None
                y=model.harmonic(w,r,3) if target else None
                rel=abs(y/lower-1) if target else None
                ok=bool(diff is not None and diff<=PROTOCOL['mode_limit'] and
                        (not target or rel<=PROTOCOL['relative_gain_limit']) and
                        jump<=PROTOCOL['step_limit'] and rb+diff+jump<1.)
                final=bool(ok or keep==PROTOCOL['modes'][-1])
                out.append(dict(branch=key,geometry=f.relative_to(base).as_posix(),div=div,
                    method=int(t['method']),owner=int(t['owner']),receiver=receiver,k_kNm=k,d_kNsm=d,Omega=speed,
                    retained=keep,extra=int(rank),static_error=err,rho128=a,rho256=b,rho=radii[-1],
                    steps=PROTOCOL['steps'][len(radii)-1],step_change=jump,mode_change=diff,controlling=int(target),
                    sector=sector if target else None,omega=w if target else None,reference_um_N=lower if target else None,
                    mbc_um_N=y,rel_gain_change=rel,last=int(final),within_diagnostics=int(ok)))
                if final:
                    break
                previous=rb
    return out,dict(branch=key,Omega=speed,checks=sum(q['last']for q in out),runs=len(out),cpu_wall_s=time.perf_counter()-start)
def main():
    if sys.flags.optimize:
        raise RuntimeError('Keep assertions enabled')
    p=argparse.ArgumentParser(description='Post-selection checks for the damped periodic systems used in transfer tables.')
    p.add_argument('base',type=Path,help='Computed numerical results')
    p.add_argument('destination',type=Path,help='Dedicated output outside the source tree')
    p.add_argument('task',choices=['tests','smoke','full'])
    p.add_argument('--workers',type=int,default=min(4,os.cpu_count() or 1))
    a=p.parse_args()
    base=a.base.resolve()
    dest=a.destination.resolve()/a.task
    if dest.is_relative_to(ROOT) or dest.is_relative_to(base):
        raise ValueError('Write the supplementary checks outside the source and computation trees')
    dest.mkdir(parents=True,exist_ok=True)
    t0=time.perf_counter()
    if a.task=='tests':
        arr=mb.validate()
        save(dest/'single.csv',[dict(zip(['Omega','omega','rel_gain','rho128','rho256','rho512','reference1024','delta'],v))for v in arr])
        g,div=torque(base/'exact_control'/'length'/'30',0)
        Y,_,_=mb.build(modes(div,.75),g,12)
        aux=records(base/'exact_control'/'length'/'30'/'device.csv')[0]
        kc,mc=mb.kc,mb.mc
        m=system(Y,.75,aux,405.,120.)
        assert mb.kc==kc and mb.mc==mc
        assert abs(m.M[m.m,m.m]-float(aux['mi_kg'])-2*float(aux['mc_kg']))<1.e-10
        assert abs(m.K[m.m,m.m]-float(aux['kc_Nm'])-405000)<1.e-8
        assert abs(m.C[m.m,m.m]-120000)<1.e-10
        b=blade(div)[0];forces=b['K'].toarray()
        stat=records(base/'exact_control'/'length'/'30'/'static.csv')[0]
        res=np.linalg.solve(forces,g)
        print('Static and prescribed at the shifted arm',res[-2],stat['Cta'],g@res,stat['Caa'])
        np.testing.assert_allclose([res[-2],g@res],[float(stat['Cta']),float(stat['Caa'])],rtol=1.e-5,atol=0.)
        print('Device updates and independent one-mode reference passed')
        return
    smoke=a.task=='smoke'
    keys=PROTOCOL['trial']if smoke else branches(base)
    if not smoke:assert len(keys)==51
    token,meta=signatures(base,keys)
    checkpoint=dest/'checkpoint.json'
    if checkpoint.is_file()and json.loads(checkpoint.read_text('utf8'))['stamp']==token:
        have=json.loads(checkpoint.read_text('utf8'))['files']
        if all((dest/k).is_file() and digest(dest/k)==v for k,v in have.items()):
            print('Rechecked cached diagnostics',token)
            return
    jobs=[(base,key,om,smoke)for key in keys for om in PROTOCOL['speeds']]
    rows=[];costs=[]
    with get_context('spawn').Pool(processes=a.workers)as pool:
        for j,(data,elapsed)in enumerate(pool.imap(process,jobs)):
            rows.extend(data)
            costs.append(elapsed)
            if j%12==0:print(j+1,'/',len(jobs),elapsed['branch'],round(time.perf_counter()-t0,3),flush=True)
    terminal=[r for r in rows if r['last']]
    expected=sum(sum(int(t['method'])==0 or not smoke for t in records(base/k/'transfer.csv')) for k in keys)
    assert len(terminal)==3*expected and sum(r['controlling']for r in terminal)==expected
    pairs=[(q['branch'],q['method'],q['owner'],q['receiver'],q['Omega']) for q in terminal]
    assert len(pairs)==len(set(pairs))
    save(dest/'convergence.csv',rows)
    save(dest/'checks.csv',terminal)
    save(dest/'cost.csv',costs)
    summary={k:max(v[k]for v in terminal if v[k]is not None)for k in ['rho','mode_change','step_change','rel_gain_change','static_error']}
    summary.update(branch_count=len(keys),settings=expected,checks=len(terminal),runs=len(rows),
        exceptions=sum(1-r['within_diagnostics']for r in terminal),elapsed_s=time.perf_counter()-t0,workers=a.workers,
        utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
    print(json.dumps(summary,indent=2),flush=True)
    (dest/'summary.json').write_text(json.dumps(summary,indent=2),'utf8')
    files={k:digest(dest/k)for k in ['cost.csv','convergence.csv','checks.csv','summary.json']}
    checkpoint.write_text(json.dumps(dict(stamp=token,files=files,**meta),indent=2),'utf8')
if __name__=='__main__':
    main()
