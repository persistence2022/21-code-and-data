from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
from scipy.interpolate import PPoly,CubicHermiteSpline
from scipy.optimize import minimize_scalar
import numpy as np
import sys,time,itertools,hashlib,json,platform,os
from importlib.metadata import version
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/'equal'))
from construction import cfg,basis,values,Pair,rank,product,stations,trace,table,save
from solve import device_geom

def curve(s,path):
    q=np.r_[0.,0.,1.e9*(s.U@path['coord'])]
    a=CubicHermiteSpline(s.mesh,q[::2],q[1::2],extrapolate=False)

    u=values(s.mesh,stations())[0]@q[2:]
    assert max(abs(u-a(stations())))<2.e-10
    y=np.r_[s.mesh,roots(a.derivative())]
    assert min(a(y))>=-1.e-9
    return a

def curve_exact(s,path,z):


    x=np.array([p['x_m']for p in path['points']])
    e=path['arm']
    ans=0.
    for i,(a,b) in enumerate(zip(x[:-1],x[1:])):
        if z<=a:break
        c=1./np.hypot(1.,(e[i+1]-e[i])/(b-a))
        b=min(b,z);u=np.r_[a,s.st[(s.st>a)&(s.st<b)],b]
        EI=np.interp(u,s.st,s.EI)
        ans+=c*product(u,z-u,np.interp(u,x,e),EI)
    return ans*1.e9

def assemble(home,stage,model,only=None):
    s=basis(5,cfg['mesh'][stage][0])
    curves=[];groups=[]
    for i,h in enumerate(cfg['tip_projection_m']):
        if only is not None and i!=only:continue
        folder=home/'equal_observations'/stage/str(round(100*h))
        rows=[r for r in table(folder,'geometry')if r['calibration']==model and r['profile']=='0']
        x=np.array([float(r['x_m'])for r in rows])
        e=np.array([float(r['e_m'])for r in rows])
        g=device_geom(s,x,h,e,str(i),model)
        curves.append([curve(s,path)for path in g.paths])
        groups.append(g)
    return s,groups,curves
def roots(pp):
    v=pp.roots(discontinuity=False,extrapolate=False)
    return v[np.isfinite(v)]
def polynomials(curves,eps):
    return [[PPoly(a.c/(1.+eps)-b.c/(1.-eps),a.x,extrapolate=False)
             for a,b in ((g,t),(t,g))]for g,t in curves]
def margins(c,xs):
    return np.array([np.maximum(a(xs),b(xs))for a,b in c])
def normalized(curves,xs,eps):


    y=np.array([[a(xs),b(xs)]for a,b in curves])
    return np.max(y,axis=1)/(1.+eps)-np.min(y,axis=1)/(1.-eps)
def solve(curves,eps,dense):
    branches=polynomials(curves,eps)
    p=[b for pair in branches for b in pair]
    events=[p[0].x]
    for b in p:events.append(roots(b.derivative()))
    for a,b in itertools.combinations(p,2):events.append(roots(PPoly(a.c-b.c,a.x,extrapolate=False)))
    points=np.unique(np.concatenate(events))
    v=margins(branches,points).min(axis=0)
    j=int(np.argmax(v));x=points[j];gap=v[j]
    ref=normalized(curves,dense,eps).min(axis=0)
    k=int(np.argmax(ref))
    best=ref[k];location=dense[k]


    choices=np.flatnonzero((ref[1:-1]>=ref[:-2])&(ref[1:-1]>=ref[2:])&
                             ((ref[1:-1]>ref[:-2])|(ref[1:-1]>ref[2:])))+1
    for i in choices:
        start=dense[i]

        z=minimize_scalar(lambda t:-normalized(curves,start+t,eps).min(),method='bounded',
              bounds=(dense[i-1]-start,dense[i+1]-start),options=dict(xatol=1.e-13))
        if -z.fun>best:best=-z.fun;location=start+z.x
    assert abs(gap-best)<1.e-5,(eps,gap,best,x,location)
    assert gap>=-1.e-8
    return dict(eps_pct=eps*100.,position_m=x,x_over_L=x/points[-1],
        min_gap_nmN=gap,half_gap_nmN=max(0.,gap/2.),positive=int(gap>1.e-8),
        events=len(points),max_grid_nmN=ref[k],grid_refined_nmN=best,
        second_position_m=location,crosscheck_nmN=abs(best-gap))

def assess_rank(s,g,z):
    q=Pair(s,g.x)
    row=(values(s.mesh,[z])[0]@s.U@q.P)[0]
    data=[]
    for path in g.paths:
        e=path['arm']
        obs,J=q.raw(e)
        w,M=q.projection(e)
        full=np.vstack([J/obs[:,None],row@M/(row@w)])
        r=rank(J/obs[:,None]);value=rank(full)
        n=np.linalg.svd(J/obs[:,None],full_matrices=True)[2][-1]
        data.append(dict(side=path['record']['profile'],three_rank_fraction=r,four_rank_fraction=value,
                    tangent_sensitivity=abs(row@M@n)*1.e9,tip_change=abs(s.t@q.P@M@n)*1.e9))
    return data

def unit_tests():


    x=np.array([0.,1.])
    def poly(*a):return PPoly(np.array(a,dtype=float)[:,None],x,extrapolate=False)
    z=poly(0,0,0,0)
    a=poly(0,0,1,0);b=poly(0,0,-1,1)
    r=solve([[a,z],[b,z]],0.,np.linspace(0.,1.,1001))
    assert abs(r['position_m']-.5)<1.e-11 and abs(r['half_gap_nmN']-.25)<1.e-12

    c=poly(0,-2,2,0);r=solve([[c,z]],0.,np.linspace(0.,1.,1001))
    assert abs(r['position_m']-.5)<1.e-11
    r=solve([[a,poly(0,0,1.05,0)]],.04,np.linspace(0.,1.,1001))
    assert not r['positive']
    print('Known extrema, crossings and overlap passed.')

def study(home,mode):
    pilot=mode=='smoke'
    directory=home/'displacement'/('pilot'if pilot else'formal')
    folder=home/'logs'/'displacement';folder.mkdir(parents=True,exist_ok=True)
    start=time.monotonic()
    choices=[('pilot','fe')]if pilot else [('primary','fe'),('refined','fe'),('refined','integral')]
    bycase=[1]if pilot else list(range(4))
    args=[(home/'equal_observations'/stage/str(round(100*cfg['tip_projection_m'][i]))/'geometry.csv')
         for stage,tag in choices for i in bycase]
    files=[f for d in ['src','extension','guides','matching','input','config','equal','acquisition']
           for f in sorted((BASE/d).iterdir())if f.suffix in ['.csv','.py','.json']and not f.name.startswith(('plot','verify'))]
    files+=[HERE/'station.py']
    def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
    sig=dict(sources={v.relative_to(BASE).as_posix():sha(v)for v in files},inputs={q.relative_to(home).as_posix():sha(q)for q in args},
        mode=mode,platform=_identity(platform.platform()),python=_identity(sys.version),packages={q:_identity(version(q))for q in ['numpy','scipy','pandas']})
    key=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
    record=folder/(directory.name+'.json')
    def hashes():return {v.name:sha(v)for v in sorted(directory.glob('*.csv'))}
    if record.exists():
        info=json.loads(record.read_text('utf8'))
        if info['key']==key and hashes()==info['outputs']:print('Station results reused',flush=True);return
    steps=[0.,.01]if pilot else sorted(set([k/1000. for k in range(51)]+[.0025]))
    profiles=[];designs=[];controls=[];ranks=[];fixed={}
    for stage,tag in choices:
        s,groups,curves=assemble(home,stage,tag,1 if pilot else None)
        grid=np.linspace(0.,s.L,40001)
        x=np.unique(np.r_[s.mesh,np.linspace(0.,s.L,501)])
        for i,((g,t),j)in enumerate(zip(curves,bycase)):
            for r,a,b in zip(x,g(x),t(x)):
                profiles.append(dict(stage=stage,match=tag,tip=cfg['tip_projection_m'][j],x_m=r,
                           x_over_L=r/s.L,guide_nmN=a,straight_nmN=b,change_nmN=a-b))
        for e in steps:
            obj=solve(curves,e,grid)
            x0=fixed.setdefault(e,obj['position_m'])

            for criterion,z in [('adaptive',obj['position_m']),('primary',x0),('installed',fixed[0.])]:
                actual=normalized(curves,z,e)
                exact=np.array([[curve_exact(s,path,z)for path in g.paths]for g in groups])
                exact_gap=np.max(exact,axis=1)/(1+e)-np.min(exact,axis=1)/(1-e)
                for j,i in enumerate(bycase):
                    controls.append(dict(stage=stage,match=tag,eps_pct=100*e,test=criterion,tip=cfg['tip_projection_m'][i],
                       position_m=z,guide_nmN=curves[j][0](z).item(),straight_nmN=curves[j][1](z).item(),
                       gap_nmN=actual[j],exact_guide_nmN=exact[j,0],exact_straight_nmN=exact[j,1],exact_gap_nmN=exact_gap[j]))
                if criterion=='adaptive':assert abs(min(actual)-obj['min_gap_nmN'])<1.e-8
                obj[criterion+'_gap_nmN']=min(actual);obj[criterion+'_integral_nmN']=min(exact_gap)
                if criterion=='installed' and e==0.:
                    for j,i in enumerate(bycase):
                        for r in assess_rank(s,groups[j],z):
                            ranks.append(dict(stage=stage,match=tag,tip=cfg['tip_projection_m'][i],position_m=z,**r))
            designs.append(dict(stage=stage,match=tag,**obj))
        print(stage,tag,len(steps),'conditions','zero-error solution',designs[-len(steps)]['position_m'],
              designs[-len(steps)]['half_gap_nmN'],flush=True)
    for n,rows in [('designs',designs),('checks',controls),('profiles',profiles),('jacobian',ranks)]:
        save(directory,n,rows)
    result=dict(key=key,signature=sig,outputs=hashes(),elapsed_s=time.monotonic()-start)
    last=record.with_suffix('.partial');last.write_text(json.dumps(result,indent=2)+'\n','utf8');last.replace(record)
    print('Maximum independent discrepancy',max(z['crosscheck_nmN']for z in designs),'nm/N')
    print('Minimum local singular ratio',min(z['four_rank_fraction']for z in ranks))
    print('Elapsed seconds',round(result['elapsed_s'],3))
if __name__=='__main__':
    run=Path(sys.argv[1]).resolve()
    mode=sys.argv[2]
    if sys.flags.optimize or run.is_relative_to(BASE):raise ValueError('Enable assertions and use separate run folder')
    assert mode in ['tests','smoke','full']
    unit_tests()
    if mode!='tests':study(run,mode)

