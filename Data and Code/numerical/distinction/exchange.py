from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from station import *
from scipy.optimize import brentq
from functools import lru_cache
from datetime import datetime,timezone
LEFT,RIGHT=42.,45.
CAP=.05
def solve_region(curves,eps):
    left=curves[0][0].x[0];right=curves[0][0].x[-1]
    branches=polynomials(curves,eps)
    p=[b for pair in branches for b in pair]
    events=[p[0].x,np.array([LEFT,RIGHT])]
    for b in p:events.append(roots(b.derivative()))
    for a,b in itertools.combinations(p,2):events.append(roots(PPoly(a.c-b.c,a.x,extrapolate=False)))
    u=np.unique(np.concatenate(events))


    y=np.array([[a(u),b(u)]for a,b in curves])
    heights=np.abs(y[:,0]-y[:,1])-eps*y.sum(axis=1)
    v=heights.min(axis=0)
    out=[]
    for lo,hi in [(left,LEFT),(LEFT,RIGHT),(RIGHT,right)]:
        k=np.argmax(np.where((u>=lo)&(u<=hi),v,-np.inf))
        active=','.join(str(j)for j in np.flatnonzero(heights[:,k]-v[k]<1.e-7))
        out.append((v[k],u[k],active))
    return out
def sum_range(curves):
    y=[]
    for a,b in curves:
        c=PPoly(a.c+b.c,a.x,extrapolate=False)
        pts=np.r_[c.x,roots(c.derivative()),LEFT,RIGHT]
        val=c(pts)
        y.append((val[pts<=LEFT].max(),val[pts>=RIGHT].min()))
    return max(r[0]for r in y),min(r[1]for r in y)
def direct(curves,z,eps):
    return min(normalized(curves,z,eps))
def survival(curves,z):
    return min(abs(a(z)-b(z))/(a(z)+b(z))for a,b in curves)
def analyze(curves,stage,tag,pilot=False):
    @lru_cache(None)
    def f(e):return solve_region(curves,e)
    def dif(e):u=f(e);return u[2][0]-u[0][0]
    p=f(0.);q=f(CAP)
    S0,S1=sum_range(curves)
    print(stage,tag,'central ceiling vs guaranteed',p[1][0],q[0][0],
          'inner and outer sums',S0,S1,flush=True)
    assert p[1][0]<q[0][0] and S0<S1 and dif(0.)>0>dif(CAP)
    e=brentq(dif,0.,CAP,xtol=1.e-14,rtol=1.e-14)
    x=f(e)
    assert abs(dif(e))<1.e-9 and dif(e-1.e-7)>0>dif(e+1.e-7)
    fixed=p[2][1];robust=q[0][1]
    touch=survival(curves,fixed)
    assert abs(direct(curves,fixed,touch))<1.e-8
    summary=dict(stage=stage,match=tag,middle_ceiling_nmN=p[1][0],inner_floor_nmN=q[0][0],
         max_inner_sum_nmN=S0,min_outer_sum_nmN=S1,eps_pct=100*e,
         outer_m=x[2][1],inner_m=x[0][1],half_gap_nmN=x[0][0]/(2*(1-e*e)),
         inner_active=x[0][2],outer_active=x[2][2],nominal_m=fixed,nominal_collapse_pct=100*touch,
         robust_m=robust,robust_worst_nmN=direct(curves,robust,CAP)/2.,robust_clean_nmN=direct(curves,robust,0.)/2.)
    lines=[]
    points=sorted(set([j/1000 for j in range(51)]+[.0025,e,touch]))
    for t in points:
        ash=f(t)
        a=(1.-t*t)*2.
        lines.append(dict(stage=stage,match=tag,eps_pct=100*t,inner_m=ash[0][1],outer_m=ash[2][1],
                inner_signed_nmN=ash[0][0]/a,middle_signed_nmN=ash[1][0]/a,outer_signed_nmN=ash[2][0]/a,
                adjustable_nmN=max(0.,max(u[0]for u in ash)/a),fixed_clean_nmN=max(0.,direct(curves,fixed,t)/2.),
                fixed_robust_nmN=max(0.,direct(curves,robust,t)/2.)))
    return summary,lines
def main(home):
    folder=home/'displacement'/'exchange';folder.mkdir(parents=True,exist_ok=True)
    trials=[];summaries=[];grid=[];begin=time.monotonic()
    evidence=table(home/'displacement'/'formal','designs')
    for stage,tag in [('primary','fe'),('refined','fe'),('refined','integral')]:
        s,g,c=assemble(home,stage,tag)
        summary,lines=analyze(c,stage,tag)
        print('Switch',summary['eps_pct'],'positions',summary['outer_m'],summary['inner_m'],flush=True)
        for p in evidence:
            if p['stage']==stage and p['match']==tag:
                r=min(lines,key=lambda a:abs(a['eps_pct']-float(p['eps_pct'])))
                assert abs(r['eps_pct']-float(p['eps_pct']))<1.e-10
                assert abs(r['adjustable_nmN']-float(p['half_gap_nmN']))<1.e-7
        summaries.append(summary);trials.extend(lines)

        positions=np.unique(np.r_[s.mesh,np.linspace(0.,s.L,500)])
        for name,e in [('clean',0.),('at_switch',summary['eps_pct']*.01),('cap',CAP)]:
            r=normalized(c,positions,e)
            for j,z in enumerate(positions):
                grid.append(dict(stage=stage,match=tag,choice=name,eps_pct=100*e,x_m=z,
                    minimum_signed_nmN=r[:,j].min()/2.,**{'h'+str(round(100*cfg['tip_projection_m'][i])):v/2. for i,v in enumerate(r[:,j])}))
    save(folder,'critical',summaries);save(folder,'branches',trials);save(folder,'envelopes',grid)
    stamp=home/'logs'/'displacement'/'formal.json'
    src=[HERE/'station.py',HERE/'exchange.py']
    def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
    sig=dict(sources={f.relative_to(BASE).as_posix():sha(f)for f in src},
            inputs={'displacement/formal/designs.csv':sha(home/'displacement/formal/designs.csv')},
            upstream=json.loads(stamp.read_text('utf8'))['key'],packages={q:_identity(version(q))for q in ['numpy','scipy']})
    key=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
    artifact=dict(signature=sig,key=key,outputs={f.name:sha(f)for f in sorted(folder.glob('*.csv'))},
                 elapsed_s=time.monotonic()-begin,ended=datetime.now(timezone.utc).isoformat(timespec='seconds'))
    (stamp.parent/'exchange.json').write_text(json.dumps(artifact,indent=2)+'\n','utf8')
if __name__=='__main__':
    folder=Path(sys.argv[1]).resolve()
    if sys.flags.optimize or folder.is_relative_to(BASE):raise ValueError('Separate output directory and active checks required')
    main(folder)

