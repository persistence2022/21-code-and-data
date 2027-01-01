from pathlib import Path
from itertools import product
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor
import sys,copy,time
import numpy as np
from information import need,signed,get_ends,endpoints,command,reference,sectorname,eg,limits,mm,save,jobs
from joint import unloaded,peak_bounds,norm,solve_physical,load,N

B0=(25,53)
MODELS=((12,8),(16,10))
def speedset():
    records=load(Path(__file__).resolve().parents[1]/'operating/results/governing.csv')
    values=sorted({float(r['Omega'])for r in records if int(r['n'])==576 and int(r['external'])==0})
    extra=[om for om in values if om not in (.75,1.,1.27)]
    need(len(values)==66 and len(extra)==63 and np.max(abs(np.asarray(extra)-np.linspace(.75,1.27,65)[1:-1]))<1.e-13,'Interior speeds')
    return extra

def choices(folder):
    values=load(folder/'policy_ends.csv')
    rows=[]
    for r in values:
        if int(r['b'])in B0 and r['policy']=='identified':
            rows.append(dict(b=int(r['b']),c=int(r['c']),path=r['path'],k=float(r['k']),d=float(r['d'])))
    need(len(rows)==8,'Two clipped controls')
    return rows

def coefficients(rows,i):
    policies={b:get_ends([v for v in rows if v['b']==b],i)for b in B0}
    angles=np.vstack(list(policies.values()))
    lower=np.min(angles,axis=0)*.999
    upper=np.max(angles,axis=0)*1.001
    centre=.5*(lower+upper)
    half=.5*(upper-lower)
    yield 'outer',centre,half,[(0,0,a,b,c,centre+[np.sign(a)*half[0],np.sign(b)*half[1]])
                            for a,b,c in product(signed(1000),signed(1000),signed(100))]
    for radius,(first,last)in policies.items():
        centre=(first+last)*.5
        half=abs(last-first)*.5
        extent=half+(centre+half)*.001
        pts=[(c,z,a,b,c+z,command(c,radius,first,last)*(1.+1.e-6*np.array([a,b])))
             for c,z,a,b in product(endpoints(radius),signed(radius),signed(1000),signed(1000))]
        yield str(radius),centre,extent,pts

def assess(y,p,ref,j,common,parameters):
    mode,centre,extent,pts=parameters
    base=dict(**common,mode=mode)
    radii=np.r_[extent,p.mi*mm.rv*1.e-4]
    k,d=centre
    s=limits.System(y,p,1.,mm.rv,k,d,j)
    outer=mode=='outer'
    intervals=eg.cover(s,p.kc,ref[0]*(4.e-5 if outer else 1.1e-5),radii=radii)
    slabs=[dict(**base,**a)for a in intervals]
    inc=max(t['increment']for t in intervals)
    vertices=[]
    for c,z,sk,sd,dm,kd in pts:
        v=copy.copy(p)
        v.mi*=1.+1.e-6*dm
        low,high,count,w=peak_bounds(y,v,*kd,j,False,tol=2.e-6 if outer else 2.e-7)
        vertices.append(dict(**base,c=c,residual_ppm=z,sk=sk,sd=sd,dm=dm,k=kd[0],d=kd[1],
                      low=low,high=high,segments=count,omega=w))
    lead=max(vertices,key=lambda t:t['low'])
    g,_,_,err=solve_physical(y,p,p.mi*mm.rv*(1.+lead['dm']*1.e-6),lead['k']*1000.,lead['d']*1000.,j,lead['omega'],external=0)
    val=norm(g[0])
    need(lead['low']-1.e-7<=val<=lead['high']+1.e-7 and max(err)<1.e-9,'Interior speed reconstruction')
    upper=max(t['high']for t in vertices)+inc
    summary=dict(**base,k0=k,d0=d,dk=radii[0],dd=radii[1],mhalf=radii[2],
       ref_lo=ref[0],ref_hi=ref[1],remainder=inc,lower=lead['low'],upper=upper,
       excess_hi=1.e6*(upper/ref[0]-1.),slabs=len(slabs),direct=val,residual=max(err),omega=lead['omega'])
    return summary,vertices,slabs

def solve(job):
    div,h,om,lines=job
    start=time.perf_counter()
    yy,p,_=unloaded(div,h,(om,),keep=8)
    ref=reference(SimpleNamespace(p=p,n=div*48))
    groups=[[],[],[]]
    for i,j in product((0,1),range(3)):
        common=dict(n=div*48,H=h,Omega=om,path='PQ'[i],sector=sectorname(j))
        for parameters in coefficients(lines,i):
            q,v,z=assess(yy[i,om],p[i],ref,j,common,parameters)
            groups[0].append(q)
            groups[1].extend(v)
            groups[2].extend(z)
            if q['mode']=='outer'and q['excess_hi']<=896.:break
    data=groups[0]
    print('Speed',div*48,om,len(data),round(max(q['excess_hi']for q in data),4),
          round(max(q['excess_hi']for q in data if q['mode']!='outer'),4)if len(data)>6 else '',round(time.perf_counter()-start,2),flush=True)
    return groups

def sweep(folder,small=False):
    lines=choices(folder)
    speeds=speedset()
    if small:speeds=[speeds[0],speeds[-1],speeds[len(speeds)//2]]
    tasks=[(div,h,om,lines)for (div,h),om in product(MODELS,speeds)]
    outcomes=[[],[],[]]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        for v in pool.map(solve,tasks):
            for items,values in zip(outcomes,v,strict=True):items.extend(values)
    for table,block in zip(('channels','vertices','segments'),outcomes,strict=True):
        save('speed_'+table+'.csv',block)

if __name__=='__main__':sweep(Path(sys.argv[1]).resolve(strict=True),'--small' in sys.argv)
