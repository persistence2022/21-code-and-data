from model import *
from operator_check import iterative
from concurrent.futures import ProcessPoolExecutor
from switches import design_input
from fractions import Fraction
import multiblade as mb
from factorized import factor,nodal,Factored

def speeds(level):
    if level==0:return [.75,1.,1.27]
    return sorted(set([1.]+[float(Fraction(75*level+52*j,100*level))for j in range(level+1)]))

@functools.lru_cache(maxsize=1)
def init(home,div):
    geometry=locked(home,div)
    theory=params(sr.params(home,5),geometry,'length')
    targets=design_input(home,div)[1]
    return geometry,theory,targets

def process(job):
    home,div,h,om=job
    geom,par,target=init(home,div)
    channels=[];details=[];steps=[]
    modal=nodal(geom.s.b,om)
    factors=factor(geom.s,om,geom.paths[0]['base'])
    for i,path in enumerate(geom.paths):
        y=Factored(geom.b,om,4,h,path['base'],factors)
        p=par[i]
        cached={}
        device=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
        for owner in (i,2):
            k,d=target[owner]
            base=dict(speed=om,div=div,H=h,route=i,owner=owner,k_kNm=k,d_kNsm=d)
            lines=[]
            for j in range(3):
                system=limits.System(y,p,1.,mm.rv,k,d,j)
                lo,hi,w,n,bins=limits.single_band(system,p,0.,tol=mm.cfg['full_band_rel_tol'])
                line=dict(**base,sector=j+1,low=lo,high=hi,omega=w,calls=n,intervals=len(bins),
                          left=bins[0,0],right=bins[-1,1],max_depth=int(max(bins[:,2])))
                channels.append(line);lines.append(line)
            top=max(lines,key=lambda a:a['low'])
            upper=max(q['high']for q in lines)
            w=top['omega'];j=top['sector']-1
            U,e,d0,n=iterative(y,w,r=8)
            point=ports_at(y,w,j,p,U,k,d).gain
            assert top['low']-1e-8<=point<=top['high']+1e-8
            previous=None
            for keep in dyn.PROTOCOL['modes']:
                if keep not in cached:cached[keep]=mb.build(modal,path['load'],keep)
                Y,rank,err=cached[keep]
                model=dyn.system(Y,om,device,k,d)
                ns=dyn.PROTOCOL['steps']
                rho=list(model.period(ns[:2]))
                for nstep in ns[2:]:
                    if abs(rho[-1]-rho[-2])<=dyn.PROTOCOL['step_limit']:break
                    rho.append(model.period([nstep])[0])
                jump=abs(rho[-1]-rho[-2])
                diff=None if previous is None else abs(rho[-1]-previous)
                cross=model.harmonic(w,[0,1,-1][j],3)
                rel=abs(cross/point-1.)
                ok=(diff is not None and jump<=dyn.PROTOCOL['step_limit'] and diff<=dyn.PROTOCOL['mode_limit']
                        and rel<=dyn.PROTOCOL['relative_gain_limit'] and rho[-1]+diff+jump<1.)
                steps.append(dict(**base,retained=keep,other=rank,static_err=err,rho=rho[-1],
                    step_count=ns[len(rho)-1],step_diff=jump,mode_diff=diff,point=point,mbc=cross,error=rel,accepted=int(ok)))
                if ok:break
                previous=rho[-1]
            if not ok:raise ArithmeticError(steps[-1])
            details.append(dict(**base,low=top['low'],high=upper,omega=w,sector=j+1,point=point,rho=rho[-1],
                        mbc=cross,rel=rel,residual=e,symmetry=d0,iterations=n))
    print('Speed',om,'checks',len(details),flush=True)
    return channels,details,steps,[dict(speed=om,coordinates=l,**q)for l,q in [('nodal',modal.stats),('energy',factors[-1])]]

def summary(home,div,levels,combined):
    old=design_input(home,div)[2]
    low=np.array([float(line['lower'])for line in old])
    high=np.array([float(line['upper'])for line in old])
    entries=[]
    for level in levels:
        rpm=speeds(level)
        tested=[r for r in combined if r['speed']in rpm]
        assert len(tested)==len(rpm)*4
        individual=[];common=[];extra={}
        for i,owner in [(0,0),(1,1),(0,2),(1,2)]:
            group=[r for r in tested if r['route']==i and r['owner']==owner]
            label='PQ'[i]+('_self'if owner==i else'_common')
            u=max(r['high']for r in group);l=max(r['low']for r in group)
            active=sorted(v['speed']for v in group if v['high']>=l)
            extra[label+'_min_speed']=min(active);extra[label+'_max_speed']=max(active)
            extra[label+'_n_possible']=len(active)
            extra[label+'_low']=l;extra[label+'_high']=u
            if owner==i:individual.append(u)
            else:common.append(u)
        factor=float(np.min(low[:2]/np.array(individual)))


        den_scale=float(min(1.,np.min(high[:2]/np.array(individual))))
        inherited=max(1.,low[2]*den_scale)


        lb=max(1.,low[2]*min(1.,factor));ub=max(np.array(common)/low[:2])
        assert lb<=inherited+1e-10 and inherited<=ub+1e-9
        entries.append(dict(intervals=level,speeds=len(rpm),scale_lower=factor,
            original_lower_pct=(low[2]-1.)*100.,original_upper_pct=(high[2]-1.)*100.,
            conservative_lower_pct=100.*(lb-1.),inherited_lower_pct=100.*(inherited-1.),denominator_factor=den_scale,candidate_upper_pct=100.*(ub-1.),
            max_rho=max(v['rho']for v in tested),max_rel=max(v['rel']for v in tested),**extra))
    return entries

def run(home,dest,small,workers):
    div,h=(8,6)if small else (12,8)
    levels=[0,2]if small else [0,8,32,64]
    assert all(set(speeds(x))<=set(speeds(y))for x,y in zip(levels[:-1],levels[1:]))
    jobs=[(home,div,h,om)for om in speeds(levels[-1])]
    if workers==1:data=list(map(process,jobs))
    else:
        with ProcessPoolExecutor(max_workers=min(workers,len(jobs)))as pool:data=list(pool.map(process,jobs))
    bands,checks,steps,diag=[sum([g[i]for g in data],[])for i in range(4)]
    save(dest,'factorization',diag)
    output=summary(home,div,levels,checks)
    for N,r in zip(levels,output):print(N,r['speeds'],r['conservative_lower_pct'],r['candidate_upper_pct'],flush=True)
    save(dest,'channels',bands);save(dest,'checks',checks);save(dest,'periodic_steps',steps);save(dest,'speed_levels',output)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv,int(sys.argv[3]))

