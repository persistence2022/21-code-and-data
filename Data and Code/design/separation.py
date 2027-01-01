from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from policy_check import read,index,lookup,require,ppm
from information import save,geometry,mm,jobs,command
from joint import norm,solve_physical
KEY='policy b path n Omega sector'
ORDER='c residual_ppm dk dd'
GROUPS=('policy','control','transfer')

def restore(row,k):
    return np.array([float(row[k+t])for t in 'kdm'])

def direction(r):
    return np.array([r[z]for z in ORDER.split()])

def measure(lead,others,box,ch):
    half=np.array([box['d'+v+'_max']for v in 'kdm'])
    step=np.array([restore(r,'actual_')-restore(lead,'actual_')for r in others])
    rho=np.max(abs(step)/half,axis=1)
    gap=np.array([lead['lower']-r['upper']for r in others])
    require(np.min(rho)>0 and np.max(rho)<2.+5.e-10,'Relative terminal distance')
    factor=np.minimum(2.,rho+5.e-10)**2
    ratios=gap/(ch['remainder']*factor)
    i=int(np.argmin(ratios))
    margin=float(np.min(gap-ch['remainder']*factor))
    passed=margin>0
    hi=lead['upper'] if passed else min(ch['upper'],max(lead['upper'],lead['lower']-margin))
    require(hi<=ch['upper']+1.e-11,'Upper envelope')
    return rho,factor,gap,ratios,passed,hi,i,margin

def assess(folder,tag):
    def get(name):return read(folder,tag+'_'+name)
    boxes=lookup(get('boxes'),'policy b path n')
    channels=lookup(get('channels'),KEY)
    vs=index(get('vertices'),KEY.split())
    writes=[[],[],[]]
    probe=[]
    for k,vert in vs.items():
        box=boxes[k[:4]]
        q=channels[k]
        lead=max(vert,key=lambda v:v['lower'])
        others=[t for t in vert if t is not lead]
        rho,weight,gap,ratios,passed,improved,i,margin=measure(lead,others,box,q)
        common=dict(family=tag,**dict(zip(KEY.split(),k)))
        for j,t in enumerate(others):
            writes[0].append(dict(**common,**{z:t[z]for z in ORDER.split()},
              distance=rho[j],factor=weight[j],lead=gap[j],ratio=ratios[j],critical=int(j==i)))
        item=dict(**common,**{z:lead[z]for z in ORDER.split()},omega=lead['midpoint'],
                  lower=lead['lower'],nominal_upper=q['upper'],tight_upper=improved,
                  uniform_ratio=q['gap']/(4.*q['remainder']),weighted_ratio=ratios[i],
                  min_margin=margin,uniform=int(q['dominant']),weighted=int(passed),reference=box['ref_lo'])
        writes[1].append(item)
        if tag=='policy'and passed and not q['dominant']:
            probe.append((box,lead,others[i],vert,common))
    for k,cells in index(writes[1],['policy','b']).items():
        chosen=max(cells,key=lambda q:q['tight_upper']/q['reference'])
        method,b=k
        comp=[r for k0,r in boxes.items()if k0[:2]==k]
        first=max(r['lower_at_policy']for r in comp)
        last=ppm(chosen['tight_upper'],chosen['reference'])
        old=max(r['upper_ppm']for r in comp)
        require(first<=last<=old+1.e-8,'Command enclosure')
        row=dict(family=tag,policy=method,b=b,lower_at_policy=first,upper_ppm=last,uniform_upper=old,
                  retained_channels=len(cells),simple=sum(v['uniform']for v in cells),
                  weighted=sum(v['weighted']for v in cells),weakest=min(v['weighted_ratio']for v in cells),
                  **{z:chosen[z]for z in ('n','path','Omega','sector')})
        writes[2].append(row)
    print(tag,len(writes[0]),len(writes[1]),sum(s['uniform']for s in writes[1]),sum(s['weighted']for s in writes[1]),len(probe),flush=True)
    return writes,probe

def profile(folder,all_methods=True):
    out=[[],[],[]]
    picked=[]
    for tag in (GROUPS if all_methods else ('policy',)):
        groups,pairs=assess(folder,tag)
        for group,z in zip(out,groups,strict=True):group.extend(z)
        picked.extend(pairs)
    info=lookup(read(folder,'information'),'policy b')
    frontier=[]
    for r in out[-1]:
        if r['family']!='policy':continue
        k=(r['policy'],r['b'])
        minval=info[k]['lower_ppm']
        upper=r['upper_ppm']
        require(minval<=upper<=info[k]['upper_ppm']+1.e-8,'Bound ordering')
        reserve=1.e6*(1000.-upper)/(2001000.+upper)
        reject=1.e6*(minval-1000.)/(2001000.+minval)
        frontier.append(dict(policy=k[0],b=k[1],lower_ppm=minval,upper_ppm=upper,width=upper-minval,
            uniform_width=info[k]['width_ppm'],kappa_slack=max(0.,reserve),kappa_exclusion=max(0.,reject),
            peak_n=r['n'],peak_path=r['path'],peak_sector=r['sector']))
    return [*out,frontier],picked

def direct(task):
    box,lead,con,vertices,common=task
    method,b,path,n,omega,sector=tuple(common[k]for k in KEY.split())
    i='PQ'.index(path)
    g=geometry(int(n)//48)
    p=g.p[i]
    y=g.y[i,omega]
    carrier=lead['midpoint']
    half=np.array([100.-b,b,1000.,1000.])
    lo,hi=(np.array([box[k] for k in keys])for keys in (('km','dmn'),('kp','dpl')))
    mid=(direction(lead)+direction(con))*.5
    ids=np.flatnonzero(half)
    t=mid[ids]/half[ids]
    configs=np.array([direction(q)[ids]/half[ids]for q in vertices])
    weights=np.prod(.5*(1.+t*configs),axis=1)
    require(abs(weights.sum()-1.)<1.e-13 and np.max(abs(weights@configs-t))<1.e-12,'Sign weights')
    def point(parameters):
        c,dm,dk,dd=parameters
        kd=command(c,b,lo,hi)*(1.+1.e-6*np.array([dk,dd]))
        m=p.mi*mm.rv*(1.+1.e-6*(c+dm))
        sol,_,_,check=solve_physical(y,p,m,1000*kd[0],1000*kd[1],'CLU'.index(sector),carrier,external=0)
        return sol[0],np.r_[kd,m],float(max(check))
    response,coef,residual=point(mid)
    interp=np.zeros_like(response)
    a=np.zeros(3)
    R=0.
    target=0.
    D=np.array([box['d'+c+'_max']for c in 'kdm'])
    for label,v in zip(weights,vertices,strict=True):
        if label<=0:continue
        u,q,err=point(direction(v))
        residual=max(residual,err)
        if v is lead:
            require(lead['lower']-1.e-7<=norm(u)<=lead['upper']+1.e-7,'Direct corner')
        R+=label*np.max(abs(q-restore(lead,'actual_'))/D)**2
        a+=label*q
        interp+=label*u
        target+=label*v['upper']
    diff=norm(response-interp)
    require(np.max(abs(a-coef)/D)<1.e-9 and residual<1.e-9 and R>0,'Terminal interpolation')
    return dict(**common,carrier=carrier,**dict(zip(ORDER.split(),mid)),active=int(sum(weights>0)),
        peak=norm(response),weighted_upper=target,variance=R,error=diff,residual=residual,
        parameter_mismatch=np.max(abs(a-coef)/D))

def check_direct(queries,folder,small):
    if small:queries=queries[:3]
    fields=KEY.split()
    vs=lookup(read(folder,'policy_channels'),KEY)
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        hits=list(pool.map(direct,queries,chunksize=4))
    for a in hits:
        ch=vs[tuple(a[z]for z in fields)]
        add=ch['remainder']*a['variance']
        a.update(error_bound=add,fraction=a['error']/add,lead_gap=ch['lower']-a['weighted_upper']-add)
        require(0<=a['error']<add and a['lead_gap']>0 and a['peak']<=a['weighted_upper']+add,'Response inequality')
    print('Direct responses',len(hits),max(r['fraction']for r in hits),max(r['residual']for r in hits),flush=True)
    return hits

def decisions(frontier,controls):
    out=lookup(controls,'family policy b')
    tables=[]
    contrasts=[]
    for number in (2,4):
        env={}
        for r in frontier:
            policy,b=r['policy'],r['b']
            if number==4 and ('transfer',policy,b)not in out:continue
            lo=r['lower_ppm']
            hi=r['upper_ppm']
            if number==4:hi=max(hi,out['transfer',policy,b]['upper_ppm'])
            env[policy,b]=lo,hi
            factor=1.e6
            ok=factor*max(0.,1000.-hi)/(2001000.+hi)
            fail=factor*max(0.,lo-1000.)/(2001000.+lo)
            tables.append(dict(grids=number,policy=policy,b=b,lower_ppm=lo,upper_ppm=hi,
                margin_lo=1000.-hi,margin_hi=1000.-lo,pass_accuracy=ok,fail_accuracy=fail))
        blind=env['shared',100.]
        path=env['identified',100.]
        for b in sorted(y for p,y in env if p=='shared'):
            single=env['shared',b]
            both=env['identified',b]
            difference=(single[0]-path[1],single[1]-path[0])
            lower=both[1]
            upper=min(single[0],path[0])
            choice='inertance' if difference[1]<0 else 'path' if difference[0]>0 else 'undecided'
            ratio=max(1.,(1.e6+path[0])/(1.e6+single[1]),(1.e6+single[0])/(1.e6+path[1]))
            accuracy=1.e6*(ratio-1.)/(np.sqrt(ratio)+1.)**2
            a,b0=single[0]-both[1],single[1]-both[0]
            change=(a-blind[1]+path[0],b0-blind[0]+path[1]) if b<100. else (0.,0.)
            contrasts.append(dict(grids=number,b=b,priority=choice,difference_lo=difference[0],difference_hi=difference[1],
                  priority_accuracy=accuracy,window_from=lower,window_to=upper,certified=int(upper>lower),
                  path_saving_lo=a,path_saving_hi=b0,interaction_lo=change[0],interaction_hi=change[1]))
    require(len(tables)==34 and len(contrasts)==17,'Measurement designs')
    return tables,contrasts

def run(folder,small=False):
    groups,todo=profile(folder,not small)
    hits=check_direct(todo,folder,small)
    for name,values in zip(('pairs','channels','outcomes','decisions','interior'),[*groups,hits],strict=True):
        save('distance_'+name+'.csv',values)
    if not small:
        for name,block in zip(('information','benefit'),decisions(groups[-1],groups[-2]),strict=True):
            save('distance_'+name+'.csv',block)

if __name__=='__main__':run(Path(sys.argv[1]).resolve(strict=True),'--small'in sys.argv)
