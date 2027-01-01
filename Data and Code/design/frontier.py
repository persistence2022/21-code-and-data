from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from joint import *
from stability import metric,dyn
from preload import nodal_svd
TRIALS={'separate':[(0,1320),(25,1183),(50,1047),(75,911),(100,774),(125,638),(150,501),(175,365),(200,228),(225,92),(241,0)],
        'common':[(0,921),(25,785),(50,649),(75,513),(100,377),(125,241),(150,104),(169,0)]}
def grid_check(config):
    div,i,om,keep=config
    path=N/'cross_results/n576_H8_load0'/('C'if div==12 else'F')
    p=load(path/'device.csv')[i]
    g,v=dyn.torque(path,i)
    need(div==v,'Model size')
    F=nodal_svd(dyn.blade(div)[0],om)
    Y,r,err=dyn.mb.build(F,g,keep)
    rec=metric(Y,om,p,(562.,573.,114.,116.,250))
    need(rec['ceiling']<1. and rec['decay']>0,'Frozen system')
    return dict(n=div*48,path='PQ'[i],Omega=om,modes=keep,rank=r,static=err,**rec)
def positive(cfg):
    key,scope,policy,div,i,x,e,bias,r,cal=cfg
    m=geometry(div)
    def part(center,radius,branch):
        prefix=dict(id=key,scope=scope,policy=policy,branch=branch,halfwidth=radius,centre=center)
        return study(m,i,x,e,center,radius,prefix,tol=9.e-9)
    records=[part(bias,r,0)]
    if max(t[0][0]['excess_U']for t in records)>1000. and r>0:
        for depth in range(1,5):
            count=2**depth
            half=r/count
            records=[part(bias-r+(2*j+1)*half,half,j+1)for j in range(count)]
            if max(t[0][0]['excess_U']for t in records)<=1000.:break
    return [list(itertools.chain.from_iterable(t))for t in zip(*records,strict=True)]
def rejecting(cfg):
    label,policy,e,mass=cfg
    x,g,points,c,f=optimizer('both',policy,e,mass)
    hh=dict(id=label,policy=policy,k=x[0],d=x[1],spring_radius=e,mass_radius=mass)
    aa=[(*r[:-1],case.ref[1])for r,case in zip(points,(c,f),strict=True)]
    base,rows=fixed_cover(c.y,c.p,x,aa,g/c.ref[1],0,3.e-8,other=f)
    return dict(**hh,**base,loss=(base['lower']-1)*1.e6),[dict(**hh,**r)for r in rows]
def compute(tiny=False):
    cases=[(f'{p}_{mass}',p,e,mass)for p,v in TRIALS.items()for mass,e in v]
    if tiny:cases=[cases[10],cases[-3]]
    checks=list(product((12,16),(0,1),SPEEDS,(24,48)))
    if tiny:checks=checks[-1:]
    data=[];cuts=[];claims=[];points=[];tab=[]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        bound=[pool.submit(grid_check,c)for c in checks]
        for tag,policy,e,mass in cases:
            eps,mplus=(e+1,mass)if e else(0,mass+1)
            cut=pool.submit(rejecting,(tag,'common'if policy=='common'else'P',eps,mplus))
            pos=list(setting((tag,'both',policy,e,mass,0,0)))
            blocks=list(pool.map(positive,pos))
            data+=blocks
            rejection,base=cut.result()
            claims.append(rejection);points+=base
            gains=list(itertools.chain.from_iterable(t[0]for t in blocks))
            upper=max(a['excess_U']for a in gains)
            lower=rejection['loss']
            line=dict(id=tag,policy=policy,dk_dd=e,dm=mass,next_kd=eps,next_m=mplus,upper=upper,lower=lower,
                boxes=len(gains),reserve=1000-upper,violation=lower-1000,k_P=gains[0]['k'],d_P=gains[0]['d'],k_Q=gains[-1]['k'],d_Q=gains[-1]['d'])
            print(tag,round(upper,6),round(lower,6),flush=True)
            tab.append(line)
        save('floquet.csv',[f.result()for f in bound])
    for f,groups in zip(('box','channel','vertex','segment'),zip(*data),strict=True):
        save('frontier_'+f+'.csv',list(itertools.chain.from_iterable(groups)))
    save('frontier_exclusions.csv',claims)
    save('frontier_cuts.csv',points)
    save('frontier.csv',tab)
    need(all(r['reserve']>0 and r['violation']>0 for r in tab),'Threshold margins')
    need(len(tab)==(2 if tiny else 19),'Boundary count')
if __name__=='__main__':compute('--small'in sys.argv)