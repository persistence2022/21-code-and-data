import tempfile
from pathlib import Path
from collections import defaultdict
import numpy as np
from demand_scan import systems, change_order
from demand_direct import solve_one
from spectral_angles import require, cubic_bounds, circle_max
from spectral_stationary import read,write
from spectral_search import Packet
from spectral_order import LEVELS, order_tag
from frequency_conditions import endpoint, selections
from frequency_span import MARGIN

MODES=18
PHASES=4096
WIDTH=2.**-17


def reference(root):
    return {v['id']:(float(v['lower']),float(v['upper']))
            for v in read(root/'demand/refined/fine_peaks.csv') if v['quantity']=='stroke'}


def reduce_rows(c, side, rows, ref):
    a,b=c['first_'+side],c['last_'+side]
    highest=0.
    eligible=[]
    active={0}
    last=-1
    best=None
    for d in sorted({int(r['depth']) for r in rows}):
        group=[r for r in rows if int(r['depth'])==d]
        require(d==last+1 and len(active)>0 and len(active)==len(group) and
                {int(r['index']) for r in group}==active,'Incomplete refinement')
        last=d
        for r in group:
            i=int(r['index'])
            x,y=endpoint(a,b,d,i),endpoint(a,b,d,i+1)
            require((float(r['a']),float(r['b']))==(x,y)and r['id']==c[side],'Refinement interval')
            require(0<=float(r['gamma'])<.95 and float(r['margin'])>0
                    and float(r['centre_error'])>=0 and float(r['uniform_error'])>=0,
                    'Refined inverse test')
            lower=float(r['lower'])
            require(0.<lower<=float(r['upper']) and np.isfinite(float(r['upper'])),'Refined bounds')
            if lower>highest:
                highest=lower
                best=.5*(x+y)
        eligible=[r for r in group if float(r['upper'])>=highest]
        require(eligible,'No possible peak')
        active=set()
        for r in group:
            candidate=float(r['upper'])>=highest
            need=candidate and float(r['b'])-float(r['a'])>WIDTH
            require(int(r['split'])==int(need),'Upper cap or step size')
            if need:
                active.update([2*int(r['index']),2*int(r['index'])+1])
    require(not active and eligible and best is not None,'Incomplete terminal intervals')
    lo=highest
    hi=max(float(r['upper'])for r in eligible)
    require(hi>=lo and lo<=ref[1] and ref[0]<=hi,'Complete peak contradiction')
    first=min(float(r['a'])for r in eligible)
    end=max(float(r['b'])for r in eligible)
    return dict(id=c[side],lower=lo,upper=hi,first=first,last=end,cells=len(eligible),all_cells=len(rows),
                highest_level=last,omega=best,omega_width=end-first,interval_width=(hi/lo-1.)*1.e6)


def location(c,side,y,p,ref):
    a,b = c['first_'+side],c['last_'+side]
    args=c['k_kNm'],c['d_kNsm'],c['sector']-1
    model=Packet(y,p,*args,degree=9,phases=512)
    current=[0]
    floor=0.
    rows=[]
    depth=0
    while current:
        require(depth<=18,'Peak refinement depth')
        group=[]
        for i in current:
            x,z=endpoint(a,b,depth,i),endpoint(a,b,depth,i+1)
            result=model.solve(.5*(x+z),.5*(z-x))
            require(result is not None,'Invalid local inverse')
            Z,eta,err,gamma,margin=result
            low,high=cubic_bounds(Z,PHASES)
            lower=(low[0]-eta)*(1.-MARGIN)
            upper=(max(high)+err)*(1.+MARGIN)
            require(0.<lower<=upper and gamma<.95 and margin>0.,'Local limits')
            floor=max(floor,lower)
            group.append(dict(id=c[side],depth=depth,index=i,a=x,b=z,lower=lower,upper=upper,
                              gamma=gamma,margin=margin,centre_error=eta,uniform_error=err))
        current=[]
        for v in group:
            v['split']=int(v['upper']>=floor and v['b']-v['a']>WIDTH)
            if v['split']:current.extend((2*v['index'],2*v['index']+1))
        rows.extend(group)
        depth+=1
    report=reduce_rows(c,side,rows,ref)
    full,relative,it,force=solve_one(y,p,*args,report['omega'])
    value,theta,residual,_=circle_max(full[2])
    miss=max(0.,report['lower']-value,value-report['upper'])/value
    require(miss<3.e-11 and residual<1.e-10 and relative<1.e-10 and force<1.e-8,'Full beam test')
    report.update(full=value,theta=theta,stationarity=residual,residual=relative,
                  iterations=it,equilibrium=force,outside=miss)
    return rows,report


def compute(data,cases,n,t,ref,folder,selected=None):
    folder.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        _,rotor,_=systems(data,Path(tmp),n,t,LEVELS)
    from factorized import Factored
    def basis(i):
        v=rotor.system[i][1.27]
        return Factored(v.b,1.27,MODES,10,{'Q':v.full_P},(v.full_mu,np.eye(len(v.full_mu)),v.full_G,v.stats))
    models=[basis(i)for i in range(2)]
    all_rows=[]
    reports=[]
    for key,(c,targets)in sorted(cases.items()):
        if (c['n'],c['micro'],c['channel'])!=(n,t,'L3') or (selected and key not in selected):
            continue
        for i,side in enumerate(('P','Q')):
            rows,report=location(c,side,change_order(models[i],c['H']),rotor.sets[i],ref[c[side]])
            all_rows.extend(rows)
            reports.append(report)
    require(len(reports)==(12 if not selected else 2*len(selected)),'L3 population')
    write(folder/'cells.csv',all_rows)
    write(folder/'locations.csv',reports)
    print('Refined L3 locations',n,t,len(reports),len(all_rows),flush=True)


def review(cases,source,study,ref):





    locations={}
    spans=defaultdict(list)
    for n in (384,576,768):
        for t in (100,500):
            path=study/f'case_{n}_{t}'
            cells=defaultdict(list)
            for v in read(path/'cells.csv'):cells[v['id']].append(v)
            reports=read(path/'locations.csv')
            require(len(reports)==len(cells)==12 and len({q['id']for q in reports})==12,'Path reports')
            rows={q['id']:q for q in reports}
            for key,(c,_)in cases.items():
                if (c['n'],c['micro'],c['channel'])!=(n,t,'L3'):continue
                for side in ('P','Q'):
                    code=c[side]
                    info=reduce_rows(c,side,cells[code],ref[code])
                    r=rows[code]
                    require(all(float(v)==float(r[s]) if s!='id' else v==r[s]for s,v in info.items()),
                            'Changed peak reduction')
                    val=float(r['full'])
                    outside=max(0.,info['lower']-val,val-info['upper'])/val
                    require(val>0. and 0<=float(r['residual'])<1.e-10 and 0<=float(r['equilibrium'])<1.e-8
                            and 0<=float(r['stationarity'])<1.e-10 and outside==float(r['outside'])<3.e-11,
                            'Invalid full solution')
                    locations[code]=info
            for r in read(source/'carrier'/path.name/'cells.csv'):
                if r['area']=='hull' and r['P'] in locations:
                    spans[r['P'], int(r['mask'])].append(r)
    require(len(locations)==72,'Expected 72 active L3 path studies')
    summary=[]
    for key,(c,target)in sorted(cases.items()):
        if c['channel']!='L3':continue
        p,q=locations[c['P']],locations[c['Q']]
        a,b=min(p['first'],q['first']),max(p['last'],q['last'])
        u,v=min(p['last'],q['last']),max(p['first'],q['first'])
        labels,_=selections(c['n'],c['H'])
        for k,label in enumerate(labels):
            fixed,free,sample=target[label]
            rows=spans[c['P'],k]
            require(rows and all(row['P']==c['P']for row in rows),'Missing hull')
            def overlaps(x,y,s):
                return x<y and max(x,float(s['a']))<min(y,float(s['b']))
            outer=[r for r in rows if overlaps(a,b,r)]
            inner=[r for r in rows if overlaps(u,v,r)]
            same=all(int(r['direction'])==fixed for r in outer)
            opposite=any(int(r['direction'])==-fixed for r in inner)
            require(len(outer)>0 and not (same and opposite),'Incompatible refined comparison')
            status='consistent'if same else 'reversal'if opposite else 'open'
            any_change=any(int(r['direction'])==-fixed for r in rows)
            uncertain=any(int(r['direction'])==0 for r in rows)
            old='reversal'if any_change else 'open'if uncertain else 'consistent'
            require(not (old=='consistent' and status!='consistent'),'Nested decision')
            summary.append(dict(P=c['P'],Q=c['Q'],n=c['n'],H=c['H'],micro=c['micro'],
                                command=c['command'],mask=k,selection=order_tag(*label),sample=sample,
                                fixed=fixed,free=free,old=old,status=status,outer_a=a,outer_b=b,
                                inner_a=u if u<v else '',inner_b=v if u<v else '',
                                lower=min(float(r['low'])for r in outer),
                                upper=max(float(r['high'])for r in outer),cells=len(outer)))
    require(len(summary)==3560,'Expected unique L3 selections')
    return summary

