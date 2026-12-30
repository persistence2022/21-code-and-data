from pathlib import Path
from collections import defaultdict
from itertools import product
import numpy as np
from demand_scan import read,emit,need,NAMES,SPEEDS,LABELS,ANCHORS,ORDERS,channel_code
from demand_bound import HERE
DIMS=('elastic','stroke')
OTHERS=('centre_force','centre_stroke','energy_force','energy_stroke')

def group(rows,key):
    out=defaultdict(list)
    for r in rows:out[key(r)].append(r)
    return dict(out)

def unique(rows,key):
    w=group(rows,key)
    need(all(len(y)==1 for y in w.values()),('Duplicate entry',list(k for k,v in w.items() if len(v)>1)[:2]))
    return {k:v[0] for k,v in w.items()}

def interval(x,a='lower',b='upper'):
    l,u=float(x[a]),float(x[b])
    need(0.<l<=u and np.isfinite(u),('Invalid interval',a,b,l,u))
    return (l,u)

def div(q,r):return (q[0]/r[1],q[1]/r[0])
def overlap(q,r):return max(q[0],r[0])<=min(q[1],r[1])
def signed(q):
    if q[0]>1.:return 1
    if q[1]<1.:return -1
    return 0
def fields(s,limits,mul=1.,offset=0.):
    return {s+'_'+label:mul*(bound-offset) for label,bound in zip(('lo','hi'),limits,strict=True)}
def peak(rows,a='lower',b='upper'):
    vv=[interval(r,a,b)for r in rows]
    return max(j[0] for j in vv),max(j[1] for j in vv)
def pairdesc(r):
    return dict(case=r['case'],command=r['command'],n=int(r['n']),H=int(r['H']),micro=int(r['micro']),
         tension_N=float(r['tension_N']),k_kNm=float(r['k_kNm']),d_kNsm=float(r['d_kNsm']),
         paired=int(r['paired']),reference=int(r['reference']))
def both(p,q):
    ratio=div(p,q)
    return dict(**fields('P',p),**fields('Q',q),**fields('ppm',ratio,1.e6,1.),direction=signed(ratio))
def hardware(f,u,stem):

    return fields(stem+'_MNm',div(f,u))

def plan(d):
    keys=set()
    for n,h,micro in product((384,576,768),ORDERS,(100,500)):
        active=(n,h,micro)in ANCHORS
        labels=list(LABELS)if active else ['retain']
        if (n,h)!=(576,8):labels+=['reference']
        for name,route,sp,j in product(labels,range(2),range(3),range(3)):
            code=channel_code(n,h,micro,name,route,sp,j)
            keys.add(code)
            r=d[code]
            fixed=name in ('retain','reference') or (n,h,name)==(576,8,'joint')
            need((int(r['n']),int(r['H']),int(r['micro']),r['case'],r['command'],int(r['receiver']),float(r['Omega']),
                  int(r['sector']),int(r['paired']),int(r['reference']))==
                 (n,h,micro,f'n{n}_H{h}_T{micro}',name,route,SPEEDS[sp],j+1,int(active and name!='reference'),int(fixed)),
                 ('Channel codes',code))
    need(keys==set(d)and len(keys)==882,'Incomplete factorial design')
    for items in group(d.values(),lambda q:(q['case'],q['command'])).values():
        need(len(items)==18 and all(pairdesc(r)==pairdesc(items[0])for r in items),'Unequal treatment')
    fixed=group((r for r in d.values() if int(r['reference'])),lambda r:(r['micro'],r['command']=='retain'))
    need(len(fixed)==4 and all(len(v)==162 and len({(z['k_kNm'],z['d_kNsm'])for z in v})==1 for v in fixed.values()),
             'Physical controls differ across grids')

def interval_report(coarse,fine,cross,local,output):
    coarse,fine,cross,local,output=map(lambda x:Path(x).resolve(),(coarse,fine,cross,local,output))
    for src in (HERE.parent,coarse,fine,cross,local):
        need(not (src.is_relative_to(output) or output.is_relative_to(src)),'Separate output')
    need(not output.exists()or not any(output.iterdir()),'Select empty output')
    output.mkdir(exist_ok=True,parents=True)
    a=lambda s:read(coarse/(s+'.csv'))
    b=lambda s:read(fine/(s+'.csv'))
    d=unique(a('settings'),lambda r:r['id'])
    plan(d)
    desc=lambda i:pairdesc(d[i])
    def channel(r):
        x=d[r['id']]
        return x['case'],x['command'],int(x['receiver'])
    def direct(r):return channel(r)+(r['quantity'],)
    sampled=unique(a('sampled'),channel)
    eligible=group([v for v in read(Path(local)/'local_tiles.csv')if v['possible']=='1'],channel)
    bands=group(b('fine_peaks'),direct)
    coarse_by=unique(a('channels'),lambda r:(r['id'],r['quantity']))
    fines=unique(b('fine_peaks'),lambda r:(r['id'],r['quantity']))
    expect=set(product(d,NAMES))
    need(set(fines)==set(coarse_by)==expect,'Output list')
    need(all(overlap(interval(fines[k]),interval(coarse_by[k]))for k in expect),'Disjoint calculations')
    bycase=group(d.values(),lambda r:(r['case'],r['command']))
    need(len(bycase)==49 and len(sampled)==40 and len(eligible)==98,'Comparison count')
    globals_={}
    for k,v in bands.items():
        best=peak(v)
        cand=[r for r in v if float(r['upper'])>=best[0]]
        rank=sorted(v,key=lambda r:-float(r['lower']))
        win=rank[0]
        w=win['id']
        runner=max(float(r['upper']) for r in rank[1:])
        globals_[k]=dict(**desc(w),receiver=k[2],quantity=k[3],**fields('band',best),
              winner=w,Omega=d[w]['Omega'],sector=d[w]['sector'],frequency=win['frequency'],
              first=min(float(r['first'])for r in cand),last=max(float(r['last'])for r in cand),
              candidates='|'.join(r['id']for r in cand),count=len(cand),runner_upper=runner,
              margin_pct=100*(best[0]/runner-1.))
    envelopes=list(globals_.values())
    def full(k,v):return interval(globals_[k+(v,)],'band_lo','band_hi')
    rankings,at,routed,capacities,perchannel=[],[],[],[],[]
    for key,items in bycase.items():
        meta=desc(items[0]['id'])
        pq=[key+(i,)for i in (0,1)]
        for v in NAMES:
            p,q=(full(k,v)for k in pq)
            winners=[globals_[k+(v,)]['winner']for k in pq]
            rankings.append(dict(**meta,quantity=v,win_P=winners[0],win_Q=winners[1],**both(p,q)))
        sets={}
        for k in pq:
            route=k[-1]
            e=eligible[k]
            tip=globals_[k+('tip',)]
            need({s['id']for s in e}<=set(tip['candidates'].split('|')),'Tip candidate mismatch')
            for v in DIMS:
                band=full(k,v)
                tip_qty=(min(float(r[v+'_min'])for r in e),max(float(r[v+'_max'])for r in e))
                sets[route,v,'tip']=tip_qty
                sets[route,v,'band']=band
                gain=div(band,tip_qty)
                routed.append(dict(**meta,receiver=route,quantity=v,tip_candidates='|'.join(sorted({z['id'] for z in e})),
                           cells=len(e),winner=globals_[k+(v,)]['winner'],
                           **fields('at_tip',tip_qty),**fields('band',band),**fields('gain_pct',gain,100.,1.)))
                if not meta['paired']:continue
                s=sampled[k]
                sid=s['id']
                need(int(d[sid]['archived_tip'])==1,'Old witness code')
                limited=interval(fines[sid,v])
                point=interval(s,v+'_lo',v+'_hi')
                need(point[0]<=limited[1] and limited[0]<=band[1],'Nested feasible sets')
                sets[route,v,'sample']=point
                freq=div(limited,point)
                channel_ratio=(1.,1.)if globals_[k+(v,)]['candidates']==sid else (max(1.,div(band,limited)[0]),div(band,limited)[1])
                actual=div(band,point)
                need(freq[0]*channel_ratio[0]<=actual[0]+1.e-13 and
                     freq[1]*channel_ratio[1]>=actual[1]-1.e-13,'Factorization')
                at.append(dict(**meta,receiver=route,quantity=v,sample_id=sid,sample_w=s['omega'],
                          sample_channel_possible=int(any(r['id']==sid for r in e)),
                          sample_cell_possible=int(any(r['id']==sid and float(r['a'])<=float(s['omega'])<=float(r['b']) for r in e)),
                          fixed_w=fines[sid,v]['frequency'],winner=globals_[k+(v,)]['winner'],
                          **fields('sample',point),**fields('same_channel',limited),**fields('band',band),
                          **fields('frequency_pct',freq,100.,1.),**fields('channel_pct',channel_ratio,100.,1.),
                          **fields('gain_pct',actual,100.,1.)))
        for study in (('band','tip','sample') if meta['paired'] else ('band','tip')):
            F=[sets[i,'elastic',study]for i in (0,1)]
            U=[sets[i,'stroke',study]for i in (0,1)]
            wf,wu=[tuple(map(max,zip(*x))) for x in (F,U)]
            fd=signed(div(*F))
            ud=signed(div(*U))
            capacities.append(dict(**meta,basis=study,force_direction=fd,travel_direction=ud,
                              opposite=int(fd*ud<0),**fields('force',wf),**fields('travel',wu),
                              **hardware(wf,wu,'switch'),**hardware(F[0],U[0],'P'),**hardware(F[1],U[1],'Q')))
        for ispeed,j in product(range(3),range(3)):
            ids=[channel_code(meta['n'],meta['H'],meta['micro'],meta['command'],i,ispeed,j)for i in range(2)]
            for v in NAMES:
                rows=[fines[s,v]for s in ids]
                perchannel.append(dict(**meta,Omega=SPEEDS[ispeed],sector=j+1,quantity=v,
                                  id_P=ids[0],id_Q=ids[1],w_P=rows[0]['frequency'],w_Q=rows[1]['frequency'],
                                  **both(*(interval(r)for r in rows))))
    model=unique(a('models'),lambda r:(int(r['n']),int(r['micro']),int(r['receiver'])))
    derivative=[]
    for case,items in bycase.items():
        meta=desc(items[0]['id'])
        i,j=(model[meta['n'],meta['micro'],q]for q in range(2))
        cols=['kc_Nm','mc_kg','mi_kg']
        need(all(abs(float(i[name])/float(j[name])-1)<1e-11 for name in cols),'Terminal parameters')
        kc,mc,mi=(float(i[name])for name in cols)
        mass=mi+3*mc
        a0=mc/kc
        k=1e3*meta['k_kNm']
        damping=1e3*meta['d_kNsm']
        u=damping**2-2*k*mass


        intercept=u-2*a0*k*k
        slope=2*mass**2-a0*u
        z=lambda w:abs(k+1j*damping*w-mass*w*w)/(1+a0*w*w)
        df=min(intercept+25*slope,intercept+81*slope)
        gaps=[float(fines[r['id'],'centre_force']['first'])-float(fines[r['id'],'centre_stroke']['last'])for r in items]
        derivative.append(dict(**meta,intercept=intercept,slope=slope,
                      minimum_numerator=df,low_Z_Nm=z(5.),high_Z_Nm=z(9.),least_carrier_gap=min(gaps)))
    fixed=[]
    for (case,name,i,v),r in globals_.items():
        if r['reference']!=1:continue
        def value(n,h):
            label='retain' if name=='retain'else ('joint' if (n,h)==(576,8)else 'reference')
            return full((f"n{n}_H{h}_T{r['micro']}",label,i),v)
        n,h=r['n'],r['H']
        target=value(768,10)
        result=value(n,h)
        fixed.append(dict(**pairdesc(d[r['winner']]),receiver=i,quantity=v,mode='retain'if name=='retain'else 'balanced',
                     **fields('band',result),**fields('against_finest_ppm',(1.,1.)if(n,h)==(768,10)else div(result,target),1e6,1.),
                     **fields('against_n768_ppm',(1.,1.)if n==768 else div(result,value(768,h)),1e6,1.),
                     **fields('against_H10_ppm',(1.,1.)if h==10 else div(result,value(n,10)),1e6,1.)))
    fixedpairs=[]
    for k,rows in group(b('fixed_phase'),lambda r:channel(r)[:2]+(d[r['id']]['Omega'],d[r['id']]['sector'],r['basis'])).items():
        p,q=sorted(rows,key=lambda r:int(d[r['id']]['receiver']))
        need(float(p['omega'])==float(q['omega']),'Carrier mismatch')
        for z in NAMES:
            hi=z+'_hi' if z in DIMS else z
            fixedpairs.append(dict(**desc(p['id']),Omega=k[2],sector=k[3],basis=k[4],id_P=p['id'],id_Q=q['id'],
                        omega=p['omega'],quantity=z,**both(interval(p,z,hi),interval(q,z,hi))))


    switches=[]
    for key,rr in group(capacities,lambda x:(x['case'],x['command'])).items():
        rs=unique(rr,lambda x:x['basis'])
        bnd=interval(rs['band'],'switch_MNm_lo','switch_MNm_hi')
        for comparison in ('tip','sample'):
            if comparison not in rs:continue
            witness=interval(rs[comparison],'switch_MNm_lo','switch_MNm_hi')
            direction=signed(div(bnd,witness))
            weaker,stronger=(witness,bnd) if direction>0 else (bnd,witness)
            lower,upper=weaker[1],stronger[0]
            switches.append(dict(case=key[0],command=key[1],comparison=comparison,shift=direction,
                   **fields('from_MNm',witness),**fields('to_MNm',bnd),
                   lower_open=lower if direction else 0.,upper_open=upper if direction else 0.,
                   safe_width=max(upper-lower,0.)))


    shape=[]
    for x in read(cross/'crossed.csv'):
        v=x['quantity']
        p,q=x['P'],x['Q']
        scale=float(x['log_norm'])
        def span(t):return float(x[t+'_lo']),float(x[t+'_hi'])
        def sign(bounds):
            a,b=bounds
            if a>0:return 1
            if b<0:return -1
            return 0
        def partial(t):return sign(np.array(span(t))+scale)
        total=span('log_peak')
        shape.append(dict(P=p,Q=q,basis=x['basis'],quantity=v,omega=x['omega'],Omega=d[p]['Omega'],sector=d[p]['sector'],
            log_norm=scale,**fields('log_mag',span('log_magnitude')),**fields('log_phase',span('log_phase')),
            **fields('log_total',total),**fields('full_ppm',np.expm1(total),1.e6),norm_sign=sign((scale,scale)),
            mag_at_P=partial('M_at_P'),mag_at_Q=partial('M_at_Q'),phase_at_P=partial('phase_at_P'),
            phase_at_Q=partial('phase_at_Q'),full_sign=sign(total)))
    outputs=dict(switch_interval=switches,shape=shape,envelopes=envelopes,ranking=rankings,restricted=at,at_maximum=routed,capacity=capacities,
                 by_channel=perchannel,impedance=derivative,resolution=fixed,common=fixedpairs)
    for name,rows in outputs.items():emit(output/(name+'.csv'),rows)
    print('Continuous envelope summaries',[(k,len(v))for k,v in outputs.items()],flush=True)
    return outputs

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Aggregate continuous carrier bounds without pooling loads or discretisations.')
    for arg in ('coarse','fine','cross','local','output'):parser.add_argument('--'+arg,required=True,type=Path)
    args=parser.parse_args()
    interval_report(**vars(args))

