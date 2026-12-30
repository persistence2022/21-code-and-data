from decimal import Decimal as D
from pathlib import Path
from collections import Counter
import csv
from decimal import localcontext

def require(test,detail):
    if not test:raise ValueError('Claim check '+str(detail))

def select(rows,**criteria):
    return [row for row in rows if all(row[k]==str(x)for k,x in criteria.items())]

def single(rows,**criteria):
    found=select(rows,**criteria)
    require(len(found)==1,criteria)
    return found[0]

def calculate(data,obs):
    with localcontext() as ctx:
        ctx.prec=72
        return compute(data,obs)

def compute(data,obs):
    out=[]
    def take(rel,tag,target):
        path=(obs if rel.startswith('observations/')else data)/rel.removeprefix('observations/')
        with path.open(encoding='utf-8-sig',newline='')as stream:
            series=list(csv.DictReader(stream))
        require(len(series)>0,rel)
        for n,row in enumerate(series,1):row['_index']=n
        def measure(label,rows,unit,fields,rule,lo,hi=None):
            require(len(rows)>0 and len({r['_index']for r in rows})==len(rows),label)
            if hi is None:hi=lo
            a,b=D(lo),D(hi)
            require(a.is_finite() and b.is_finite()and a<=b,(label,a,b))
            ns=sorted(r['_index']for r in rows)
            seq=','.join(map(str,ns)) if ns[-1]-ns[0]+1!=len(ns) else str(ns[0])+(('-'+str(ns[-1])) if len(ns)>1 else '')
            out.append(dict(claim=tag,metric=label,group=target,source=(rel if rel.startswith('observations/')else'numerical/'+rel),
                rows_from_one=seq,fields=fields,operation=rule,n=len(rows),lower_or_value=a,upper_or_value=b,unit=unit))
        return series,measure

    a,put=take('guided_routes/inverse/all/inversion.csv','H4e','straight')
    require(len(a)==816,'inverse population')
    put('inverse error',a,'1','normalized_error','max abs',max(abs(D(t['normalized_error']))for t in a))
    a,put=take('resolution_results/geometry/closure.csv','R1','reflected')
    r=single(a,calibration='locked/refined')
    require(int(r['closed'])==2 and int(r['assignments'])==32,'signed closure count')
    put('other directions',[r],'m','min_exclusion_m','minimum remaining gap',r['min_exclusion_m'])
    a,put=take('closure_checks/radii.csv','R1','reflected')
    for val,key in [('0','closure'),('1','screen')]:
        r=single(a,calibration='locked/refined',floor=val,roof=val,tilt=val)
        require(r['boundary']==key and D(r['high_m'])-D(r['low_m'])<=D('1.01e-14'),key)
        require(int(r['n_before'])==2 and int(r['n_after'])>2,key)
        put(key+' radius',[r],'mm','low_m high_m','interval x 1000',D(r['low_m'])*1000,D(r['high_m'])*1000)
    a,put=take('resolution_results/geometry/locked/refined/reaction.csv','R1','unit tension')
    r=max(a,key=lambda x:D(x['signed_half_gap']))
    require(r['node']=='5'and D(r['x_m'])==D('55.35'),'reaction station')
    gap=abs(D(r['fy_P'])-D(r['fy_Q']))/2
    require(abs(gap-D(r['signed_half_gap']))<D('1e-14')and D(r['fy_P'])<0<D(r['fy_Q']),'signed separation')
    put('best guide',[r],'m','x_m','station',r['x_m'])
    put('signed reaction half gap',[r],'1','fy_P fy_Q','absolute half difference',gap)
    a,put=take('family_results/inclusion/summary.csv','R2','integral and discrete')
    require(len(a)==2 and all(x['connected']=='1'and int(x['slabs'])==128 for x in a),'branches')
    for col,limit in [('contraction','0.01994'),('ratio','0.43882')]:
        mx=max(D(r[col])for r in a)
        require(mx<D(limit),col)
        put('inclusion '+col,a,'1',col,'maximum',mx)
    a,put=take('order_results/full/fine.csv','R10','stationary beam')
    require(len(a)==1024 and all(D(x['slope_t_high'])<0<D(x['rate_a_low'])for x in a),'direction on each subinterval')
    for label,col,fac,unit in [('moment change per amplitude','rate_a',1000,'pm s^2/(N m)'),
                               ('cosine cancellation','compensation',100,'%')]:
        put(label,a,unit,col+'_low '+col+'_high','envelope x '+str(fac),
            min(D(r[col+'_low'])for r in a)*fac,max(D(r[col+'_high'])for r in a)*fac)
    a,put=take('family_results/amplitude.csv','R2','eight amplitudes')
    a.sort(key=lambda t:D(t['amplitude_m']))
    require(len(a)==8 and all(D(x['upper_pct'])<D(y['lower_pct'])for x,y in zip(a,a[1:])),'strict sample separation')
    put('lowest adjacent margin',a,'percentage points','lower_pct upper_pct','min next lower minus previous upper',
        min(D(y['lower_pct'])-D(x['upper_pct'])for x,y in zip(a,a[1:])))
    a,put=take('threshold_results/sensitivity.csv','R8','resolution pairs')
    low=select(a,amplitude_m='0.76')
    high=select(a,amplitude_m='0.77')
    keys=lambda rr:{(r['geometry'],r['n_el'],r['H'])for r in rr}
    require(len(low)==len(high)==5 and len(keys(low))==5 and keys(low)==keys(high),'matched grids')
    ml=max(D(r['upper_pct'])for r in low)
    mh=min(D(r['lower_pct'])for r in high)
    bad=single(low,n_el=384,H=6,geometry='fixed')
    require(ml<D('.1')<mh and D(bad['retained_low_pct'])>D('.1'),'feasibility versus retention')
    put('retuned 0.76 m',low,'%','upper_pct','max upper',ml)
    put('retuned 0.77 m',high,'%','lower_pct','min lower',mh)
    put('retained 384 elements 0.76 m',[bad],'%','retained_low_pct retained_high_pct','interval',bad['retained_low_pct'],bad['retained_high_pct'])
    a,put=take('resolution_results/ports/port_witness.csv','R3','same carrier')
    require(len(a)==2 and {v['sector']for v in a}=={'1','3'},'leading channels')
    for r in a:
        code=r['sector']
        g,c,net=(D(r[u])for u in ['A_um_N','C_um_N','delta_um_N'])
        require(abs(g+c-net)<D('1e-10') and abs(D(r['P_um_N'])-D(r['Q_um_N'])-net)<D('1e-10'),'port closure')
        put('P minus Q at sector '+code,[r],'um/N','A_um_N C_um_N','sum',g+c)
        put('cancellation at sector '+code,[r],'%','A_um_N C_um_N','absolute terms cancelled',100*(1-abs(g+c)/(abs(g)+abs(c))))
    a,put=take('resolution_results/coupling/effects.csv','R4','gravity present')
    r=single(a,setting='retuned',effect='tower_given_gravity')
    require(D(r['upper_pp'])<0,'tower effect')
    put('retuned with tower motion',[r],'percentage points','lower_pp upper_pp','interval',r['lower_pp'],r['upper_pp'])
    a,put=take('resolution_results/transfer/matrix.csv','R4','gravity present')
    r=single(a,source='G1T0',target='G1T1')
    require(D(r['extra_low_pp'])>0,'tower transfer')
    put('transfer versus retuning',[r],'percentage points','extra_low_pp extra_high_pp','interval',r['extra_low_pp'],r['extra_high_pp'])
    a,put=take('resolution_results/readout/12/reference.csv','R5','force error 5 percent')
    none=single(a,mode='absent');ref=single(a,mode='same',relative_reference='0.0')
    separate=single(a,mode='separate')
    require(D(none['relative_force'])==D('.05')and all(none[u]==separate[u]for u in ('position_m','strict_half_nm_N')),'independent reading')
    for r in (none,ref):
        tag=' reference '+r['mode']
        put('location'+tag,[r],'m','position_m','station',r['position_m'])
        put('strict limit'+tag,[r],'nm/N','strict_half_nm_N','strict upper threshold',r['strict_half_nm_N'])
    a,put=take('resolution_results/readout/12/switch.csv','R5','same load')
    r=single(a)
    require(D(r['balance_left'])>0>D(r['balance_right'])and D(r['slope_separation_nm_N'])>0,'two branches')
    put('reference error at switch',[r],'%','delta','x 100',D(r['delta'])*100)
    put('location at switch P',[r],'m','position_P_m','station',r['position_P_m'])
    put('location at switch Q',[r],'m','position_Q_m','station',r['position_Q_m'])

    a,put=take('balance_results/summary.csv','R11','matched at positive tension')
    require(len(a)==5 and all(D(u['low_pct'])>D('.1')and D(u['rho_max'])<1 for u in a),'positive tension')
    put('least excluded loss',a,'%','low_pct','min lower',min(D(u['low_pct'])for u in a))
    a,put=take('peak_results/comparison.csv','R13','unchanged underlying cases')
    require(len(a)==25 and all(int(t['P_admits'])==1 for t in a),'common cap comparison')
    rev=select(a,individual='excluded')
    require(len(rev)==15 and all(int(r['reversal'])==int(r['individual']=='excluded')for r in a),'changed decisions')
    put('different conclusions',a,'cases','P_admits individual reversal','count joint admissions with individual exclusion',len(rev))
    a,put=take('peak_results/summary.csv','R13','zero tension')
    r=single(a,micro='0')
    require(D(r['individual_low_pct'])>D('.1')>D(r['absolute_high_pct']),'reference change')
    for c in ('individual','absolute'):
        put(c+' benchmark',[r],'%',c+'_low_pct '+c+'_high_pct','interval',r[c+'_low_pct'],r[c+'_high_pct'])
    put('transition share',[r],'%','share_low share_high','lower excluded and upper accepted x 100',100*D(r['share_low']),100*D(r['share_high']))
    a,put=take('peak_results/n576_H8_load0/transfer.csv','R13','common reference at zero tension')
    p=single(a,method=22,owner=2,receiver=0)
    q=single(a,method=22,owner=2,receiver=1)
    require(all(p[t]==q[t] for t in ('k_kNm','d_kNsm')),'one common command')
    for row in (p,q):
        require(0<D(row['best_lo'])<=D(row['best_hi']) and 0<D(row['gain_low'])<=D(row['gain_high']),'positive ordered gains')
    require(D(p['best_lo'])>D(q['best_hi']),'P sets the reference')
    def pct(n,d,factor,up):
        with localcontext() as c:
            c.rounding='ROUND_CEILING' if up else 'ROUND_FLOOR'
            return 100*(D(factor)*D(n)/D(d)-1)
    qmin,qmax=q['best_lo'],q['best_hi']
    attained=(pct(q['gain_low'],qmax,1,False),pct(q['gain_high'],qmin,1,True))
    permitted=(pct(p['best_lo'],qmax,'1.001',False),pct(p['best_hi'],qmin,'1.001',True))
    require(all(abs(x-D(q[key]))<D('1e-11') for x,key in zip(attained,('loss_low_pct','loss_high_pct'))),'Q loss')
    require(D('.1')<attained[0]<=attained[1]<permitted[0]<=permitted[1],'Q allowance and actual loss')
    require(D(p['gain_high'])<=D('1.001')*D(p['best_lo']),'P meets the common cap')
    put('Q loss at the common setting',[q],'%','gain_low gain_high best_lo best_hi','100 x (Q peak / Q minimum - 1) at one command',*attained)
    put('Q allowance under the common cap',[p,q],'%','best_lo best_hi','100 x (1.001 x P minimum / Q minimum - 1)',*permitted)
    a,put=take('scale_results/summary.csv','R14','relative gain scale')
    for r in a:
        limits=[D(r['switch_'+s])for s in ('left_feasible','left_excluded','right_excluded','right_feasible')]
        require(all(u<v for u,v in zip(limits,limits[1:])),'multiple scale windows')
        put('lower switch',[r],'1','switch_left_feasible switch_left_excluded','accept then exclude',*limits[:2])
        put('upper switch',[r],'1','switch_right_excluded switch_right_feasible','exclude then accept',*limits[2:])
    a,put=take('implementation_results/cases.csv','R16','common reference and nine states')
    complete=select(a,group='all',role=2)
    known=select(complete,command='known')
    require(len(known)==3 and len(complete)==6,'comparable commands')
    put('achievable separate commands',known,'%','high_pct','max upper',max(D(v['high_pct'])for v in known))
    put('uniform joint exclusion',complete,'%','robust_lower_pct','min lower',min(D(v['robust_lower_pct'])for v in complete))
    for t in known:
        benefit=D(t['robust_lower_pct'])-D(t['high_pct'])
        require(benefit>D('0.02369731'),'paired gap')
        put(t['case']+' guaranteed separation',[t],'ppm','robust_lower_pct high_pct','paired lower minus upper x 10000',10000*benefit)
    a,put=take('channel_results/cases.csv','R17','matched finite difference')
    require(len(a)==24,'mixed effects')
    hi=max(abs(D(r[k]))for r in a for k in ['fixed_low_ppm','fixed_high_ppm'])
    require(hi<D('.5775'),'fixed carrier group')
    put('same channel mixed increment',a,'ppm','fixed_low_ppm fixed_high_ppm','max absolute endpoint',hi)
    a,put=take('error_results/cases.csv','R18','continuous command square')
    upper=max(D(q['upper_pct'])for q in a)
    lower=min(D(q['shared_lower_pct'])for q in a)
    require(len(a)==6 and upper<D('.08197')<D('.1')<D('.10503')<lower,'opposed acceptance')
    put('separate plus residual',a,'%','upper_pct','max upper',upper)
    put('shared command exclusion',a,'%','shared_lower_pct','min lower',lower)
    a,put=take('radius_results/cases.csv','R19','continuous command square')
    kt=select(a,policy='separate')
    top=max(D(q['upper_pct'])for q in kt)
    require(len(kt)==6 and top<upper and top<D('.08182'),'sharper bound')
    require(all(int(q['unique'])==1 and D(q['gap'])>D(q['four_remainders'])for q in a),'strict leading corner')
    put('separate exact corner',kt,'%','upper_pct','max upper',top)
    for r in select(a,policy='nominal'):
        require((r['u'],r['v'])==(('1','-1')if r['route']=='1'else('-1','1')),'opposite signs')

    a,put=take('coupling_results/formal/summary.csv','R23','four rules')
    require(len(a)==36 and all(D(r['least'])>=D(r['guarded'])for r in a),'lower-envelope cover')
    rules=['single','equal','slope','envelope']
    for rule in rules:
        rr=select(a,rule=rule)
        require(len(rr)==9,'balanced rules')
        put(rule+' rectangles',rr,'nodes','boxes','sum',sum(int(w['boxes'])for w in rr))
    for label in {(r['group'],r['case'])for r in a}:
        ar=[int(single(a,group=label[0],case=label[1],rule=s)['boxes'])for s in rules]
        require(ar[2]<ar[1] and ar[3]<ar[2],'comparison of combined bounds')
    fixed,_=take('border_results/cases.csv','R22','fixed coefficients')
    full,put=take('cross_results/comparison.csv','R24','grid policies')
    register=[]
    for level in ('0','100','500'):
        case='n576_H8_load'+level
        r=select(full,case=case)
        before=select(fixed,case=case)
        require(len(r)==3 and len(before)==2 and all(int(v['integer_resolved'])==1 and
            int(v['feasible_ppm'])+1==int(v['excluded_ppm']) and
            D(v['upper_minus_cap_ppm'])<=0 and D(v['least_lower_minus_cap_ppm'])>D(v['min_guard_ppm'])for v in r),case)
        cs={name:single(r,policy=name)for name in ('coarse','fine','joint')}
        old=int(cs['joint']['fixed'])
        require(all(int(v['pass_ppm'])==old and int(v['fixed_out_ppm'])==old+1 for v in before),'old command')
        free,joint=int(cs['fine']['feasible_ppm']),int(cs['joint']['feasible_ppm'])
        require(old<joint<free==int(cs['coarse']['feasible_ppm']),'shared frontier')
        put(case+' retained',r,'ppm','fixed','retained value',old)
        put(case+' shared',[cs['joint']],'ppm','feasible_ppm','largest accepted integer',joint)
        put(case+' separate',[cs['coarse'],cs['fine']],'ppm','feasible_ppm','min of two optima',free)
        put(case+' benefit',r,'ppm','fixed feasible_ppm','shared minus retained',joint-old)
        put(case+' transfer cost',r,'ppm','feasible_ppm','separate minus shared',free-joint)
        register.append([case,old,joint,free])
    require(len(full)==12 and len(select(full,case='pilot'))==3,'control populations')
    a,put=take('observations/policy_slice.csv','D3','decision at each demand')
    require(len(a)==33,'policy grid')
    for case,o,j,f in register:
        for width in range(919,930):
            v=single(a,case=case,demand_ppm=width)
            require(tuple(int(v[q])for q in ('retained','one_reset','separate_resets'))==
                    (width<=o,width<=j,width<=f),'inclusions')
            status='retain' if width<=o else 'reset'if width<=j else 'separate'if width<=f else 'exclude'
            require(v['policy']==status,'policy choice')
            if width==922:put(case+' at 922',[v],'option rank','policy','retain 1 reset 2 separate 3 exclude 4',
                             ('retain','reset','separate','exclude').index(status)+1)
    a,put=take('observations/point_factors.csv','R25','fixed carrier comparison')
    counts=Counter()
    for r in a:
        status='exceeds'if D(r['lower_ppm'])>0 else 'below or equal'if D(r['upper_ppm'])<=0 else 'open'
        require(r['status']==status and status!='open','closed carrier decision')
        if status=='exceeds':counts[r['comparison']]+=1
    require(len(a)==216 and counts=={'gain':9,'reference':6,'both':6},'counterfactual totals')
    for change in ('source','gain','reference','both'):
        subset=select(a,comparison=change)
        put(change+' point exclusions',subset,'cases','lower_ppm','number strictly positive',counts[change])
    a,put=take('observations/peak_cost.csv','R26','unprimed and primed totals')
    rr=select(a,subset='all')
    n0,n1=[sum(int(r[s])for r in rr)for s in ('unprimed_calls','primed_calls')]
    require(len(rr)==3 and (n0,n1)==(85088,26530),'cost populations')
    put('fewer interval calls',rr,'%','unprimed_calls primed_calls','100 x difference / initial total',100*D(n0-n1)/D(n0))
    put('peak endpoint shift',rr,'ppm','max_endpoint_shift_ppm','max over formal cases',max(D(r['max_endpoint_shift_ppm'])for r in rr))
    return out

