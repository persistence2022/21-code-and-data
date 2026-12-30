from Comparisons import D,DATA,ROOT,OUT,save,read,bounds,unique,insist,agree,ratio
from collections import defaultdict, Counter
from itertools import product
def data(s,n=None):
    return read(DATA,s,n)
def by(rows,**where):
    return [r for r in rows if all(r[key]==val for key,val in where.items())]
def one(rows,**where):
    r,=by(rows,**where)
    return r
def extent(rows,name):
    x=[bounds(r,name)for r in rows]
    return min(v[0]for v in x),max(v[1]for v in x)
def midpoint(r,name):
    lo,hi=bounds(r,name)
    insist(lo>0,name)
    return format((lo+hi)/2,'.4f')
def compare_pct(a,b):
    agree([1+v/100 for v in a],[1+v/100 for v in b])
def cross(a,b):
    return tuple(100*(v-1)for v in ratio(a,b))
def table():
    rank=data('demand/evidence/ranking',343)
    capacity=data('capacity',118)
    rows=[]
    for t in ('100','500'):
        for cmd,label in [('P','P'),('Q','Q'),('joint','Joint'),('retain','Retain')]:
            keys={'case':'n576_H8_T'+t,'command':cmd}
            f,u=(one(rank,quantity=q,**keys)for q in ('elastic','stroke'))
            a,b=(one(capacity,basis=s,**keys)for s in ('tip','band'))
            row=[format(D(f['tension_N'])/1000,'.4f'),label]
            for x in (f,u):
                row.extend(midpoint(x,p)for p in 'PQ')
            row.extend(midpoint(x,'switch_MNm')for x in (a,b))
            agree(ratio(bounds(f,'P'),bounds(u,'Q')),bounds(b,'switch_MNm'))
            rows.append(row)
    title=['Tension\n(kN)','Command','Force P\n(N/N)','Force Q\n(N/N)','Travel P\n(μm/N)','Travel Q\n(μm/N)','At tip\n(MN/m)','Band\n(MN/m)']
    reb=save('Table_7',title,rows)
    insist((ROOT.parent/'Tables/Table_7.csv').read_bytes()==reb.read_bytes(),'table contents or formatting')
    return rank,capacity
def extrema():
    rank,capacity=table()
    meta=unique(data('demand/primary/settings',882),lambda r:r['id'])
    samples=unique(data('demand/primary/sampled',40),lambda r:r['id'])
    main=data('restricted',80)
    env=data('envelopes',686)
    theta=data('demand/evidence/at_maximum',196)
    bychan=data('by_channel',3087)
    fine=unique(data('demand/refined/fine_peaks',6174),lambda r:(r['id'],r['quantity']))
    mp=defaultdict(list)
    for r in data('demand/tip/local_tiles',1597):
        if int(r['possible']):mp[r['id']].append(r)
    cases={(r['case'],r['command'])for r in meta.values()if int(r['paired'])}
    noise=data('demand/evidence/resolution',504)
    modes={(r['case'],r['command'])for r in noise}
    insist((len(cases),len(modes),len(modes&cases),len(modes|cases))==(20,36,7,49),'case count')
    for t,mode in product(['100','500'],['balanced','retain']):
        fixed=by(noise,micro=t,mode=mode)
        insist(len({(D(r['k_kNm']),D(r['d_kNsm']))for r in fixed})==1 and len({(r['n'],r['H'])for r in fixed})==9,'fixed command')
    for role in ['sample','tip']:
        v=by(capacity,basis=role,paired='1')
        insist(len(v)==20 and sum(int(r['opposite'])for r in v)==12,'path directions')
        for r in v:
            s=by(main if role=='sample'else theta,case=r['case'],command=r['command'])
            field='sample'if role=='sample'else'at_tip'
            f,u=[tuple(bounds(one(s,receiver=i,quantity=q),field)for i in '01')for q in ('elastic','stroke')]
            assert_order=lambda x:1 if x[0][0]>x[1][1]else -1 if x[1][0]>x[0][1]else 0
            insist(assert_order(f)*assert_order(u)==1-2*int(r['opposite']),'ordering',role)
    kept=set()
    evidence=[]
    for r in main:
        k=r['sample_id']
        q=r['quantity']
        v=samples[k]
        x=D(v['omega'])
        yes=any(D(z['a'])<=x<=D(z['b']) for z in mp[k])
        insist(bool(int(r['sample_cell_possible']))==yes and x==D(r['sample_w']),'frequency membership')
        if yes:kept.add(k)
        agree(bounds(r,'sample'),bounds(v,q))
        compare_pct(cross(bounds(r,'band'),bounds(r,'sample')),bounds(r,'gain_pct'))
        compare_pct(cross(bounds(r,'same_channel'),bounds(r,'sample')),bounds(r,'frequency_pct'))
        if k==r['winner']:
            insist(bounds(r,'band')==bounds(r,'same_channel') and bounds(r,'channel_pct')==(0,0),'same maximum')
        else:compare_pct(cross(bounds(r,'band'),bounds(r,'same_channel')),bounds(r,'channel_pct'))
    insist(len(kept)==7,'cell count')
    def record(name,V,field,unit):
        lo,hi=extent(V,field)
        evidence.append([name,len(V),lo,hi,unit])
        return lo,hi
    for q,role,sector,speed in [('elastic','force','3','1.27'),('stroke','travel','1','0.75')]:
        t=by(theta,quantity=q,paired='1')
        s=by(main,quantity=q)
        insist(len(t)==len(s)==40,'count')
        for r in t:
            compare_pct(cross(bounds(r,'band'),bounds(r,'at_tip')),bounds(r,'gain_pct'))
        record('sample_to_band_'+role,s,'gain_pct','percent')
        record('tip_to_band_'+role,t,'gain_pct','percent')
        for sub in [q,'centre_'+role if q=='elastic'else 'centre_stroke']:
            v=by(env,quantity=sub)
            insist(len(v)==98 and all((r['sector'],r['Omega'])==(sector,speed) for r in v),'channel',sub)
            margins=[D(r['margin_pct'])for r in v]
            evidence.append(['lead_'+sub,len(v),min(margins),max(margins),'percent'])
        for r in by(bychan,quantity=q):
            positive=q=='elastic'or (r['Omega']=='1.27'and r['sector']in ('1','3'))
            peak=ratio(bounds(r,'P'),bounds(r,'Q'))
            agree(peak,tuple(1+v/10**6 for v in bounds(r,'ppm')))
            insist((peak[0]>1 if positive else peak[1]<1),'per-channel ordering')
        record('P_over_Q_minus_one_'+role,by(rank,quantity=q),'ppm','ppm')
    for q in ('elastic','stroke','tip'):
        t=by(noise,quantity=q)
        for base in ('n768','H10','finest'):
            record(q+'_against_'+base,t,'against_'+base+'_ppm','ppm')
        e=[(D(r['upper'])/D(r['lower'])-1)*10**6 for (_,k),r in fine.items()if k==q]
        insist(len(e)==882 and min(e)>=0 and max(e)<=(D('0.020001')if q=='tip' else D('0.500001')),'width',q,max(e))
        evidence.append(['peak_width_'+q,len(e),min(e),max(e),'ppm'])
    changes=Counter()
    for r in by(capacity,basis='tip'):
        b=one(capacity,basis='band',case=r['case'],command=r['command'])
        low,high=ratio(bounds(b,'switch_MNm'),bounds(r,'switch_MNm'))
        changes[1 if low>1 else -1 if high<1 else 0]+=1
    insist(changes=={1:12,-1:37},changes)
    print('Summary',len(cases),len(modes),len(kept),changes)
    save('Peak_ranges','measure count minimum maximum unit',evidence)
    return meta,fine
def terminal(meta,fine):
    models=unique(data('demand/primary/models',12),lambda r:(r['n'],r['micro'],r['receiver']))
    rows=[]
    for r in data('demand/evidence/impedance',49):
        i=models[r['n'],r['micro'],'0']
        j=models[r['n'],r['micro'],'1']
        for item in ['kc_Nm','mc_kg','mi_kg']:
            insist(abs(D(i[item])/D(j[item])-1)<D('1e-11'),'device parameters')
        kc,mc,mi=[D(i[item])for item in ['kc_Nm','mc_kg','mi_kg']]
        k,d=[1000*D(r[key])for key in ('k_kNm','d_kNsm')]
        a=mc/kc;M=mi+3*mc
        def numerator(x):
            return (1+a*x)*(2*M*(M*x-k)+d*d)-2*a*((k-M*x)**2+d*d*x)
        A,B=numerator(0),numerator(1)-numerator(0)
        left,right=numerator(25),numerator(81)
        Z=lambda v:(((k-M*v*v)**2+(d*v)**2).sqrt())/(1+a*v*v)
        gaps=[D(fine[x,'centre_force']['first'])-D(fine[x,'centre_stroke']['last'])for x,m in meta.items()if (m['case'],m['command'])==(r['case'],r['command'])]
        insist(min(left,right)>D('3.0811e11')and Z(9)>Z(5)>0 and len(gaps)==18 and min(gaps)>D('0.04785'),'monotonicity')
        check=[A,B,min(left,right),Z(5),Z(9),min(gaps)]
        agree(check,[D(r[col])for col in 'intercept slope minimum_numerator low_Z_Nm high_Z_Nm least_carrier_gap'.split()])
        rows.append([r['case'],r['command'],left,right,min(gaps),Z(5),Z(9)])
    save('Impedance','case command numerator_25 numerator_81 gap_min_rad_per_s Z_low_N_per_m Z_high_N_per_m',rows)
    return models
def numerical():
    rows=[]
    for file,n,cols in [('demand/primary/solver_check',148,'tip_rel elastic_rel stroke_rel defect balance port_residual'),('physical_blades/equations',3145,'beam_error terminal_error tower_error tip_difference force_difference travel_difference'),('endpoint_checks/site_checks',508,'full_defect port_defect full_balance port_balance relative')]:
        v=data(file,n)
        for name in cols.split():
            x=[abs(D(r[name]))for r in v]
            insist(max(x)<D('1e-9'),file,name,max(x))
            rows.append([file,n,name,max(x)])
    tests=data('physical_blades/orderings',2846)
    for r in tests:
        insist((D(r['min_ppm'])>0 if int(r['sign'])==1 else D(r['max_ppm'])<0),'physical sign',r['diagnostic'])
    save('Solver_comparisons','source count measure maximum',rows)
def frequency_tests():
    band=data('envelopes',686)
    commands=['P','Q','joint','retain']
    for k in ['n576_H8_T100','n576_H8_T500']:
        insist(set(r['command']for r in by(band,case=k))==set(commands),'reference set')
    example=by(band,case='n576_H8_T500',command='retain',receiver='0')
    lines=[]
    for q, approx in [('tip','6.53'),('stroke','6.61'),('elastic','7.26')]:
        z=one(example,quantity=q)
        w=D(z['frequency']);start=D(z['first']);end=D(z['last'])
        insist(start<=w<=end and format(w,'.2f')==approx,'peak location')
        lines.append([q,w,start,end,z['sector'],z['Omega'],z['band_lo'],z['band_hi']])
    save('Peak_locations','quantity witness_rad_per_s first_rad_per_s last_rad_per_s sector speed_rad_per_s low high',lines)
    f=data('allowance/probes',294)
    for u,k,op in [('3.9322','n576_H8_T100','P'),('3.9474','n576_H8_T500','Q')]:
        failures=by(f,ratio_MNm=u,outcome='higher')
        insist(len(failures)==1 and failures[0]['case']==k and failures[0]['command']==op,'adjacent probe')
    a=by(data('allowance/limits',147),search='freq')
    insist(len(a)==49 and all(x['band_limiting']=='force'for x in a),'full force governs')
    insist(len(by(a,limiting='travel',command='retain'))==9,'false travel')
    bad=by(a,limiting='force',verdict='higher')
    insist(len(bad)==3 and all(r['command']=='P'for r in bad),'wrong value')
    z=one(bad,case='n576_H8_T100')
    insist(midpoint(z,'input_per_travel_N_per_um')=='0.1361','restricted example')
    z=one(data('allowance/limits'),case='n576_H8_T100',command='P',search='band')
    insist(midpoint(z,'input_per_travel_N_per_um')=='0.1250','full example')
    X=extent(bad,'excess_pct')
    insist(D('8.8988')<=X[0]<X[1]<=D('8.9056'),'missed governing force')
    edges=data('carrier_readings/distance',188)
    insist(min(D(r['gap'])for r in edges)>D('0.0005327'),'apparent reversal separation')
def main():
    meta,fine=extrema()
    terminal(meta,fine)
    numerical()
    print('Table, channels, terminal relation and physical-coordinate checks agree')
    frequency_tests()
if __name__=='__main__':main()
