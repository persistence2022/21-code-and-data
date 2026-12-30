from Records import *
from itertools import product
from decimal import ROUND_FLOOR,ROUND_CEILING

corners=data(18,'corners')
shared=data(18,'common_commands')
exchange=data(18,'exchange')
channel=read(DATA/'Channel_changes.csv')
q=D('0.0001')
M=D(10)**6

def label(a):return bool(D(a['receiver_ppm_lo'])>0)
def grid_effects():
    result=[]
    for load,case in zip(TENSIONS,CASES,strict=True):
        r=one(shared,case=case,policy='joint')
        for j,name in enumerate('PQ'):
            pair=[one(corners,case=case,grid=grid,route=j,policy='joint') for grid in 'CF']
            for a in pair:
                require([a[k]for k in ('ppm','k_kNm','d_kNsm')]==[r[k]for k in ('feasible_ppm','k_kNm','d_kNsm')],'same command')
                require(D(a['upper_ppm'])<=0 and a['strict']=='1','full band')
                require((int(a['u']),int(a['v']))==((-1,1),(1,-1))[j],'active corner')
            c,f=pair
            lo=D(f['lower_ppm'])-D(c['upper_ppm'])
            hi=D(f['upper_ppm'])-D(c['lower_ppm'])
            require(lo<=hi and (lo>0 if j==0 else hi<0),'direction')
            worst='F' if lo>0 else 'C'
            require(worst==r[name+'_grid'],'controlling grid')
            result.append(dict(tension_kN=load,path=name,ppm=r['feasible_ppm'],k_kNm=r['k_kNm'],d_kNsm=r['d_kNsm'],
                               coarse_low=c['lower_ppm'],coarse_high=c['upper_ppm'],fine_low=f['lower_ppm'],fine_high=f['upper_ppm'],
                               delta_low_ppm=lo,delta_high_ppm=hi,controlling_grid=worst))
    for path,low,high in [('P','2.3321','2.4321'),('Q','-2.8155','-2.7118')]:
        a=subset(result,path=path)
        require(min(x['delta_low_ppm']for x in a).quantize(q,rounding=ROUND_FLOOR)==D(low),'lower enclosure')
        require(max(x['delta_high_ppm']for x in a).quantize(q,rounding=ROUND_CEILING)==D(high),'upper enclosure')
    return result

def transfer():
    trials=[]
    for case,kind,path,pair in product(CASES,('coarse','fine','joint'),'PQ',('adverse','nominal','reverse')):
        x=one(exchange,case=case,command=kind,route=path,signs=pair)
        r=one(shared,case=case,policy=kind)
        require(x['radius_ppm']==r['feasible_ppm'],'radius')
        grids=x['from_grid']+x['to_grid']
        require(grids==('FC'if kind=='fine'else 'CF'),'direction')
        s={'nominal':0,'adverse':1,'reverse':-1}[pair]*(1 if path=='P'else -1)
        for key,z in (('k_kNm',-s),('d_kNsm',s)):
            require(D(x[key])==D(r[key])*(1+D(x['radius_ppm'])*z/M),'fixed realized setting')
        require(D(x['source_ppm_hi'])<=0 and D(x['source_ppm_lo'])<=D(x['source_ppm_hi']),'source check')
        require(D(x['receiver_ppm_hi'])<=0 or D(x['receiver_ppm_lo'])>0,'receiving decision')
        fail=pair=='adverse' and (kind,path)in (('coarse','P'),('fine','Q'))
        require(label(x)==fail,'counterexample pattern')
        low=D(x['receiver_ppm_lo'])-D(x['source_ppm_hi'])
        high=D(x['receiver_ppm_hi'])-D(x['source_ppm_lo'])
        near(x['net_change_ppm_lo'],low,2.e-10)
        near(x['net_change_ppm_hi'],high,2.e-10)
        trials.append(dict(case=case,command=kind,path=path,signs=pair,from_to=grids,
                           radius_ppm=x['radius_ppm'],k_delivered=x['k_kNm'],d_delivered=x['d_kNsm'],
                           Omega=x['speed_rad_s'],sector=x['sector'],carrier=x['carrier_rad_s'],
                           lower_change_ppm=low,upper_change_ppm=high,exceeds=int(fail)))
    require(len(trials)==len(exchange)==54 and sum(x['exceeds']for x in trials)==6,'transfer counts')
    return trials

def decisions():
    rows=[]
    all_targets=data(16,'comparison')
    require(len(all_targets)==25 and len(subset(all_targets,group='amplitude'))==8,'tested configurations')
    require(all(D(r['P_raw_high_pct'])<D('.1')for r in all_targets),'shared cap')
    require(sum(D(r['individual_low_pct'])>D('.1')for r in all_targets)==15,'individual target')
    joint=data(16,'summary')
    for r in read(DATA/'Gain_factors.csv'):
        a=one(joint,micro=r['micro'])
        low=D(a['individual_low_pct'])/100+1
        high=D(a['absolute_high_pct'])/100+1
        limit=D('1.001')
        eps=D('.000270')
        K=(1+eps)/(1-eps)
        exc=(low-limit)/(low+limit)
        adm=(limit-high)/(limit+high)
        near(exc,r['exclusion_error_strict'],1.e-13)
        near(adm,r['common_error_closed'],1.e-13)
        require(low/K>limit>=high*K,'opposite decisions under uniform perturbation')
        overlap_lo=max(D(v['share_low']) for v in joint)
        overlap_hi=min(D(v['share_high']) for v in joint)
        require(overlap_lo<overlap_hi,'common share brackets')
        rows.append(dict(load_index=r['micro'],strict_individual_error_pct=exc*100,closed_common_error_pct=adm*100,
                         individual_under_error_pct=(low/K-1)*100,common_under_error_pct=(high*K-1)*100,
                         overlap_lo_pct=overlap_lo*100,overlap_hi_pct=overlap_hi*100))
    require([r['load_index']for r in rows]==['0','100','500'],'all three tensions')
    return rows

if __name__=='__main__':
    emit('Grid_effects',grid_effects())
    emit('Transfer_signs',transfer())
    emit('Refined_accuracy',decisions())
    changes=subset(channel,route=0,u=1)
    require(len(changes)==6 and len(channel)==24,'channel counts at all tensions')
    require(max(abs(D(r[k]))for r in channel for k in ('fixed_low_ppm','fixed_high_ppm'))<D('.5775'),'fixed channel')
    for case in CASES:
        for sign in (-1,1):
            z=one(changes,case=case,v=sign)
            a,b=D(z['switch_low_ppm']),D(z['switch_high_ppm'])
            require(a<=b and a*sign<0 and b*sign<0,'switching sign')
            require(a*D(z['fixed_low_ppm'])<0 and b*D(z['fixed_high_ppm'])<0,'opposite contributions')
    magnitude=[abs(D(z[k]))for z in changes for k in ('switch_high_ppm','switch_low_ppm')]
    require(min(magnitude)>=D('412.2866') and max(magnitude)<=D('413.3414'),'switch range')
    main=data(18,'original_grid')
    cmds=data(17,'commands')
    crude=read(DATA/'Full_square.csv')
    paired=[]
    for load,case in zip(TENSIONS,CASES,strict=True):
        sep=subset(main,case=case,policy='separate')
        require(len(sep)==2 and all(z['radius_ppm']=='1000'and D(z['gap'])>D(z['four_remainders'])for z in sep),'corner dominance')
        for r in subset(main,case=case):
            expected=(1,-1) if r['route']=='1' or r['policy']=='separate' else (-1,1)
            require((int(r['u']),int(r['v']))==expected,'critical error signs')
        upper=max(D(r['upper_pct'])for r in sep)
        aux=max(D(r['upper_pct'])for r in subset(crude,case=case))
        nine=D(one(cmds,case=case,role=2,group='all',command='known')['high_pct'])
        shared_lower=D(one(cmds,case=case,role=2,group='all',command='common')['robust_lower_pct'])
        near(upper,nine,1.e-12)
        require(upper<=D('.08182') and upper<=aux<D('.08197'),'continuous bounds')
        gain=(shared_lower-max(upper,nine))*10000
        require(gain>=D('236.9731'),'path information')
        paired.append(dict(tension_kN=load,known_with_remainder_pct=aux,known_strict_corner_pct=upper,
                           known_nine_state_pct=nine,shared_lower_pct=shared_lower,min_improvement_ppm=gain))
    emit('Information_gain',paired)
