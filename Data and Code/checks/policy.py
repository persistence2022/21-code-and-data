from fractions import Fraction as Q
import collections
from cross_tolerance import FORMAL, need, rows, cmd, at, choose

MODES=('retain','reset','separate','exclude')

def classify(q,fixed,joint,split):
    need(type(q) is int and q>=0,'Nonnegative integer half-width')
    need(0<=fixed<joint<split,'Order of these computed thresholds')
    return MODES[int(q>fixed)+int(q>joint)+int(q>split)]

def exercise():
    need([classify(i,1,2,4)for i in range(6)]==
         ['retain','retain','reset','separate','separate','exclude'],'Endpoint inclusion')
    need(choose(Q(-1),Q(0))=='below or equal'and choose(Q(0),Q(1))=='open','Endpoint sign')
    for x in [3.9,-1,True]:
        try: classify(x,1,2,4)
        except ValueError: pass
        else: raise ValueError('Invalid half-width accepted')

def partition(c):


    exercise()
    records=rows(c/'cross_results/comparison.csv')
    initial=rows(c/'radius_results/cases.csv')
    parts=[];table=[]
    for case in FORMAL:
        load=rows(c/'radius_results'/case/'reassembled.csv')[0]['tension_N']
        x=[r for r in initial if r['case']==case and r['policy']=='retuned']
        xf=rows(c/'border_results'/case/'comparison.csv')
        d={r['policy']:r for r in records if r['case']==case}
        f=int(xf[0]['pass_ppm'])
        need(len(x)==len(xf)==2 and len(d)==3,'Missing case')
        need(all(cmd(a)==cmd(xf[0]) for a in x+xf),'Retained centre changed')
        need(all(a['determination']=='pass' and int(a['radius_ppm'])>=f and
                 Q(a['upper_pct'])<=Q(1,10) for a in x),'Coarse interval')
        need(all(int(a['pass_ppm'])==f and int(a['fixed_out_ppm'])==f+1 and
                 Q(a['effective_high_pct'])<=Q(1,10) for a in xf),'Fixed interval')
        for r in d.values():
            need(r['integer_resolved']=='1' and int(r['fixed'])==f and
                 int(r['excluded_ppm'])==int(r['feasible_ppm'])+1 and
                 Q(r['upper_minus_cap_ppm'])<=0<Q(r['least_lower_minus_cap_ppm']),'Unresolved edge')
        j,a,b=[int(d[k]['feasible_ppm'])for k in ['joint','coarse','fine']]
        need(a==b and cmd(d['coarse'])!=cmd(d['fine']),'Separate designs')
        assigned=classify(922,f,j,a)
        summary=dict(case=case,tension_N=load,retained_ppm=f,joint_ppm=j,
                     coarse_ppm=a,fine_ppm=b,reset_benefit_ppm=j-f,
                     transfer_cost_ppm=a-j,policy_at_922=assigned)
        table.append(summary)
        for q in range(f+1):
            need(classify(q,f,j,a)=='retain','Retained settings')

        for q in range(919,930):
            parts.append(dict(case=case,tension_N=load,demand_ppm=q,
                              policy=classify(q,f,j,a),retained=int(q<=f),
                              one_reset=int(q<=j),separate_resets=int(q<=a)))
    need([v['policy_at_922']for v in table]==['separate','reset','retain'],'Decision example')
    print('Actions at 922 ppm',*[v['policy_at_922']for v in table])
    return table,parts

def counters(moves,parts):

    grid={'coarse':'C','fine':'F','joint':'C'}
    tests=collections.Counter()
    hybrid=collections.Counter()
    data=[]
    labels=set()
    for r in parts:
        action,side,direction=r['command'],r['route'],r['signs']
        key=r['case'],action,side,direction
        need(key not in labels and r['case'] in FORMAL and side in 'PQ' and
             direction in ('nominal','adverse','reverse'),'Unmatched contrast')
        labels.add(key)
        need(r['from_grid']==grid[action] and r['to_grid']!=grid[action],'Orientation')
        states=[]
        for token,prefix in [('source','source'),('reference','source_gain_receiver_ref'),
                             ('gain','receiver_gain_source_ref'),('both','receiver')]:
            lo,hi=at(r,prefix+'_ppm_lo',prefix+'_ppm_hi')
            need(lo<=hi,'Bound order')
            state=choose(lo,hi)
            states.append(state)
            data.append(dict(case=r['case'],command=action,route=side,signs=direction,
                             frequency_rad_s=r['carrier_rad_s'],speed_rad_s=r['speed_rad_s'],
                             sector=r['sector'],radius_ppm=r['radius_ppm'],comparison=token,
                             lower_ppm=r[prefix+'_ppm_lo'],upper_ppm=r[prefix+'_ppm_hi'],status=state))
        need(states[0]=='below or equal'and states[1:]==[r['change_reference_alone'],
                r['hold_reference'],r['receiver_check']],'Classification after rounding')
        active=r in moves
        need(active==(states[3]=='exceeds') and 'open' not in states,'Sign pattern')
        for j in (1,2):
            if states[j]!=states[3]:hybrid[j,action,side,direction,states[j]]+=1
        if active:
            need(states[2]=='exceeds' and (states[1]=='exceeds')==(side=='Q'),'Reference asymmetry')
            need((side,action,r['speed_rad_s'],r['sector']) in
                 [('P','coarse','1.27','3'),('Q','fine','0.75','1')],'Adverse channel')
            tests[side]+=1
    need(len(labels)==54 and len(moves)==6 and tests=={'P':3,'Q':3},'All carrier comparisons')
    expected={(1,'coarse','P','adverse','below or equal'):3,
              (1,'fine','P','adverse','exceeds'):3,
              (2,'joint','P','adverse','exceeds'):3}
    need(hybrid==expected,'Check all hybrid versus complete ratios')
    print('Hybrid departures from the matched ratio',sorted(hybrid.items()))
    print('Fixed carriers by path, cases separated by reference alone',tests,tests['Q'])
    return data
