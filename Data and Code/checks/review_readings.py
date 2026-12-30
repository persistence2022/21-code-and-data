import csv
from pathlib import Path
import sys
import argparse


def readcsv(f):
    with f.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def putcsv(f, fields, rows):
    with f.open('x', encoding='utf-8-sig', newline='') as stream:
        w = csv.writer(stream)
        w.writerow(fields)
        w.writerows(rows)


def decisions(S, obs, out):
    from decimal import Decimal as D, getcontext
    from itertools import product
    from collections import Counter, defaultdict
    getcontext().prec=82
    root=S/'cross_results'
    P=D(10)**6;cap=D('1.001')
    def one(path):
     r,=readcsv(path)
     return r
    def key(q):
     return D(q['k_kNm']),D(q['d_kNsm'])
    def match(x,y,eps='1e-23'):
     assert abs(x-D(y))<=D(eps),(str(x),str(y))
    def cover(data):

     cells={(int(r['level']),int(r['key']))for r in data}
     if len(cells)!=len(data)or not cells:return False
     for depth in range(max(i for i,_ in cells),0,-1):
      active={k for d,k in cells if d==depth}
      if any(not 0<=k<4**depth for k in active):return False
      parent={x//4 for x in active}
      if len(parent)*4!=len(active):return False
      for p in parent:
       if (depth-1,p)in cells:return False
       cells.add((depth-1,p))
      cells-={(depth,i) for i in active}
     return cells=={(0,0)}
    formal=readcsv(obs/'policy_breaks.csv')
    assert len(formal)==3
    lookup={q['case']:q for q in formal}
    summaries=[r for r in readcsv(root/'comparison.csv') if r['case'] in lookup]
    assert len(summaries)==9 and len({(r['case'],r['policy']) for r in summaries})==9
    m1=[];v1=[];ncontrols=0;total=0
    for r in summaries:
     case=r['case'];policy=r['policy'];q=root/case/policy
     mesh={'coarse':'C','fine':'F','joint':'CF'}[policy]
     u,v=key(r);h=int(r['feasible_ppm']);w=h+1
     assert int(lookup[case][policy+'_ppm'])==h
     assert int(r['excluded_ppm'])==w and int(r['attempts'])==1
     upper=[];trials=0
     for grid in mesh:
      z=root/case/grid
      ref=one(z/'reference.csv')
      upper_ref=min(D(ref['old_high']),D(ref['fresh_high']))
      lower_ref=max(D(ref['old_low']),D(ref['fresh_low']))
      assert D(ref['Q_upper'])<lower_ref<=upper_ref
      t=q/'test0'/grid
      decisions=readcsv(t/'decision.csv')
      bands=readcsv(t/'bands.csv')
      assert len(bands)==72 and len(decisions)==2
      for route in (0,1):
       a,=[x for x in decisions if int(x['route'])==route]
       assert key(a)==(u,v) and int(a['ppm'])==h
       grouped=defaultdict(list)
       for x in bands:
        if int(x['route'])!=route:continue
        pair=[]
        for actual,base in zip(key(x),(u,v)):
         span=(actual/base-1)*P
         sgn=1 if span>0 else -1
         match(span,D(sgn*h),'0.00000001')
         pair.append(sgn)
        grouped[tuple(pair)].append(x)
       allsigns=set(product((-1,1),repeat=2))
       assert set(grouped)==allsigns
       bounds={}
       for c,y in grouped.items():
        assert len(y)==9 and {(D(p['Omega']),int(p['sector']))for p in y}==set(product(map(D,('.75','1','1.27')),(1,2,3)))
        assert all(D(p['left'])==5 and D(p['right'])==9 and D(p['gap'])==0 for p in y)
        bounds[c]=max(D(p['lo'])for p in y),max(D(p['hi'])for p in y)
        total+=1;trials+=1
       winner=max(allsigns,key=lambda x:bounds[x][0])
       lo,hi=bounds[winner]
       delta=lo-max(bounds[x][1]for x in allsigns-{winner})
       assert winner==((-1,1)if route==0 else(1,-1))
       ratio=delta/D(a['four_remainders'])
       assert ratio>1 and a['strict']=='1'
       net_hi=P*(hi/lower_ref-cap);net_lo=P*(lo/upper_ref-cap)
       assert net_lo<=net_hi<0
       match(net_hi,a['upper_ppm']);match(net_lo,a['lower_ppm'])
       upper.append((net_hi,grid,route))
       v1.append([case,policy,grid,'PQ'[route],h,u,v,*winner,lo,hi,lower_ref,upper_ref,a['four_remainders'],delta,format(ratio,'.9f'),format(net_lo,'.15f'),format(net_hi,'.15f')])
     worst,govern,route=max(upper)
     match(worst,r['upper_minus_cap_ppm'])
     leaves=readcsv(q/'leaves.csv')
     assert cover(leaves)

     for wrong in [leaves[1:],leaves+leaves[:1],leaves+[dict(level=0,key=0)]]:
      assert not cover(wrong)
      ncontrols+=1
     dom=one(q/'domains.csv')
     guard=D(dom['guard_ppm']);assert guard==D('0.0002')
     least=min(leaves,key=lambda s:D(s['minimum']))
     gap=(D(least['minimum'])-cap)*P
     assert gap>guard and int(dom['pending'])==0 and int(dom['ppm'])==w
     match(gap,r['least_lower_minus_cap_ppm'])
     assert len(leaves)==int(r['leaves'])
     m1.append([case,policy,r['P_grid'],r['Q_grid'],h,u,v,trials,govern,'PQ'[route],r['upper_minus_cap_ppm'],w,len(leaves),least['level'],least['key'],format(gap,'f'),guard,format(gap/guard,'f')])
    assert total==96 and ncontrols==27 and sum(x[12]for x in m1)==1482

    z=readcsv(obs/'carrier_exchange.csv')
    verdict=lambda a,k:1 if D(a[k+'_lo'])>0 else (0 if D(a[k+'_hi'])<=0 else None)
    d1=[]
    for r in z:
     answers=[verdict(r,v)for v in ('source_ppm','receiver_ppm','receiver_gain_source_ref_ppm','source_gain_receiver_ref_ppm')]
     assert answers[0]==0 and None not in answers
     d1.append([r['case'],r['command'],r['from_grid'],r['to_grid'],r['route'],r['signs'],r['radius_ppm'],r['speed_rad_s'],r['carrier_rad_s'],r['sector'],*answers,r['receiver_ppm_lo'],r['receiver_ppm_hi']])
    assert len(d1)==len(set(tuple(v[:6])for v in d1))==54
    conf=[]
    for j,nm in [(12,'gain'),(13,'reference')]:
     counts=Counter((r[11],r[j])for r in d1)
     tally=[counts[k]for k in ((1,1),(1,0),(0,1),(0,0))]
     assert tally==([6,0,3,45]if j==12 else[3,3,3,45])
     conf.append([nm,*tally,len(d1)])
    assert {(x[1],x[4],x[5])for x in d1 if x[11]}=={('coarse','P','adverse'),('fine','Q','adverse')}
    if out is not None: putcsv(out/'command_bounds.csv','balance case P_grid Q_grid pass_half_width_ppm stiffness_kN_m damping_kNs_m corners maximizing_grid maximizing_path upper_minus_cap_ppm reject_half_width_ppm terminal_boxes minimum_depth minimum_key lower_minus_cap_ppm guard_ppm guard_ratio'.split(),m1)
    if out is not None: putcsv(out/'channels_and_corners.csv','balance case grid path half_width_ppm stiffness_kN_m damping_kNs_m stiffness_sign damping_sign peak_lower peak_upper reference_lower reference_upper four_remainders corner_gap strict_ratio lower_minus_cap_ppm upper_minus_cap_ppm'.split(),v1)
    if out is not None: putcsv(out/'common_frequency_substitution.csv','balance command from_grid to_grid path error half_width_ppm speed_rad_s carrier_rad_s channel original_violation transferred_violation gain_only_violation reference_only_violation lower_minus_cap_ppm upper_minus_cap_ppm'.split(),d1)
    if out is not None: putcsv(out/'classification_counts.csv','substitution true_violation missed false_alarm true_pass total'.split(),conf)
    print('Checks',total,total*9,ncontrols,'margin ratios',min(D(x[-1])for x in m1),min(D(x[-3])for x in v1),conf)


def device(S, obs, out):
    import math, cmath, numpy as np
    from itertools import product
    dev=obs/'device'
    freq=readcsv(dev/'carrier_orders.csv')
    press=readcsv(dev/'carrier_controls.csv')
    inputpoints=readcsv(dev/'carrier_probes.csv')
    comp=readcsv(dev/'sideband_comparison.csv')
    masks={'carrier':{0},'lower_only':{-1,0},'upper_only':{0,1},'first_pair':{-1,0,1}}
    nm={'no_lower':{-1},'no_upper':{1},'no_first_pair':{-1,1},'all':set()}
    def allowed(mode,n):
     if mode in masks:return n in masks[mode]
     return n not in nm[mode]
    def complex_series(raw,mode,kind):
     k='elastic' if kind=='force' else 'u'
     unit='_m_per_N' if kind=='stroke' and 'placement' in raw[0]else ''
     return {int(r['order']):complex(float(r[k+'_Re'+unit]),float(r[k+'_Im'+unit]))*(1.e6 if kind=='stroke' else 1) for r in raw if allowed(mode,int(r['order']))}
    def peak(terms):

     order=sorted(terms)
     def val(angle):return abs(sum(terms[n]*cmath.exp(1j*n*angle) for n in order))/math.sqrt(3)
     if len(order)==1:return val(0.),0.
     bound=max(order)-min(order)
     coeff=np.zeros(2*bound+1,dtype=complex)
     for i in order:
      for j in order:coeff[bound+i-j]+=(i-j)*terms[i]*terms[j].conjugate()
     roots=np.roots(coeff[::-1])
     phase=[cmath.phase(z) for z in roots if abs(abs(z)-1)<1e-5]
     assert len(phase)>=2,(terms,phase)
     score,angle=max((val(t),t)for t in phase)

     a=np.zeros(8192,complex)
     for n in order:a[n]=terms[n]
     witness=max(np.abs(np.fft.fft(a)))/math.sqrt(3)
     assert score+1e-11>=witness
     return score,angle
    raw={}
    for r in comp:
     key=r['case']
     if key not in raw:raw[key]=readcsv(S/'balance_results'/key/'harmonics.csv')
    items=[];diff=[]
    for group,data,prefix in [('original',comp,'_ratio'),('refined',press,'')]:
     for row in data:
      case=row['case'];mode=row['terms'];selected=[]
      for k in [0,1]:
       if prefix:rows=[r for r in raw[case] if (r['method'],r['owner'],r['receiver'])==(row['method'],row['owner'],str(k))]
       else:rows=[r for r in freq if (r['case'],r['placement'],r['receiver'])==(case,row['placement'],str(k))]
       assert rows
       selected.append(rows)
      for kind in ['force','stroke']:
       vals=[peak(complex_series(w,mode,kind)) for w in selected]
       if prefix:
        for letter,(s,_) in zip('PQ',vals):
         tag=kind+'_'+letter
         unit='N_per_N' if kind=='force' else 'um_per_N'
         low=float(row[tag+'_low_'+unit]);high=float(row[tag+'_high_'+unit])
         assert low-1e-12*max(1.,s)<=s<=high+1e-12*max(1.,s)
       ctr=1.e6*(vals[0][0]/vals[1][0]-1)
       low,high=[float(row[kind+prefix+'_'+z+'_ppm'])for z in ('low','high')]
       assert low-1e-7<=ctr<=high+1e-7 and (ctr>0)==(row[kind+'_larger']=='P')
       items.append([group,case,row.get('method','1'),row.get('owner','2'),row.get('placement','stored'),mode,kind,*vals[0],*vals[1],ctr,low,high])
    if out is not None: putcsv(out/'channel_stationarity.csv','calculation condition method tuning_target frequency_choice retained_spectrum quantity P_extremum P_rad Q_extremum Q_rad relative_difference_ppm evidence_lower_ppm evidence_upper_ppm'.split(),items)
    print(len(items),'stations comparisons',len(items)*2,'stationary phase extremes, largest interval width',max(a[-1]-a[-2]for a in items))
    cases=sorted({q['case'] for q in press})
    def forces(c,g,i):return next(r for r in freq if r['case']==c and r['placement']==g and int(r['receiver'])==i and r['order']=='0')
    def select(r):return float(r['omega_rad_s']),float(r['tip_um_per_N']),math.hypot(float(r['elastic_Re']),float(r['elastic_Im']))/math.sqrt(3)
    for c,i in product(cases,(0,1)):
     (w,t,f),(v,y,a),(p,b,z),(q,d,h),(mid,mt,mf)=[select(forces(c,key,i)) for key in ('stored','quadratic_narrow','common_P','common_Q','common_mid')]
     low=(mf-h)/(mid-q);high=(z-mf)/(p-mid)
     delta=(a-f)/(v-w)
     assert low>0 and high>0 and delta>0
     inputs=[u for u in inputpoints if u['case']==c and int(u['receiver'])==i]
     assert all((float(u['k_kNm']),float(u['d_kNsm']))==(568.66907582133547,114.97733310686814) for u in inputs)
     diff.append([c,'PQ'[i],len(inputs),w,v,v-w,t,y,1e6*(y/t-1),f,a,1e6*(a/f-1),low,high,delta,*[max(abs(float(u[k]))for u in inputs)for k in ('residual','reciprocity','reaction_error')]])
    if out is not None: putcsv(out/'carrier_refinement.csv','case path unique_evaluations witness_rad_s refined_rad_s shift_rad_s original_tip_um_N refined_tip_um_N tip_change_ppm original_force_N_N refined_force_N_N force_change_ppm lower_secant_s_rad upper_secant_s_rad joined_secant_s_rad port_residual reciprocity_difference balance_residual'.split(),diff)
    assert len(inputpoints)==sum(r[2]for r in diff)
    print('examined',len(inputpoints),len(freq),sum((q['terms']=='all'and q['force_larger']!=q['stroke_larger'])for q in comp))
    assert len(items)==656 and len(freq)==658 and len(press)==168 and len(comp)==160
    assert all(0<r[8]<.018 for r in diff)


def verify(data, observations, out=None):
    from decimal import localcontext
    if sys.flags.optimize:
        raise RuntimeError('Leave assertions enabled')
    with localcontext():
        decisions(data, observations, out)
    device(data, observations, out)


if __name__=='__main__':
    p=argparse.ArgumentParser(description='Independent readouts of the common tuning limits and device force comparisons.')
    p.add_argument('--work',type=Path,required=True)
    args=p.parse_args()
    home=Path(__file__).resolve().parents[1]
    directory=args.work.resolve()
    if directory.is_relative_to(home) or home.is_relative_to(directory) or directory.exists():
        p.error('Supply a new output directory outside the archive')
    directory.mkdir(parents=True,exist_ok=False)
    verify(home/'numerical', home/'observations',directory)
