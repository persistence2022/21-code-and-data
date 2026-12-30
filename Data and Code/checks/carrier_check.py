from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile
from sideband_test import calculate, enclose, keep, need, ppm, table, MODES

HERE=Path(__file__).resolve().parent
CASES=('n384_H6_T500','n576_H8_T500','n768_H8_T500')
WHERE=('stored','common_P','common_Q','common_mid','bounded','quadratic_wide','quadratic_narrow')


def verify(folder,component):
    observations=table(folder/'carrier_controls.csv')
    spectra=table(folder/'carrier_orders.csv')
    trials=table(folder/'carrier_probes.csv')
    comp={(t['case'],t['terms']):t for t in component if t['case'] in CASES and t['method']=='1'}
    need(len(comp)==24, 'Unloaded settings')
    near={}
    for z in trials:
        c=z['case']
        b=comp[c,'all']
        need(all(Q(z[t])==Q(b[t]) for t in ('k_kNm','d_kNsm')), 'Probe command')
        need(max(abs(Q(z[t])) for t in ('residual','reciprocity'))<Q(1,10**10)
             and abs(Q(z['reaction_error']))<Q(1,10**9),'Port checks')
        key=(c,int(z['receiver']),Q(z['omega_rad_s']))
        need(key not in near,'Repeated harmonic solve')
        near[key]=Q(z['tip_um_per_N'])
    grouped=defaultdict(list)
    for z in spectra:
        grouped[z['case'],z['placement'],int(z['receiver'])].append(z)
    need(set(grouped)==set(product(CASES,WHERE,(0,1))) and len(spectra)==658,'All orders expected')
    records={(r['case'],r['placement'],r['terms']):r for r in observations}
    need(set(records)==set(product(CASES,WHERE,MODES)) and len(observations)==168,'All treatments')
    for (case,place,mode),r in records.items():
        b=comp[case,mode]
        need(r['speed_rad_s']=='.75' and r['sector']=='1' and
             all(Q(r[t])==Q(b[t]) for t in ('k_kNm','d_kNsm')), 'Held setting')
        for i,letter in enumerate('PQ'):
            carrier=Q(r['carrier_'+letter])
            gain=Q(r['tip_'+letter+'_um_per_N'])
            need(near[case,i,carrier]==gain,'Carrier solve missing')
            if place=='stored':
                need(Q(b['carrier_'+letter])==carrier,'Wrong witness')
            elif place.startswith('common'):
                p,q=map(Q,[b['carrier_P'],b['carrier_Q']])
                need({'common_P':p,'common_Q':q,'common_mid':(p+q)/2}[place]==carrier,'Common carrier')
            else:
                need(abs(carrier-Q(b['carrier_'+letter]))<Q(1,500),'Out of local bracket')
                prev=Q(records[case,'stored',mode]['tip_'+letter+'_um_per_N'])
                need(0<gain/prev-1<Q(2,10**8),'Small change of primary gain')
            h=int(case.split('_')[1][1:])
            block=grouped[case,place,i]
            need(len(block)==2*h+1 and set(int(x['order']) for x in block)==set(range(-h,h+1)),
                 'Order support')
            need(all(Q(x['omega_rad_s'])==carrier and Q(x['tip_um_per_N'])==gain
                     and all(x[k]==r[k] for k in ('k_kNm','d_kNsm')) for x in block),'Response assignment')
        for tag,base,end,scale in [('force','elastic','',1),('stroke','u','_m_per_N',10**6)]:
            bounds=[]
            for i in (0,1):
                vals={int(s['order']):tuple(scale*Q(s[base+axis+end]) for axis in ('_Re','_Im'))
                      for s in grouped[case,place,i] if keep(mode,int(s['order']))}
                lo,hi,_,_=enclose(vals)
                bounds.append((lo,hi))
            (a,f),(c,d)=bounds
            need(r[tag+'_low_ppm']==ppm(a,d,False) and r[tag+'_high_ppm']==ppm(f,c,True),
                 'Signed ratio not reproduced')
            p=tag=='force' and place=='stored' and mode in ('carrier','no_first_pair','lower_only','no_upper')
            need((a>d if p else f<c) and r[tag+'_larger']==('P' if p else 'Q'),'Path order')
            if place=='stored':
                need(Q(r[tag+'_low_ppm'])<=Q(b[tag+'_ratio_high_ppm']) and
                     Q(r[tag+'_high_ppm'])>=Q(b[tag+'_ratio_low_ppm']),'Original frequency agreement')
    print('Local comparisons',len(records),'complex order records',len(spectra),'port solves',len(near))


def run(data,obs,save,csv_records,emit):
    folder=obs/'device'
    groups=table(folder/'stroke_force.csv')
    result=calculate(data,groups)
    need(len(result)==160,'Spectral controls')
    for mode,number in [('carrier',15),('all',12)]:
        cases=[q for q in result if q['terms']==mode]
        need(sum(q['opposite'] for q in cases)==number,'Force versus stroke')
        need(all(q['opposite']==((q['sector_P']!=q['sector_Q']) or
               (mode=='carrier' and q['method']=='1' and q['case'] in CASES)) for q in cases),'Switch set')
    csv_records(folder/'sideband_comparison.csv',result,save)
    if save:
        with tempfile.TemporaryDirectory(prefix='carrier_response_') as sub:
            subprocess.run([sys.executable,'-B','-u',str(HERE/'sideband_controls.py'),str(data),sub],
                           check=True)
            for f in ('carrier_controls.csv','carrier_orders.csv','carrier_probes.csv'):
                emit(folder/f,(Path(sub)/f).read_bytes(),True)
    verify(folder, result)

