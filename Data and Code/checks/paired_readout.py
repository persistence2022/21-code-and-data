import argparse,math,io,re,json,csv
from pathlib import Path
from fractions import Fraction as F
from itertools import product
import cross_tolerance as check
from cross_tolerance import need,one,at,rows,C,FORMAL,refread,CAP,P,scale,DIRECTION
HERE=Path(__file__).resolve().parent
from locations import OBS as RECORD
ORIGINAL=RECORD/'scans'
def show(x,upper,n=10):
    q=10**n
    v=(math.ceil if upper else math.floor)(x*q)
    a,b=divmod(abs(v),q)
    return ('-'if v<0 else '')+str(a)+'.'+str(b).zfill(n)
def save_bounds(r,base,u):
    need(u[0]<=u[1],base)
    r[base+'_lo']=show(u[0],False)
    r[base+'_hi']=show(u[1],True)
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def inverse(x):
    need(0<x[0]<=x[1],'Reference interval')
    return 1/x[1],1/x[0]
def factor(a,b):
    s=[i*j*P for i,j in product(a,b)]
    return min(s),max(s)
def matched(c,archive,tag):
    pts=rows(archive/tag/'fixed_frequency.csv')
    ref={g:refread(c/'cross_results'/tag/g)for g in 'CF'}
    effect=[]
    def get(name,g,i,key):
        return one((z for z in pts if (z['case'],z['command'],z['grid'],int(z['route']),z['signs'])==
                   (tag,name,g,i,key)),'Contrast rows')
    def pair(r):return at(r,'low_um_per_N','high_um_per_N')
    for policy,i,role in product(('coarse','fine','joint'),range(2),('adverse','nominal','reverse')):

        old,new=('F','C')if policy=='fine'else('C','F')
        base=get(policy,old,i,role);remote=get(policy,new,i,role)
        fixed=['radius','k_kNm','d_kNsm','Omega','omega','sector']
        need(all(base[t]==remote[t]for t in fixed),'Unmatched observables')
        a,b=pair(base),pair(remote);u,v=ref[old],ref[new]
        gap=sub(b,a)
        at_source=scale(*a,u)
        at_receiver=scale(*b,v)
        gain_only=scale(*b,u)
        reference_only=scale(*a,v)
        total=sub(at_receiver,at_source)
        movement=factor(gap,inverse(u))
        reference=factor(b,sub(inverse(v),inverse(u)))
        need(movement[0]+reference[0]<=total[0]<=total[1]<=movement[1]+reference[1],'Two effects')
        entry=dict(case=tag,command=policy,from_grid=old,to_grid=new,route='PQ'[i],signs=role,
                   radius_ppm=base['radius'],k_kNm=base['k_kNm'],d_kNsm=base['d_kNsm'],
                   speed_rad_s=base['Omega'],carrier_rad_s=base['omega'],sector=base['sector'])
        for name,values in [('gain_delta_um_per_N',gap),('source_ppm',at_source),('receiver_ppm',at_receiver),
                     ('receiver_gain_source_ref_ppm',gain_only),('source_gain_receiver_ref_ppm',reference_only),
                     ('delta_gain_first_ppm',movement),('delta_ref_second_ppm',reference),('net_change_ppm',total)]:
            save_bounds(entry,name,values)
        entry.update(receiver_check=check.choose(*at_receiver),hold_reference=check.choose(*gain_only),
                     change_reference_alone=check.choose(*reference_only))
        effect.append(entry)
    return effect
def cost(archive,label,oldlogs):
    a=rows(archive/label/'peaks.csv')
    channels=rows(archive/label/'all_sectors.csv')
    secs=rows(archive/label/'cost.csv')
    source=oldlogs/(label+'.csv')
    times={}
    for v in rows(source):
        case,g,scan,base,fast=[v[k] for k in 'case grid scan reference_seconds primed_seconds'.split()]
        need(case==label and (g,scan) not in times,'Timing run')
        times[g,scan]=(F(base),F(fast))
    need(len(a)==len(secs)==32 and len(channels)==288 and len(times)==4,'Group size')
    items=[]
    for which,sel in [('initial',lambda r:r['earlier_control']=='1'),('additional',lambda r:r['earlier_control']=='0'),('all',lambda r:True)]:
        s=[(r,t)for r,t in zip(a,secs,strict=True)if sel(r)]
        need(all(r['scan']==t['scan']and r['grid']==t['grid']for r,t in s),'Timing alignment')
        def agg(k):return sum(int(r[k])for r,t in s)
        original,new=agg('base_calls'),agg('fast_calls')
        need(0<new<original,'Interval calls')
        shifts=[P*abs(F(r['base_'+k])-F(r['fast_'+k]))/min(F(r['base_'+k]),F(r['fast_'+k]))for r,t in s for k in ('low','high')]
        v=dict(case=label,subset=which,peaks=len(s),channels=9*len(s),unprimed_calls=original,
               primed_calls=new,local_calls=agg('local_calls'),residual_checks=agg('residual_checks'),
               all_intersect=int(all(F(r['intersection_low'])<=F(r['intersection_high'])for r,t in s)),
               max_endpoint_shift_ppm=show(max(shifts),True),
               reduction_pct=show(F(100*(original-new),original),False,6),
               rescan_unprimed_elapsed_s=show(sum(F(t['seconds'])for r,t in s),True,6))
        u=[times[(r['grid'],r['scan'])]for r,t in s if r['earlier_control']=='1']
        v.update(timed_pairs=len(u),paired_unprimed_s=show(sum(x for x,y in u),True,6)if u else'',
                 paired_primed_s=show(sum(y for x,y in u),True,6)if u else'')
        items.append(v)
    return items
def report(c=C,root=RECORD,tags=FORMAL,write=False,archive=None):
    archive=root/'scans'if archive is None else archive
    logs=root/'timing'
    parts=[];cpu=[]
    for tag in tags:
        parts+=matched(c,archive,tag)
        cpu+=cost(archive,tag,logs)
    moves=[x for x in parts if x['command']!='joint'and x['signs']=='adverse' and
                         x['route']==('P'if x['command']=='coarse'else'Q')]
    need(len(moves)==2*len(tags),'Two directions')
    if write:need(tags==FORMAL and archive==root/'scans','Formal inputs only')
    for name,group in [('adverse_exchange',moves),('carrier_exchange',parts),('peak_cost',cpu)]:
        if tags==FORMAL:
            f=root/(name+'.csv')
            buf=io.StringIO(newline='')
            w=csv.DictWriter(buf,fieldnames=list(group[0]));w.writeheader();w.writerows(group)
            data=buf.getvalue().encode('utf-8-sig')
            if write:f.write_bytes(data)
            need(f.read_bytes()==data,'Exchange table '+name)
    for x in moves:print(x['case'],x['command'],x['route'],*[x[v]for v in
        ['receiver_ppm_lo','receiver_ppm_hi','receiver_gain_source_ref_ppm_lo','source_gain_receiver_ref_ppm_lo']])
    for group in ['initial','additional','all']:
        sv=[u for u in cpu if u['subset']==group]
        print(group,'operations',*[sum(x[k]for x in sv)for k in ('peaks','unprimed_calls','primed_calls','local_calls','residual_checks')],
              'max displacement',max(F(x['max_endpoint_shift_ppm'])for x in sv))
    return moves,parts,cpu
if __name__=='__main__':
    p=argparse.ArgumentParser(description='Tabulate exchanged commands and the cost of the two peak search orders.')
    p.add_argument('--write',action='store_true',help='Recreate only the three derived CSV tables')
    p.add_argument('--pilot',action='store_true')
    x=p.parse_args()
    check.verify(mode='pilot'if x.pilot else'all')
    report(tags=('pilot',)if x.pilot else FORMAL,write=x.write)
