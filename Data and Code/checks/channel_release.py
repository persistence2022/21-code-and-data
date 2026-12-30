from pathlib import Path
from fractions import Fraction as R
from collections import defaultdict,Counter
from itertools import product
from decimal import Decimal as D,localcontext,ROUND_FLOOR,ROUND_CEILING
import csv,io

def need(test,*msg):
    if not test:raise ValueError(str(msg))
def rows(root,name,count):
    with (root/(name+'.csv')).open(encoding='utf-8-sig',newline='') as fp:
        items=list(csv.DictReader(fp))
    need(len(items)==count,name,len(items))
    return items
def index(items,keys):
    out={tuple(d[k] for k in keys):d for d in items}
    need(len(items)==len(out),'duplicate',keys)
    return out
def interval(r,lo,hi):
    a,b=R(r[lo]),R(r[hi])
    need(0<a<=b,a,b)
    return a,b
def limit(a,b):
    return a[0]/b[1],a[1]/b[0]
def outer(v,up):
    with localcontext() as c:
        c.prec=22
        c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        d=D(v.numerator)/D(v.denominator)
        need((R(d)>=v if up else R(d)<=v),'rounding')
        return str(d)
def values(name,pair):
    return {name+suffix:outer(v,i)for i,(suffix,v) in enumerate(zip(('_lo','_hi'),pair))}
def contrast(x,y,same):
    if same:
        need(x==y,'identity')
        return R(0),R(0)
    return tuple(100*(q-1)for q in limit(x,y))
def sign(r):
    a,b=r
    return 'same' if a==b==0 else 'up' if a>0 else 'down' if b<0 else 'unresolved'
def release_gain(full,restricted):


    factors=[]
    for q in ('elastic','stroke'):
        if full[q][0]==restricted[q][0]:
            need(full[q][1]==restricted[q][1],'coincident interval')
            factors.append((R(1),R(1)))
        else:
            interval=limit(full[q][1],restricted[q][1])
            need(interval[0]>1,'untested identity')
            factors.append(interval)
    return tuple(100*(q-1)for q in limit(*factors))
def below(r,v=R(18,5)):
    return 'force' if r[0]>v else 'travel' if r[1]<v else 'undecided'
def safe(a,b):
    return min(a[1],b[1]),max(a[0],b[0])
def owner(subset,enclosed):


    candidates=sorted(subset)
    mx=max(candidates,key=lambda q:enclosed[q][0])
    runner=max(enclosed[j][1]for j in candidates if j!=mx)
    gap=enclosed[mx][0]-runner
    need(gap>0,'competitive maxima',mx,gap)
    return mx,enclosed[mx],gap
def study(demand,limit_cases=None):
    settings=rows(demand,'primary/settings',882)
    meta={s['id']:s for s in settings}
    peak=rows(demand,'refined/fine_peaks',6174)
    tab=index(peak,['id','quantity'])
    need(len(meta)==882 and {k[0]for k in tab}==set(meta),'id universe')
    active=defaultdict(list)
    for r in rows(demand,'tip/local_tiles',1597):
        if r['possible']=='1':
            need(r['id'] in meta and r['subdivided']=='0','terminal candidate')
            active[r['id']].append(r)
    settings_by=defaultdict(dict)
    for s in settings:
        physical=tuple(R(s[q]) for q in ('n','H','tension_N','k_kNm','d_kNsm'))
        coord=(int(s['receiver']),R(s['Omega']),int(s['sector']))
        need(coord not in settings_by[physical],'repeated physical condition')
        settings_by[physical][coord]=s['id']
    need(len(settings_by)==49,'design count')
    cap=index(rows(demand,'evidence/capacity',118),['case','command','basis'])
    records=[];tests=[];gaps=[]
    nominal={'C1':(R('0.75'),1),'U3':(R('1.27'),3)}
    card={v:k for k,v in nominal.items()}
    for setting,by in sorted(settings_by.items()):
        if limit_cases is not None and len(records)>=limit_cases:break
        need(set(by)==set(product(range(2),[R('0.75'),R(1),R('1.27')],range(1,4))),'incomplete channels')
        def desc(id):
            r=meta[id]
            return (int(r['receiver']),R(r['Omega']),int(r['sector']))
        def short(id):
            i,w,c=desc(id)
            return 'PQ'[i]+'.'+card[w,c]
        conditions=list(by.values())
        fields='case command n H micro k_kNm d_kNsm'.split()
        s0=meta[conditions[0]]
        item={k:s0[k]for k in fields}
        need(all(all(meta[x][k]==v for k,v in item.items())for x in conditions),'label mismatch')
        lo={}
        for q in ('tip','elastic','stroke'):
            lo[q]={x:interval(tab[x,q],'lower','upper')for x in conditions}
        chosen=[];tg=[]
        for i in (0,1):
            ids=[x for p,x in by.items()if p[0]==i]
            hits=[x for x in ids if x in active]
            need(len(hits)==1,'multiple possible channels',hits)
            x=hits[0];chosen.append(x)


            low=max([lo['tip'][x][0]]+[R(z['tip_lo'])for z in active[x]])
            rival=max(lo['tip'][y][1]for y in ids if y!=x)
            need(low>rival,'tip channel needs union',item,x,float(low-rival))
            tg.append((low/rival-1)*10**6)
        pattern=tuple(short(x)[2:]for x in chosen)
        tag='/'.join(pattern)
        base={**item,'P':chosen[0],'Q':chosen[1],'pattern':tag}
        restricted={}
        for q in ('elastic','stroke'):
            possible={x:(min(R(r[q+'_min'])for r in active[x]),max(R(r[q+'_max'])for r in active[x]))for x in chosen}
            restricted[q]=owner(chosen,possible)
        def extremes(z):
            return {v:owner(z,lo[v])for v in ('elastic','stroke')}
        full=extremes(conditions);same=extremes(chosen)
        def switch(d):return limit(d['elastic'][1],d['stroke'][1])
        def retained(d,q):return d[q][0]==full[q][0]
        def describe(prefix,d):
            return {prefix+'_force_path':short(d['elastic'][0]),prefix+'_travel_path':short(d['stroke'][0]),
                    **values(prefix+'_force',d['elastic'][1]),**values(prefix+'_travel',d['stroke'][1]),
                    **values(prefix+'_ratio',switch(d))}
        need(short(full['elastic'][0])=='P.U3'and short(full['stroke'][0])=='Q.C1','global pair')
        orig,free,final=map(switch,[restricted,same,full])
        for typ,lim in [('tip',orig),('band',final)]:
            cap0=cap[item['case'],item['command'],typ]
            for num,ref in zip(lim,interval(cap0,'switch_MNm_lo','switch_MNm_hi')):
                need(abs(num-ref)<R('5e-14'),'agreement')
        df=contrast(free,orig,False)
        dc=release_gain(full,same)
        dt=contrast(final,orig,False)
        need((100+df[0])*(100+dc[0])<=100*(100+dt[0]) and
             (100+df[1])*(100+dc[1])>=100*(100+dt[1]),'nested ratio closure')
        records.append({**base, 'tip_gap_ppm':outer(min(tg),0),**describe('tip',restricted),
                 **describe('freq',same),**describe('band',full),
                 **values('frequency_pct',df),**values('channel_pct',dc),**values('total_pct',dt),
                 'frequency_dir':sign(df),'channel_dir':sign(dc),'total_dir':sign(dt),
                 'tip_at_3p60':below(orig),'freq_at_3p60':below(free),'band_at_3p60':below(final)})
        gaps.append((tag,*safe(orig,final)))
        for u,v in product(nominal,repeat=2):
            pair=[by[i,*nominal[c]]for i,c in enumerate((u,v))]
            d=extremes(pair)
            if tuple(pair)==tuple(chosen):need(d==same,'counterfactual label')
            rf,ru=retained(d,'elastic'),retained(d,'stroke')
            ch=release_gain(full,d)
            tests.append({**base,'forced':u+'/'+v,'observed':int((u,v)==pattern),**describe('restricted',d),
                     'kept_force':int(rf),'kept_travel':int(ru),
                     **values('force_release_pct',contrast(full['elastic'][1],d['elastic'][1],rf)),
                     **values('travel_release_pct',contrast(full['stroke'][1],d['stroke'][1],ru)),
                     **values('ratio_release_pct',ch),'channel_dir':sign(ch),'restricted_at_3p60':below(switch(d))})
    grouped=[]
    for key in sorted({t for t,*_ in gaps}|{'all'}):
        sub=[(a,b)for t,a,b in gaps if key=='all'or t==key]
        l=max(a for a,b in sub);r=min(b for a,b in sub)

        grouped.append(dict(pattern=key,count=len(sub),left_open=outer(l,1),right_open=outer(r,0),nonempty=int(l<r)))
    return records,tests,grouped
def module_tests():
    trials=0
    a,b=R('3.60'),R(18,5)
    need(a==b and below((a,a))=='undecided','point equality')
    trials+=1
    for n,x in enumerate([R(1,3),R(-1,7),R(0),R(-18,5),R(111,14),R(27,10**6)]):
        need(R(outer(x,0))<=x<=R(outer(x,1)),'directed rounding')
        trials+=1
    for i,u in enumerate(('force','travel','both','neither')):


        full={'elastic':('f',(R(12),R(12)),1),'stroke':('s',(R(4),R(4)),1)}
        sub={'elastic':full['elastic']if u in ('force','both')else('x',(R(6),R(6)),1),
             'stroke':full['stroke']if u in ('travel','both')else('y',(R(2),R(2)),1)}
        val=release_gain(full,sub)
        need(sign(val)==['down','up','same','same'][i],u,val)
        trials+=1
    for a,b,c in [(1,2,3),(3,4,7),(5,6,9)]:
        p=owner([0,1],{0:(R(a),R(b)),1:(R(c),R(c))})
        need(p[0]==1 and p[2]==c-b,'winner')
        trials+=1
    for fn in (lambda:owner([0,1],{0:(1,2),1:(2,3)}),lambda:index([{'q':1}]*2,['q']),
               lambda:interval({'a':'-2','b':'3'},'a','b')):
        try:fn()
        except ValueError:trials+=1
        else:raise ValueError('expected a rejection')
    return trials
def encode(product_rows):
    out=io.StringIO(newline='')
    keys=list(product_rows[0])
    table=csv.DictWriter(out,keys,lineterminator='\n')
    table.writeheader()
    for r in product_rows:
        need(list(r)==keys,'fields')
        table.writerow(r)
    return out.getvalue().encode('utf8')
def serialize(source,limit_cases=None):
    a,b,c=study(source/'demand',limit_cases)
    need(len(b)==4*len(a) and sum(int(r['observed'])for r in b)==len(a),'restriction population')
    if limit_cases is None:
        need(len(a)==49 and len(b)==196,'observed and imposed selections')
    return {file+'.csv':encode(rows0)for file,rows0 in
            [('path_channels',a),('assigned_pairs',b),('switch_windows',c)]}
def cli():
    import argparse
    ap=argparse.ArgumentParser(description='Derive switch ratios for nested restrictions from existing frequency enclosures.')
    ap.add_argument('mode',choices=['units','pilot','audit','compare','build','replay'])
    ap.add_argument('--work',type=Path)
    ap.add_argument('--source',type=Path,default=Path(__file__).resolve().parents[1])
    ns=ap.parse_args()
    print('Algebraic and rejection checks',module_tests(),flush=True)
    if ns.mode=='units':return
    root=ns.source.resolve()
    target=ns.work.resolve()if ns.work else root
    if ns.mode!='audit':
        need(ns.work and not target.is_relative_to(root)and not root.is_relative_to(target),'External work directory required')
    sub='switch_review'
    input_base=target if ns.mode in ('compare','build')else root
    items=serialize(input_base,2 if ns.mode=='pilot'else None)
    if ns.mode in ('build','replay','pilot'):
        folder=target/sub
        folder.mkdir(exist_ok=False,parents=True)
        for k,v in items.items():(folder/k).write_bytes(v)
    if ns.mode in ('compare','audit','replay'):
        for base in {root,target}:
            folder=base/sub
            need(set(p.name for p in folder.iterdir())==set(items),folder,'unexpected file')
            for k,v in items.items():need((folder/k).read_bytes()==v,k,'rebuild')
    print('Channel selections',ns.mode,{k:v.count(b'\n')-1 for k,v in items.items()})
if __name__=='__main__':cli()

