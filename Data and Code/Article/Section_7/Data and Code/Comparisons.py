from decimal import Decimal as D, getcontext
from collections import defaultdict, Counter
from pathlib import Path
import csv
getcontext().prec=60
def insist(ok,*what):
    if not ok:raise ValueError(str(what))
def read(src,tag,n=None):
    path=src/(tag+'.csv')
    if path.name in {'capacity.csv','envelopes.csv','by_channel.csv','response_grid.csv','restricted.csv'}:
        path=Path(__file__).resolve().parent.parent/'Figures/Figure_19/data'/path.name
    with path.open('r',encoding='utf-8-sig',newline='')as stream:
        results=list(csv.DictReader(stream))
    if n is not None:insist(len(results)==n,tag,len(results))
    return results
def unique(rows,fn):
    records={}
    for r in rows:
        key=fn(r)
        insist(key not in records,key)
        records[key]=r
    return records
def bounds(r,name):
    a,b=(D(r[name+'_'+suffix])for suffix in ('lo','hi'))
    insist(a.is_finite() and b.is_finite()and a<=b,name)
    return a,b
def maximum(intervals):
    l,h=zip(*intervals)
    return max(l),max(h)
def ratio(pair,other):
    insist(pair[0]>0 and other[0]>0,pair,other)
    return pair[0]/other[1],pair[1]/other[0]
def agree(x,y):
    insist(all(abs(a-b)<=D('8e-15')*max(abs(a),abs(b),D(1))for a,b in zip(x,y,strict=True)),x,y)
def side(x,y):
    return int(x[0]>y[1])-int(y[0]>x[1])
def peak_check(root):
    data=root/'demand'
    settings=unique(read(data,'primary/settings',882),lambda r:r['id'])
    groups=defaultdict(dict)
    design={}
    for id,r in settings.items():
        pair=r['case'],r['command']
        station=(int(r['receiver']),D(r['Omega']),int(r['sector']))
        actual=tuple(map(D,(r['n'],r['H'],r['tension_N'],r['k_kNm'],r['d_kNsm'])))
        insist(design.setdefault(pair,actual)==actual and station not in groups[pair],id)
        groups[pair][station]=id
    grid={(i,w,s)for i in [0,1]for w in map(D,['0.75','1','1.27'])for s in [1,2,3]}
    insist(len(set(design.values()))==len(groups)==49 and all(set(z)==grid for z in groups.values()),'physical setting count')
    fine=unique(read(data,'refined/fine_peaks',6174),lambda r:(r['id'],r['quantity']))
    el=defaultdict(list)
    for r in read(data,'tip/local_tiles',1597):
        if r['possible']=='1':
            insist(r['subdivided']=='0','parent in possible set')
            s=settings[r['id']]
            el[s['case'],s['command'],int(s['receiver'])].append(r)
    insist(sum(map(len,el.values()))==194 and len(el)==98,'tip intervals')
    given=unique(read(data,'primary/sampled',40),lambda r:r['id'])
    cap=unique(read(data,'evidence/capacity',118),lambda r:(r['case'],r['command'],r['basis']))
    mov=unique(read(data,'evidence/switch_interval',69),lambda r:(r['case'],r['command'],r['comparison']))
    out=[];shifts=Counter()
    for k,stations in sorted(groups.items()):
        obs={};governs={}
        for i in [0,1]:
            ids=[x for s,x in stations.items()if s[0]==i]
            witnesses=set(ids)&set(given)
            insist(len(witnesses)==int(settings[ids[0]]['paired']),k,'archive')
            for q,win in [('elastic',(i,D('1.27'),3)),('stroke',(i,D('.75'),1))]:
                v={x:(D(fine[x,q]['lower']),D(fine[x,q]['upper']))for x in ids}
                winner=stations[win]
                margin=v[winner][0]-max(v[x][1]for x in ids if x!=winner)
                insist(margin>0,k,i,q,'winner')
                governs[i,q]=margin
                obs['band',i,q]=maximum(v.values())
                cells=el[k+(i,)]
                obs['tip',i,q]=min(D(y[q+'_min'])for y in cells),max(D(y[q+'_max'])for y in cells)
                insist(side(obs['band',i,q],obs['tip',i,q])==1,k,i,q,'at optimum')
                if witnesses:obs['sample',i,q]=bounds(given[next(iter(witnesses))],q)
        limits={}
        for b in sorted({t[0]for t in obs}):
            f=[obs[b,i,'elastic']for i in (0,1)]
            u=[obs[b,i,'stroke']for i in (0,1)]
            wf,wu=maximum(f),maximum(u)
            expect=cap[k+(b,)]
            for v,name in [(wf,'force'),(wu,'travel'),(ratio(f[0],u[0]),'P_MNm'),(ratio(f[1],u[1]),'Q_MNm')]:
                agree(v,bounds(expect,name))
            limits[b]=ratio(wf,wu)
            agree(limits[b],bounds(expect,'switch_MNm'))
            insist((side(*f),side(*u))==(int(expect['force_direction']),int(expect['travel_direction'])),k,b)
            if b=='band':insist((side(*f),side(*u))==(1,-1),k,b)
        for b in ('tip','sample'):
            if b not in limits:continue
            a,c=limits[b],limits['band']
            shift=side(c,a)
            low=min(a[1],c[1]);high=max(a[0],c[0])
            check=mov[k+(b,)]
            insist(shift!=0 and shift==int(check['shift']) and high>low,k,b)
            agree((low,high,high-low),tuple(D(check[m])for m in ['lower_open','upper_open','safe_width']))

            x=(low+high)/2
            insist(side(a,(x,x))*side(c,(x,x))==-1,k)
            ratio36=(D('3.60'),)*2
            limits36=tuple({1:'force',-1:'travel',0:'undecided'}[side(v,ratio36)] for v in (a,c))
            if k==('n576_H8_T500','retain') and b=='tip':insist(limits36==('travel','force'),k)
            out.append([*k,b,*a,*c,shift,low,high,x,*limits36,min(governs[i,'elastic']for i in (0,1)),min(governs[i,'stroke']for i in (0,1))])
            shifts[b,shift]+=1
    insist(len(out)==69 and shifts['tip',1]==12 and shifts['tip',-1]==37,'limits')
    print('Independent limit contrasts',shifts)
    return out
def order_check(data):
    settings=unique(read(data,'demand/primary/settings',882),lambda x:x['id'])
    def stations(v):
        p,q=settings[v['P']],settings[v['Q']]
        insist(p['receiver']=='0' and q['receiver']=='1','path pair')
        name=('n','H','tension_N','k_kNm','d_kNsm','Omega','sector')
        x=tuple(D(p[k])for k in name)
        insist(x==tuple(D(q[k])for k in name),'setting equality')
        for k in name:
            if k in v:insist(D(v[k])==D(p[k]),k,v['P'])
        h=int(p['H'])
        allset=frozenset(range(-h,h+1))
        return x,allset
    def selected(v):
        x,z=stations(v)
        method=v['method'];i,j=int(v['n1']),int(v['n2'])
        u={'complete':z,'carrier':{0},'omit':z-{i},'one':{0,i},'two':{0,i,j}}[method]
        insist(0 in u and u<=z,'invalid selection')
        return x,tuple(sorted(u))
    def label(v):
        x,z=stations(v)
        s=v['selection']
        if s=='complete':u=z
        elif s=='carrier':u={0}
        elif s.startswith('add('):u={0}|set(map(int,s[4:-1].split(',')))
        elif s.startswith('drop('):u=z-{int(s[5:-1])}
        else:raise ValueError(s)
        insist(u<=z,'range')
        return x,tuple(sorted(u))
    base=unique(read(data,'spectral/comparison',5544),selected)
    alt=unique(read(data,'common_orders/paired',9936),selected)
    def signs(v):
        j=tuple(int(v[t])for t in ['fixed','free'])
        insist(all(abs(r)==1 for r in j),'unknown sign')
        return j
    def infer(v):
        for m in ('fixed','free'):
            fields=m+('_ppm'if m+'_ppm_lo'in v else '')
            insist(side(bounds(v,fields),(D(0),D(0)))==int(v[m]),m)
    for v in [*base.values(),*alt.values()]:infer(v)
    overlap=base.keys()&alt.keys()
    total=base.keys()|alt.keys()
    insist(len(total)==14376 and len(overlap)==1104,'physical reuse')
    for j in overlap:
        insist(signs(base[j])==signs(alt[j]),j)
        for m in ('fixed','free'):
            a,b=bounds(base[j],m+'_ppm'),bounds(alt[j],m)
            insist(side(a,b)==0,'repeated intervals',j,m)
    items=read(data,'carrier/classified',28752)
    mid=unique([r for r in items if r['area']=='mean'],label)
    whole=unique([r for r in items if r['area']=='hull'],label)
    refined=unique(read(data,'peak_position/between',3560),label)
    true_set=unique(read(data,'carrier_readings/branches',188),label)
    outer=unique(read(data,'carrier_readings/distance',188),label)
    insist(total==mid.keys()==whole.keys() and refined.keys()<=total,'sets')
    insist(len(outer.keys()&true_set.keys())==0,'distinct effects')
    recovered,changed=set(),set()
    def sign_marg(lo,hi,sign):
        a,b=D(lo),D(hi);insist(a<=b,'interval')
        return a if sign>0 else -b
    counts=Counter(); rows=[]
    for j in sorted(total):
        mode='shared' if j in overlap else ('base' if j in base else 'common')
        a,b=mid[j],whole[j]
        f,g=signs(base[j]if j in base else alt[j])
        for r in (a,b):
            insist(r['sample']==mode and signs(r)==(f,g),r['sample'])
        mm=sign_marg(a['low'],a['high'],f)
        un=sign_marg(a['rectangle_low'],a['rectangle_high'],f)<=0
        insist(mm>0 and un==bool(int(a['rectangle_open'])) and a['status']=='consistent','midpoint')
        freq=b
        if j in refined:
            freq=refined[j]
            insist(freq['old']==b['status'] and D(b['a'])<=D(freq['outer_a'])<=D(freq['outer_b'])<=D(b['b']),j,'refinement')
            margin=sign_marg(freq['lower'],freq['upper'],f)
        else:margin=sign_marg(b['low'],b['high'],f)
        insist(freq['status']=='consistent'and margin>0,j,'carrier span')
        clear=''
        if b['status']=='reversal':
            recovered.add(j)
            d=outer[j]
            clear=D(d['first'])-D(d['cap'])
            insist(clear>0 and a['channel']=='L3'and -2 in j[1]and f==g,'interval width')
            agree((clear,),(D(d['gap']),))
        else:insist(b['status']=='consistent','unclear')
        if f!=g:
            changed.add(j)
            t=true_set[j]
            insist((f,g,a['channel'],a['command'])==(-1,1,'U2','joint'),'upper wave')
            insist(D(t['common_high'])<0<D(t['free_low'])and D(t['Q_last'])<7<D(t['P_first']),'peak placement')
        counts[a['channel'],int(un)]+=1
        rows.append([a['P'],a['Q'],a['channel'],mode,a['selection'],' '.join(map(str,j[1])),int(un),mm,margin,f,g,int(j in recovered),int(j in changed),clear])
    insist(changed==true_set.keys() and recovered==outer.keys(),'effect identity')
    insist(counts['C2',1]==2328 and counts['L3',1]==421 and sum(c for (ch,u),c in counts.items()if u)==2749,'unresolved')
    print('Independent contrasts',len(total),len(overlap),len(recovered),len(changed),min(r[7] for r in rows),min(r[8]for r in rows))
    return rows


ROOT=Path(__file__).resolve().parent
DATA=ROOT/'Inputs'
OUT=ROOT/'Rendered'/'Tables'

def save(name,header,rows):
    OUT.mkdir(exist_ok=True,parents=True)
    path=OUT/(name+'.csv')
    with path.open('w',encoding='utf-8-sig',newline='')as f:
        wr=csv.writer(f)
        wr.writerow(header.split() if isinstance(header,str) else header)
        wr.writerows(rows)
    return path

def main():
    save('Limit_shifts','case command basis initial_lo initial_hi band_lo band_hi direction lower_open upper_open midpoint initial_at_3p60 band_at_3p60 min_force_gap min_travel_gap',peak_check(DATA))
    save('Order_pairs','P Q channel sample selection retained_orders unresolved_apart midpoint_margin_ppm span_margin_ppm midpoint_sign separate_sign opposite_outside_span reversal separation_rad_per_s', order_check(DATA))

if __name__=='__main__':
    main()
