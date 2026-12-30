import csv, math, itertools
from collections import defaultdict,Counter
from fractions import Fraction as F
from Comparisons import DATA,ROOT,save,read,insist,unique
channel=lambda r: 'CLU'[int(r['sector'])-1]+str(('0.75','1.0','1.27').index(r['Omega'])+1)
def interval(r,stem):
    a,b=(F(r[stem+'_'+s])for s in ('lo','hi'))
    insist(a<=b,stem)
    return a,b
def divide(a,b):
    insist(0<a[0]<=a[1]and 0<b[0]<=b[1],'positive values')
    return a[0]/b[1],a[1]/b[0]
def maxpair(X):
    return tuple(map(max,zip(*X)))
def percent(a):
    return tuple((x-1)*100 for x in a)
def todecimal(q,upper,n=18):
    scale=10**n
    i=(math.ceil if upper else math.floor)(q*scale)
    a,b=divmod(abs(i),scale)
    return ('-' if i<0 else '')+str(a)+'.'+str(b).zfill(n)
def outward(pair):
    return [todecimal(v,j)for j,v in enumerate(pair)]
def inside(r,name,values,digits=18):
    a,b=interval(r,name)
    insist(0<=values[0]-a<F(1,10**digits)and 0<=b-values[1]<F(1,10**digits),name,values,a,b)
def limit(force,travel,r):
    insist(r>0,'positive allowance ratio')
    return tuple(min(r/force[t],1/travel[t]) for t in (1,0))
def active(force,travel,r):
    a,b=divide(force,travel)
    return 'force'if r<a else 'travel'if r>b else 'both'if r==a==b else 'unresolved'
def reversible(kept,full,r):
    l,h=divide(*full)
    if all(kept):return 'same'
    if not any(kept):return 'higher'
    if kept[0]:return 'same'if r<=l else 'higher'if r>h else 'unresolved'
    return 'same'if r>=h else 'higher'if r<l else 'unresolved'
def checks():
    for a,b in itertools.product((2,3),(3,5)):
        full=((F(a),)*2,(F(b),)*2)
        for kept in itertools.product((False,True),repeat=2):
            partial=tuple((v[0]/(1 if flag else 2),)*2 for v,flag in zip(full,kept))
            for r in [F(a,2*b),F(a,b),F(2*a,b)]:
                x=limit(*full,r)[0]
                y=limit(*partial,r)[0]
                insist(y>=x and (y==x)==(reversible(kept,full,r)=='same'),'boundary test')
    a,b=(F(2),F(3)),(F(1),F(1))
    insist(reversible((1,0),(a,b),F('2.5'))=='unresolved','unresolved interval')
def evaluate():
    checks()
    data=read(DATA,'demand/primary/settings',882)
    settings=unique(data,lambda x:x['id'])
    peaks=unique(read(DATA,'demand/refined/fine_peaks',6174),lambda r:(r['id'],r['quantity']))
    def get(key,q):
        t=peaks[key,q]
        return F(t['lower']),F(t['upper'])
    sets=defaultdict(dict)
    for x in data:
        k=x['case'],x['command']
        sets[k][int(x['receiver']),channel(x)]=x['id']
    grids=unique(read(DATA,'switch_review/path_channels',49),lambda x:(x['case'],x['command']))
    allpairs=unique(read(DATA,'switch_review/assigned_pairs',196),lambda x:(x['case'],x['command'],x['forced']))
    controls=unique(read(DATA,'allowance/limits',147),lambda x:(x['case'],x['command'],x['search']))
    probes=unique(read(DATA,'allowance/probes',294),lambda x:(x['case'],x['command'],x['ratio_MNm']))
    boundary=unique(read(DATA,'allowance/common_interval',2),lambda v:v['edge'])
    reference=unique(read(DATA,'allowance/recovery',49),lambda v:(v['case'],v['command']))
    ratings=sorted(set(p[2]for p in probes),key=F)
    edges={'lower':[],'upper':[]}
    locs=defaultdict(list)
    for v in read(DATA,'demand/tip/local_tiles',1597):
        if int(v['possible']):locs[v['id']].append(v)
    outputs=[];gridtests=[];pairs=[];book=[]
    for k,chan in sorted(sets.items()):
        r=grids[k]
        channels=[{s:j for (p,s),j in chan.items()if p==i}for i in (0,1)]
        def win(q,c):
            def lower(i):
                return max([get(i,q)[0]]+[F(v['tip_lo'])for v in locs.get(i,[])])if q=='tip'else get(i,q)[0]
            best=max(c.values(),key=lower)
            gap=(lower(best)/max(get(x,q)[1]for x in c.values()if x!=best)-1)*10**6
            insist(gap>0,'peak tie or ambiguity')
            return best,gap
        tip=[win('tip',m)for m in channels]
        ids=[v[0]for v in tip]
        pat='/'.join(channel(settings[x])for x in ids)
        insist(min(v[1]for v in tip)>F('0.2009') and pat==r['pattern'] and ids==[r['P'],r['Q']],'selected channels',k,pat,ids,r['P'],r['Q'],r['pattern'],float(min(v[1]for v in tip)))
        def certified(q):
            return maxpair([get(x,q) for x in chan.values()])
        def local(q):
            return maxpair([(min(F(v[q+'_min'])for v in locs[x]),max(F(v[q+'_max'])for v in locs[x]))for x in ids])
        outputs_q=('elastic','stroke')
        full=tuple(certified(q)for q in outputs_q)
        at_tip=tuple(local(q)for q in outputs_q)
        for i,c in enumerate(channels):
            for q,expected in [('elastic','U3'),('stroke','C1')]:
                best,g=win(q,c)
                insist(c[expected]==best,'governing load')
                book.append([*k,'PQ'[i],q,expected,todecimal(g,False),*outward(get(best,q))])
        for route in ['C1/C1','U3/C1','C1/U3','U3/U3']:
            sel=[channels[i][t]for i,t in enumerate(route.split('/'))]
            partial=tuple(maxpair([get(x,q)for x in sel])for q in outputs_q)
            comp=allpairs[(*k,route)]
            got=tuple(int(a==b)for a,b in zip(partial,full))
            insist(got==(int(comp['kept_force']),int(comp['kept_travel'])),'paired peak retention')
            insist(got==(int(sel[0]==channels[0]['U3']),int(sel[1]==channels[1]['C1'])),'path and channel')
            for i,name in enumerate(('force','travel')):
                insist(partial[i]==interval(comp,'restricted_'+name),'reconstructed maximum')
            pairs.append([*k,route,*got,*outward(divide(*partial)),*(outward(percent(divide(full[0],partial[0])))if not got[0]else (0,0)),*(outward(percent(divide(full[1],partial[1])))if not got[1]else (0,0))])
            if route==pat:
                keep=got
                restored=partial
        data={'tip':at_tip,'freq':restored,'band':full}
        for label,X in data.items():
            for i,name in enumerate(('force','travel')):
                insist(X[i]==interval(r,label+'_'+name),k,name)
            inside(r,label+'_ratio',divide(*X),20)
        ref=reference[k]
        insist(keep==(int(ref['force_recovered']),int(ref['travel_recovered'])),'shared maximizer')
        if keep==(0,1):edges['lower'].append((divide(*full),k))
        elif keep==(1,0):edges['upper'].append((divide(*full),k))
        else:insist(keep==(1,1),'one retained demand')
        for name in ('tip','freq','band'):
            X=data[name]
            saved=controls[(*k,name)]
            for text in (ratings if name=='freq'else ['3.60']):
                ratio=F(text)
                whose=active(*X,ratio)
                base=active(*full,ratio)
                same=reversible(keep if name=='freq'else (0,0)if name=='tip'else(1,1),full,ratio)
                v=limit(*X,ratio)
                f=limit(*full,ratio)
                error=(F(0),F(0))if same=='same'else percent(divide(v,f))
                insist((same=='same' and v==f)or(same=='higher'and error[0]>0),'strict classification',k,text)
                if name=='freq':
                    z=probes[(*k,text)]
                    insist(z['outcome']==same,'probe')
                    for j,d in [('band_input',f),('freq_input',v),('excess_pct',error)]:inside(z,j,d)
                if text=='3.60':
                    insist((whose,base,same)==(saved['limiting'],saved['band_limiting'],saved['verdict']),'label')
                    inside(saved,'input_per_travel_N_per_um',v)
                    inside(saved,'excess_pct',error)
                outputs.append([*k,pat,name,text,whose,base,int(whose==base),same,*outward(f),*outward(v),*outward(error)])
        gridtests.append([*k,pat,*keep,*outward(divide(*at_tip)),*outward(divide(*restored)),*outward(divide(*full))])
    interior=[]
    for label in ('lower','upper'):
        fun=max if label=='lower'else min
        b=tuple(fun(z[0][i]for z in edges[label])for i in (0,1))
        row=boundary[label]
        inside(row,'ratio_MNm',b)
        k=(row['case'],row['command'])
        insist(any(t==b and g==k for t,g in edges[label]),'active endpoint')
        interior.append([label,len(edges[label]),*k,*outward(b)])
    insist(F(interior[0][-1])<F('3.9323')<F('3.9473')<F(interior[1][-2]),'inner interval')
    save('Common_interval','side cases case command low_MNm high_MNm',interior)
    save('Controlling_channels','case command path demand channel lead_ppm_lower gain_low gain_high',book)
    save('Channel_pairs','case command channel_pair force_kept travel_kept switch_low switch_high force_gain_low_pct force_gain_high_pct travel_gain_low_pct travel_gain_high_pct',pairs)
    save('Searches','case command tip_channels force_kept travel_kept tip_low tip_high selected_low selected_high band_low band_high',gridtests)
    save('Admissible_inputs','case command tip_channels search allowance_MNm selected_limit band_limit label_agrees input_verdict band_input_low band_input_high input_low input_high excess_pct_low excess_pct_high',outputs)
    sel=[v for v in outputs if v[3]=='freq'and v[4]=='3.60']
    bins=Counter((v[7],v[8])for v in sel)
    insist(bins=={(1,'same'):37,(0,'higher'):9,(1,'higher'):3},'3.60 MN/m')
    print('Patterns',Counter(v[2]for v in gridtests),'input agreement',bins)
if __name__=='__main__':evaluate()
