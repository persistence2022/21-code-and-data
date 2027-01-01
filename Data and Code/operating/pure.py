from port_basis import *
import collections
def recalc():
    ids=load(C/'demand/primary/settings.csv')
    data=load(C/'allowance/limits.csv')
    recovery=load(C/'allowance/recovery.csv')
    af=load(C/'demand/primary/channels.csv')
    peaks={(a['id'],a['quantity']):a for a in af}
    unique=[]
    for v in data:
        if v['search']!='freq':continue
        key=v['case'],v['command']
        rows=[r for r in ids if (r['case'],r['command'])==key]
        assert len(rows)==18 and len({(t['k_kNm'],t['d_kNsm'])for t in rows})==1
        setting=rows[0]
        tp=next(r for r in recovery if (r['case'],r['command'])==key)
        item={k:setting[k]for k in ('case','n','H','tension_N','command','k_kNm','d_kNsm')}
        item.update({k:v[k]for k in ['tip_channels','limiting','band_limiting','excess_pct_lo','excess_pct_hi','verdict']})
        item.update({k:tp[k]for k in ('force_recovered','travel_recovered')})
        def label(r):return 'CLU'[int(r['sector'])-1]+str((.75,1.,1.27).index(float(r['Omega']))+1)
        def lead(rows,q):
            low=lambda r:float(peaks[r['id'],q]['lower'])
            up=lambda r:float(peaks[r['id'],q]['upper'])
            h=max(rows,key=low)
            assert low(h)>max(up(r)for r in rows if r['id']!=h['id'])
            return h,low(h),up(h)
        winners=[]
        for i,r in enumerate(v['tip_channels'].split('/')):
            rc=[x for x in rows if int(x['receiver'])==i]
            candidates=[x for x in rc if label(x)==r];assert len(candidates)==1
            winners+=candidates
        bounds=[]
        for portion,S in zip(['band','restricted'],[rows,winners]):
            f,fl,fu=lead(S,'elastic');u,ul,uu=lead(S,'stroke')
            bound_lo=min(3.60/fu,1/uu);bound_hi=min(3.60/fl,1/ul)
            bounds.append((bound_lo,bound_hi))
            for name,y,l,h in [('force',f,fl,fu),('travel',u,ul,uu)]:
                item[portion+'_'+name+'_pathsector']='PQ'[int(y['receiver'])]+'.'+label(y)
                item[portion+'_'+name+'_lo']=l
                item[portion+'_'+name+'_hi']=h
        lo,hi=bounds[0];l,h=bounds[1]
        item.update(recomputed_low_pct=100*(l/hi-1),recomputed_high_pct=100*(h/lo-1))
        if v['verdict']=='higher':
            assert l>hi and item['recomputed_high_pct']>=float(v['excess_pct_lo'])-1e-10 and item['recomputed_low_pct']<=float(v['excess_pct_hi'])+1e-10
        else:assert lo==l and hi==h
        unique.append(item)
    save('pure_limits.csv',unique)
    assert len(unique)==49
    print(collections.Counter((v['tip_channels'],v['verdict'])for v in unique))
    print('by owner',collections.Counter((v['command'],v['tension_N'][:6])for v in unique if v['verdict']=='higher'))
    print('distinct physical commands including preload',len({(r['tension_N'],r['k_kNm'],r['d_kNsm'])for r in unique}), 'fail',len({(r['tension_N'],r['k_kNm'],r['d_kNsm'])for r in unique if r['verdict']=='higher'}))
    return unique
