from pathlib import Path
import sys,itertools
import numpy as np
from pairs import CFG,ROOT,table,save,values
sys.path.insert(0,str(ROOT/'distinction'))
import station as st
H=[15,30,45,60]
def geometry(home):
    export=[]
    for h in H:
        f=home/'exact_control'/'length'/str(h)
        paths=table(f,'static')
        g=table(f,'geometry')
        pos=[]
        for j in (0,1):
            e=np.array([[float(a[k])for a in g if int(a['profile'])==j]for k in ('x_m','e_m')])
            L=np.hypot(*np.diff(e)).sum()
            assert np.max(abs(np.array([e[1,0],e[1,-1],L])-[float(paths[j][k])for k in ('root_m','tip_m','path_m')]))<1.e-11
            pos.append([e[1,0],e[1,-1],L])
        r=np.array(pos)*1000.
        for i,k in enumerate(['root','tip','length']):
            a,b=sorted(r[:,i])
            half=(b-a)/2.
            assert half>0. and abs((a+half)-(b-half))<1.e-9 and a+.99*half<b-.99*half
            export.append(dict(tip_m=h/100.,quantity=k,guided_mm=r[0,i],straight_mm=r[1,i],
                                strict_half_mm=half,contact_mm=(a+b)/2.))
    return export
def decisions(home):
    thresholds=[];pools={'all':[0,1,2,3]}
    for model in ('integral','length'):
        pools[model]=[]
        for j,h in enumerate(H):
            path='exact_control/'+model+'/'+str(h)
            if h==60 and model=='length':path='length_effect/tight_length/60'
            r=table(home/path,'optimum')[-1]
            assert int(r['owner'])==2
            low,high=[100*(float(r[k])-1.)for k in ('lower','upper')]
            assert low<=high
            t=CFG['level_pct']
            assert low>t or high<=t
            if low>t:pools[model].append(j)
            thresholds.append(dict(model=model,case=h,path=path,lower_pct=low,upper_pct=high,
                                   threshold_pct=t,distinguish=int(low>t)))
    return thresholds,pools
def design(s,curves,groups,grid,eps,tag,pool):
    active=[curves[i]for i in pool]
    obj=st.solve(active,eps,grid);x=obj['position_m']
    m=st.normalized(curves,x,eps)
    exact=np.array([[st.curve_exact(s,r,x)for r in g.paths]for g in groups])
    score=exact.max(axis=1)/(1.+eps)-exact.min(axis=1)/(1.-eps)
    tar=min(m[pool])
    assert abs(tar-obj['min_gap_nmN'])<1.e-7 and obj['crosscheck_nmN']<CFG['nm_tolerance']
    return dict(goal=tag,required=' '.join(str(H[i])for i in pool),
        **obj,integral_half_nmN=.5*min(score[pool]),**{'gap_'+str(h)+'_nmN':m[j]for j,h in enumerate(H)})
def run(home,dest,mode):
    if mode=='tests':
        st.unit_tests()
        a=[-1,0.,.1,.2];b=[0,.1,.2,.3]
        assert sum(1 for v in a if v>.1)==1 and sum(1 for v in b if v>.1)==2
        return
    q=geometry(home)
    threshold,pools=decisions(home)
    save(dest,'direct',q)
    save(dest,'groups',threshold)
    s,groups,curves=st.assemble(home,'refined','integral')
    grid=np.linspace(0.,s.L,CFG['grid_points'])
    points=[0.,.05]if mode=='smoke' else [k/1000. for k in range(51)]
    known=[r for r in table(home/'displacement'/'formal','designs')if r['stage']=='refined'and r['match']=='integral']
    out=[]
    for eps in points:
        for tag,pool in pools.items():
            r=design(s,curves,groups,grid,eps,tag,pool)
            out.append(r)
            if tag=='all':
                ref=next(t for t in known if abs(float(t['eps_pct'])-eps*100)<1.e-9)
                assert max(abs(float(ref[k])-r[k])for k in ('position_m','half_gap_nmN'))<1.e-8
        assert out[-2]['half_gap_nmN']+1.e-8>=out[-1]['half_gap_nmN']>=out[-3]['half_gap_nmN']-1.e-8
    for key in pools:
        series=[r['half_gap_nmN']for r in out if r['goal']==key]
        assert max(np.diff(series))<=1.e-8
    save(dest,'designs',out)
    print('Policy',len(q),'direct readings',len(out),'station optimizations')
    print('Max discrepancy between root and grid searches (nm/N)',max(r['crosscheck_nmN']for r in out))
    print('Max absolute change of half gap at selected point with direct integration (nm/N)',
          max(abs(r['integral_half_nmN']-r['half_gap_nmN'])for r in out))
    for r in out[:3]+out[-3:]:
        print(r['goal'],r['eps_pct'],r['position_m'],r['half_gap_nmN'],r['integral_half_nmN'])
if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])

