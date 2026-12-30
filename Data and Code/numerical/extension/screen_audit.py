import numpy as np
import pandas as pd
import screen as se
def summarize(root,ch,save):
    read=se.bc.read
    def data(key):
        return pd.concat([read(f)for f in sorted((root/'results'/'screen').glob('*_'+key+'.csv'))],ignore_index=True)
    g=['MW','kind','ratio']
    b=data('bounds');a=data('identities')
    p=data('samples')
    assert len(a)==18*12*9 and len(b)==2*len(a)and len(p)==2*2*3*401
    assert not b.duplicated(g+['model','Omega','sector','expansion']).any()
    assert (b.n==401).all()and (a.n==401).all()
    assert (b.lo<=b.hi).all()
    ch('response_factorization',a.algebra,1.e-8)
    ch('response_check_against_condensation',a.independent,1.e-8)
    ch('independent_second_eigenvalue',a.relative_eigen,1.e-8)
    ch('resolvent_bound_escape',b.violation,1.e-8)
    ch('resolvent_peak_escape',np.maximum(0,np.maximum(b.lo/b.exact-1,1-b.hi/b.exact)),1.e-8)
    save(p,'compatibility_curves')
    q=a.query('kind==0').groupby(['MW','ratio','model','sector']).agg(nodes=('n','sum'),full_down=('full_decrease','sum'),full_up=('full_increase','sum'),static_down=('static_decrease','sum'),static_up=('static_increase','sum'),flip=('direction_flip','sum')).reset_index()
    save(q,'response_signs')
    c=pd.read_csv(root/'tables'/'port_results.csv',dtype=str)
    keys=g+['model','gain_lower','gain_upper','k_kNm','d_kNsm']
    c=c[keys].astype(float)
    peak=b.groupby(g+['expansion','model']).agg(lo=('lo','max'),hi=('hi','max'),exact=('exact','max'),rho=('rho','max'),fails=('failures','sum'),nodes=('n','sum')).reset_index()
    peak=peak.merge(c,on=g+['model'],validate='many_to_one')
    records=[];results=[];order=[]
    for idx,s in peak.groupby(g+['expansion']):
        x=s.sort_values('model').copy()
        nl=len(x);assert nl==12
        ub=x.hi.min();lb=x.lo.min();true=x.exact.min()
        pick=x.hi.idxmin()
        x['out']=(x.lo>ub*(1+1.e-8)).astype(int)
        x['picked']=(x.index==pick).astype(int)
        x['width_pct']=100*(x.hi/x.lo-1)
        x['regret_pct']=100*(x.exact/true-1)
        x['key_id']=pd.factorize(pd.MultiIndex.from_frame(x[['k_kNm','d_kNsm']]))[0]+1
        keep=x[x.out==0];drop=x[x.out==1]
        assert keep.exact.min()==true and lb<=true+1e-10 and true<=ub+1.e-10
        clamp=1 if len(drop)==0 or keep.gain_upper.min()<drop.gain_lower.min()else -1 if keep.gain_lower.min()>drop.gain_upper.min()else 0
        pen=max(0.,100*(keep.gain_lower.min()/x.gain_upper.min()-1))
        cap=0. if clamp==1 else max(0.,100*(keep.gain_upper.min()/x.gain_lower.min()-1))
        assert pen<=cap+1.e-12
        records.append([*idx,nl,len(drop),x.key_id.max(),drop.key_id.nunique(),int(x.loc[pick,'model']),lb,ub,true,100*(ub/lb-1),
            x.loc[pick,'regret_pct'],x.rho.max(),x.fails.sum(),clamp,pen,cap])
        results.append(x)
        v=x.set_index('model')
        for i,j in [(2,1),(12,3)]:
            u,z=v.loc[i],v.loc[j]
            sign=1 if u.hi<z.lo*(1-1.e-8)else -1 if z.hi<u.lo*(1-1.e-8)else 0
            direct=np.sign(z.exact-u.exact)
            assert not sign or sign==direct
            gravity=1 if u.gain_upper<z.gain_lower else -1 if z.gain_upper<u.gain_lower else 0
            order.append([*idx,i,j,sign,direct,gravity,100*(1-u.hi/z.lo),100*(1-u.lo/z.hi),100*(1-u.exact/z.exact)])
    save(pd.concat(results,ignore_index=True),'screen_candidates')
    fields=g+'expansion n eliminated unique eliminated_unique pick lower upper best max_regret_pct actual_regret_pct rho fail gravity_keep gravity_loss_lo gravity_loss_hi'.split()
    save(pd.DataFrame(records,columns=fields),'screen_tasks')
    save(pd.DataFrame(order,columns=g+'expansion new baseline sign actual gravity min_pct max_pct actual_pct'.split()),'screen_pairs')

