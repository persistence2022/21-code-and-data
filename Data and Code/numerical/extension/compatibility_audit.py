import numpy as np
import pandas as pd
import compatibility as ct
import precision
def summarize(root,ch,save):
    read=ct.bc.read
    p=read(root/'logs'/'compatibility'/'pilot'/'consistency.csv')
    assert len(p)==36
    ch('port_nodal_ca',p.difference,5e-5)
    ch('port_direct_residuals',p[['solve','symmetry']],1e-10)
    ch('port_moments_pilot',p.iloc[:,11:-1],1e-5)
    g=['MW','kind','ratio']
    rot=read(root/'results'/'rotors.csv').set_index('MW')
    def readset(dir,name):
        return pd.concat([read(f)for f in sorted((root/'results'/dir).glob('*_'+name+'.csv'))],ignore_index=True)
    fetch=lambda n:readset('compatibility',n)
    d=fetch('decisions');a=fetch('checks');s=fetch('starts')
    assert len(d)==216 and len(a)==648 and len(s)==1512 and s.success.min()==1
    assert not s.duplicated(g+['model','start']).any()
    assert not a.duplicated(g+['model','Omega']).any()
    assert set(map(tuple,d[g].drop_duplicates().to_numpy()))==set(ct.cases())
    ch('port_moments_all',a.loc[:,'eigenvalue_error':'local_slope_error'],1e-5)
    assert (a['rank']==np.where(a.kind==0,2,3)).all()
    ident=a[a.kind==0]
    assert ident.compatibility.notna().all() and a.compatibility.isna().sum()==len(a)-len(ident)
    ch('port_identity',ident[~ident.model.isin([2,3])].compatibility,1e-8)
    assert (ident[ident.model.isin([2,3])].compatibility>1e-8).all()
    l=g+['model'];w=s.groupby(l).agg(count=('calls','size'),effort=('calls','sum'),cost=('predict','min'))
    w=d.join(w,on=l,validate='one_to_one')
    assert (w['count']==7).all() and (w.effort==w.calls).all()
    ch('port_best_retrieval',w.cost/w.predict-1,1e-12)
    t=d.merge(s,on=l+['start'],validate='one_to_one').join(rot[['k_scale','d_scale']],on='MW')
    ch('port_units',np.c_[t.knorm*t.k_scale-t.k_kNm,t.dnorm*t.d_scale-t.d_kNsm],1e-9)
    y=a.groupby(l).agg(identity=('compatibility','max'),max_error=('scaled_error','max'),rank=('rank','max')).reset_index()
    save(y,'port_matrix_checks')
    group=g+['ref']
    def audit(name,tol):
        k=readset(name,'cover').join(rot[['band_low','band_high']],on='MW')
        assert k.gap.max()==0 and k.gap.min()==0
        assert not k.duplicated(group+['mode','Omega']).any()
        ch(name+'_complete_band',np.c_[k.left/k.band_low-1,k.right/k.band_high-1],1e-12)
        s=k.groupby(group).agg(n=('ref','size'),nmode=('mode','nunique'),nspeed=('Omega','nunique'),lo=('lower','max'),hi=('upper','max'))
        assert (s.n==9).all() and (s.nmode==3).all()and (s.nspeed==3).all()
        assert (s.hi>=s.lo).all() and k.trials.sum()>0
        ch(name+'_frequency',s.hi/s.lo-1,tol)
        r=readset(name,'points')
        assert (r.lower<=r.complete+1e-8).all()and (r.upper>=r.complete-1e-8).all()
        ch(name+'_anchors',r[['residual','symmetry']],1e-10)
        bx=readset(name,'boxes').groupby(g).tail(1)
        assert (bx.covered==1).all() and (bx.upper>=bx.lower).all()
        ch(name+'_area',bx.area/260000-1,1e-10)
        ch(name+'_optimum_width',bx.upper/bx.lower-1,4.91e-4 if name=='compatibility'else 1.601e-5)
        return bx[g+['lower','upper']],s
    base,k=audit('compatibility',4.01e-6)
    test=d.join(k,on=group)
    assert np.isfinite(test[['lo','hi','gain_lower','gain_upper']]).all().all()
    ch('port_frequency_match',np.c_[test.lo/test.gain_lower-1,test.hi/test.gain_upper-1],1e-12)
    test=d.merge(base,on=g,validate='many_to_one')
    ch('port_initial_optimum',np.c_[test.lower/test.best_lower-1,test.upper/test.best_upper-1],1e-12)
    cut,_=audit('precision',5.01e-7)
    triggered=d[(d.loss_low<=.1)&(d.loss_high>.1)]
    assert set(map(tuple,triggered[g].to_numpy()))==set(map(tuple,cut[g].to_numpy()))
    q=d.merge(cut,on=g,how='left',validate='many_to_one')
    q['refined']=q.lower.notna().astype(int)
    q['opt_lower']=np.fmax(q.lower,q.best_lower);q['opt_upper']=np.fmin(q.upper,q.best_upper)
    assert (q.opt_lower<=q.opt_upper).all() and (q.gain_upper>=q.opt_lower).all()
    q['lower_pct']=np.maximum(0,100*(q.gain_lower/q.opt_upper-1))
    q['upper_pct']=100*(q.gain_upper/q.opt_lower-1)
    assert (q.lower_pct<=q.upper_pct).all()
    q['status']=np.select([q.upper_pct<=.1,q.lower_pct>.1],['within','above'],'unresolved')
    q['method']=q.model.map(dict(enumerate(ct.labels,1)))
    q=q.drop(columns=['lower','upper']).sort_values(l)
    save(q,'port_results')
    save(q[(q.loss_low<=.1)&(q.loss_high>.1)],'port_thresholds')
    z=q.assign(ok=q.status=='within',failed=q.status=='above',unknown=q.status=='unresolved')
    out=z.groupby(['model','method']).agg(tasks=('model','size'),within=('ok','sum'),above=('failed','sum'),unresolved=('unknown','sum'),max_lower=('lower_pct','max'),max_upper=('upper_pct','max'),calls=('calls','sum'),min_calls=('calls','min'),max_calls=('calls','max'))
    assert (out.tasks==18).all()
    save(out.reset_index(),'port_summary')
    rows=[]

    for idx,v in q.groupby(g):
        v=v.set_index('model')
        for i,j in [(2,1),(3,2),(12,3),(12,4),(5,12),(5,4),(6,4),(7,5),(7,6),(8,7),(9,7),(10,7),(9,10),(11,7),(11,9)]:
            x,y=v.loc[i],v.loc[j]
            lo=100*(1-x.gain_upper/y.gain_lower)
            hi=100*(1-x.gain_lower/y.gain_upper)
            if x.ref==y.ref:
                assert x.k_kNm==y.k_kNm and x.d_kNsm==y.d_kNsm
                lo=hi=0.;m='same'
            elif lo>0:m='improved'
            elif hi<0:m='worse'
            else:m='unresolved'
            rows.append([*idx,i,j,lo,hi,m])
    a=pd.DataFrame(rows,columns=g+['new','baseline','saving_min_pct','saving_max_pct','comparison'])
    save(a,'port_pairs')
    v=a.groupby(['new','baseline']).comparison.value_counts().unstack(fill_value=0)
    save(v.reset_index(),'port_pair_counts')

