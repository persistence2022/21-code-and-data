import pandas as pd
import numpy as np
import witness
def summarize(root,ch,save):
    read=witness.bc.read
    g=['MW','kind','ratio']
    def data(key):return pd.concat([read(f)for f in sorted((root/'results'/'witness').glob('*_'+key+'.csv'))],ignore_index=True)
    a=data('actions');b=data('bands')
    assert len(a)==203 and not a.duplicated(g+['uid']).any()
    assert not a.duplicated(g+['k_kNm','d_kNsm']).any()
    assert not b.duplicated(g+['uid','gravity','Omega','mode']).any()
    assert len(b)==9*(len(a)+(a.excluded==0).sum())
    rot=read(root/'results'/'rotors.csv').set_index('MW')
    h=b.join(rot[['band_low','band_high']],on='MW')
    ch('witness_intervals',np.c_[h.left/h.band_low-1,h.right/h.band_high-1],1e-12)
    ch('witness_no_gravity_resolution',a.off_hi/a.off_lo-1,4.01e-6)
    ch('witness_peak_against_grid',np.maximum(0,a.fine_grid/a.off_hi-1),1e-8)
    p=read(root/'tables'/'screen_candidates.csv')
    p=p[p.expansion==9].sort_values(g+['model']).drop_duplicates(g+['key_id'])
    keep=g+['model','key_id','k_kNm','d_kNsm','picked','out','gain_lower','gain_upper','lo','hi','exact']
    v=a.merge(p[keep],on=g+['model','k_kNm','d_kNsm'],validate='one_to_one')
    assert len(v)==203 and (v.uid==v.key_id).all()and (v.chosen==v.picked).all()
    assert (v.excluded==((v.lower>v.incumbent_upper*(1+1e-8))&(v.chosen==0))).all()
    ch('witness_single_point',np.maximum(0,v.lower/v.gain_upper-1),1e-8)
    kept=v[v.excluded==0];gone=v[v.excluded==1]
    ch('witness_replayed',np.c_[kept.kept_lower/kept.gain_lower-1,kept.kept_upper/kept.gain_upper-1],1e-8)
    assert (gone.lower>gone.incumbent_upper).all()
    assert (v.loc[v.chosen==1,'incumbent_upper']==v.loc[v.chosen==1,'kept_upper']).all()
    assert (v.groupby(g).incumbent_upper.nunique()==1).all()
    v['mesh_pct']=100*(v.fine_grid/v.exact-1)
    v['continuous_lo_pct']=100*(v.off_lo/v.fine_grid-1)
    v['continuous_hi_pct']=100*(v.off_hi/v.fine_grid-1)
    v['gravity_lo_pct']=100*(v.gain_lower/v.off_hi-1)
    v['gravity_hi_pct']=100*(v.gain_upper/v.off_lo-1)
    save(v.sort_values(g+['uid']),'target_candidates')
    def compare(t,q,l,h):
        orig_l=t[l].min();orig_h=t[h].min()
        a=t[t[q]==0];b=t[t[q]==1]
        loss_l=max(0.,100*(a[l].min()/orig_h-1));loss_h=max(0.,100*(a[h].min()/orig_l-1))
        if not len(b)or a[h].min()<b[l].min() or (l==h and a[h].min()==orig_h):return [1,0.,0.]
        return [-1 if a[l].min()>b[h].min()else 0,loss_l,loss_h]
    rr=[]
    for idx,x in v.groupby(g):
        f=root/'results'/'compatibility'/(witness.ct.tag(*idx)+'_cover.csv')
        all_runs=read(f)
        costs=all_runs.groupby(['k_kNm','d_kNsm']).trials.sum().rename('original')
        x=x.join(costs,on=['k_kNm','d_kNsm'])
        assert np.isfinite(x.original).all()
        j=x[x.excluded==0];assert (j.calls==j.original).all()
        run=x.calls.sum()+len(x)
        assert x.chosen.sum()==1
        row=[*idx,len(x),x.out.sum(),x.excluded.sum(),len(j),x.original.sum(),run,100*(1-run/x.original.sum())]
        for l,h in [('exact','exact'),('fine_grid','fine_grid'),('off_lo','off_hi'),('gain_lower','gain_upper')]:
            row+=compare(x,'out',l,h)
        target=compare(x,'excluded','gain_lower','gain_upper')


        assert target[0]!=-1
        row+=target
        rr.append(row)
    labels=g+'unique proxy_removed removed retained all_evals screened_evals reduction_pct'.split()
    for step in ['proxy','fine','off','on','guard']:
        labels.extend([step+'_'+q for q in ['keep','loss_lo','loss_hi']])
    x=pd.DataFrame(rr,columns=labels)
    assert (x.proxy_keep==1).all()
    save(x,'target_screen')

