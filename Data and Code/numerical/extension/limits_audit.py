import numpy as np
import pandas as pd
import limits
def summarize(root,ch,save):
    p=limits.read(root/'logs'/'limits'/'pilot'/'controls.csv')
    ch('cap_nodal',p.nodal_error,5e-5)
    ch('cap_point_defect',p.projection_violation,1e-10)
    ch('cap_centres',p.centre,1e-10)
    ch('cap_corners',np.maximum(0,p.corner_excess),1e-10)
    out=[];other=[];candidates=[];observed=[];errors=[]
    energy={}
    for mw,x,r in limits.cases():
        folder=root/'results'/'limits'
        f=lambda trail:limits.read(folder/(limits.tag(mw,x,r)+'_'+trail+'.csv'))
        d=f('decisions')
        cat=f('catalogue');h=f('response');a=f('rectangles');w=f('witness')
        s=f('intervals')
        assert len(d)==1 and (d.MW.iloc[0],d.fraction.iloc[0],d.ratio.iloc[0])==(mw,x,r)
        assert cat.id.nunique()==len(cat)==64
        ref=d.iloc[0]
        assert (cat.loc[cat.id!=ref['index'],'lower']>ref.lib_high).all()
        assert (h.groupby('ref').size()==9).all()
        v=limits.sr.params(root,mw)
        assert ref.limited_k<=500*v.k_scale+1e-8 and ref.wide_k<=2000*v.k_scale+1e-8
        for low,high in [('limited_lower','limited_upper'),('wide_lower','wide_upper'),('lib_low','lib_high'),
                         ('spacing_low','spacing_high'),('range_low','range_high'),('moment_loss_low','moment_loss_high')]:
            assert ref[high]>=ref[low]>=0.
        assert ref.limited_lower>=ref.wide_lower and ref.limited_upper>=ref.wide_upper
        assert ref.lib_low>=ref.limited_lower and ref.lib_high>=ref.limited_upper
        key=['ref','Omega','mode']
        group=s.groupby(key)
        assert (group.left.min()==v.band_low).all() and (group.right.max()==v.band_high).all()
        assert not (s.left-group.right.shift()).dropna().abs().any()
        assert (s.left<s.right).all() and s.amplification.max()<1 and s.margin.min()>0
        assert np.max(abs((s.upper-s.polynomial-s['tail']-s.complement)/s.upper))<1.e-10
        assert np.max(abs(h.set_index(key).upper/group.upper.max()-1))<1.e-10

        if mw not in energy:energy[mw]=limits.system_set(root,mw,8,6,limits.speeds(mw))
        model,sys=energy[mw]
        for row in h.itertuples():
            case=limits.System(sys[row.Omega],model,x,r,row.k,row.d,int(row.mode-1))
            good,val=limits.bc.interval(case,row.omega,0.)
            assert good and abs((val[0]-val[-1])/row.lower-1)<1e-10
        leaf_low=s.assign(witness=s.centre-s.centre_error).groupby(key).witness.max()
        assert np.max(leaf_low/h.set_index(key).lower-1)<1e-10
        agg=h.groupby('ref').agg(low=('lower','max'),high=('upper','max'))
        assert len(agg)==ref.tested
        for pre in ['limited','wide','moment']:
            val=agg.loc[ref[pre+'_ref'],'high']
            assert abs(val-ref[pre+('_high' if pre=='moment' else '_upper')])<1e-8
        assert (w.observed>=w.lower-1e-8).all() and (w.observed<=w.upper+1.e-8).all()
        ok=a[a.ok==1]
        assert len(ok)==2-int(ref.nested) and (ok.lower>=ok.target).all()
        assert np.max(abs(ok.area/260000-1))<1e-10
        agg=agg.reset_index()
        agg['width']=agg.high/agg.low-1
        for table in (agg,cat,w):
            table['MW']=mw;table['fraction']=x;table['ratio']=r
        out.append(d);other.append(agg);candidates.append(cat);observed.append(w)
        if mw==5:
            z=limits.read(root/'tables'/'band_decisions.csv')
            z=z[(z.fraction==x)&(z.ratio==r)&(z.method==5)].iloc[0]
            assert (ref.wide_lower<=z.best_upper and ref.wide_upper>=z.best_lower)
            assert (ref.moment_low<=z.gain_upper and ref.moment_high>=z.gain_lower)
            errors.append([x,r,z.best_lower,z.best_upper,ref.wide_lower,ref.wide_upper,z.gain_lower,z.gain_upper,ref.moment_low,ref.moment_high])
    x=pd.concat(out,ignore_index=True)
    x['dominant']=np.select([x.range_low>x.spacing_high,x.spacing_low>x.range_high],[1,2],default=0)
    x['gap_pct']=100*(x.nearest_alternative/x.lib_high-1)
    c=pd.concat(candidates,ignore_index=True);w=pd.concat(observed,ignore_index=True)
    aa=pd.concat(other,ignore_index=True)
    ch('cap_catalogue_point',c.projected/c.previous_peak-1,.0005)
    ch('cap_full_system_balance',w.residual,1e-10)
    ch('cap_full_system_reciprocity',w.reciprocity,1e-10)
    ch('cap_peak_width',aa.width,1e-5)
    ch('cap_design_width',x[['limited_width_pct','wide_width_pct']]/100,.0005)
    ch('cap_moment_loss',x.moment_loss_high/100,.001)
    save(x,'design_ranges');save(c,'discrete_witnesses');save(aa,'design_responses')
    save(pd.DataFrame(errors,columns='fraction ratio early_L early_U later_L later_U early_moment_L early_moment_U later_moment_L later_moment_U'.split()),'design_overlap')

