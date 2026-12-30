from pathlib import Path
import numpy as np
import pandas as pd
import bandcover as bc
import root_demand as rd

def band(root,ch,save):
    base=root/'results'/'frequency'
    data=lambda name:bc.read(base/(name+'.csv'))
    pilot=root/'logs'/'frequency'/'pilot'
    z=bc.read(pilot/'band_test.csv')
    ch('bending_energy',z.basis,1e-10)
    ch('frequency_projector',z.port,1e-10)
    ch('frequency_nodal',z.relative_check,5e-5)
    ch('frequency_energy_tail',np.maximum(0,z.error-z.remainder)/z.complete,1e-10)
    ch('frequency_interior_checks',np.maximum(0,bc.read(pilot/'pilot_cover.csv').ceiling_error),1e-9)
    z=data('anchor_residual')
    ch('frequency_anchor_symmetry',z.symmetry,1e-10)
    ch('frequency_anchor_balance',z.residual,1e-10)
    ch('frequency_anchor_complement',np.maximum(0,z.error-z.bound)/z.complete,1e-10)
    tabs=[]
    for om in bc.speeds:
        d=bc.speedname(om)
        a=data(d);v=data(d+'_cover')
        assert len(a)==318
        g=v.groupby('ref')
        assert (g.left.min()==5.).all() and (g.right.max()==9.).all()
        dif=v.left-v.groupby('ref').right.shift()
        assert not dif.dropna().abs().any() and (v.left<v.right).all()
        assert v.margin.min()>0 and v.amplification.max()<1
        assert np.max(abs(a.response_upper-a.ref.map(g.upper.max())))<1e-8
        assert (a.response_lower<=a.response_upper).all()
        assert np.max(abs((v.upper-v.polynomial-v['tail']-v.complement)/v.upper))<1.e-10
        tabs.append(a)
    z=pd.concat(tabs,ignore_index=True)
    ch('frequency_response_width',z.width,3.01e-6)
    save(z,'band_responses')
    ds=data('lower')
    ch('frequency_design_area',ds.area/260000-1,1e-10)
    assert len(ds)==9
    out=[]
    b=bc.read(root/'results'/'enclosure'/'loss_bounds.csv')
    for r in ds.itertuples():
        t=z[(z.ratio==r.ratio)&(z.fraction==r.fraction)&(z.method<=7)]if r.fraction>=0 else z[z.method>=9]
        assert len(t)==(72 if r.fraction>=0 else 378)
        denom=t.groupby('method').response_upper.max()
        top=denom.min()
        assert top>=r.lower
        for k,u in t.groupby('method'):
            h=u.loc[u.response_lower.idxmax()]
            j=u.loc[u.response_upper.idxmax()]
            old=b[(b.fraction==r.fraction)&(b.ratio==r.ratio)&(b.method==k)]
            v=old.iloc[0]if len(old) else None
            delta=100*(j.response_upper/r.lower-1)
            x=100*(h.response_lower/top-1)
            out.append([r.fraction,r.ratio,k,j.k_kNm,j.d_kNsm,h.fraction,h.Omega,h['mode'],h.lower_at,
                        h.response_lower,j.response_upper,r.lower,top,denom.idxmin(),max(0,x),delta,
                        100*(top/r.lower-1),v.loss_upper_pct if v is not None else np.nan,
                        v.interpolated if v is not None else np.nan,int(u.intervals.sum()),int(u.trials.sum())])
    table=pd.DataFrame(out,columns='fraction ratio method k_kNm d_kNsm critical_fraction Omega mode omega gain_lower gain_upper best_lower best_upper best_witness loss_lower_pct loss_upper_pct width_pct grid_loss_upper_pct interpolated intervals trials'.split())
    ch('frequency_optimum_width',table.groupby(['fraction','ratio']).width_pct.max()/100,.001)
    ch('frequency_moment_loss',table.loc[table.method==5,'loss_upper_pct']/100,.001)
    ch('frequency_shared_loss',table.loc[table.method==9,'loss_upper_pct']/100,.001)
    old=table[table.interpolated.notna()]
    ch('frequency_interpolation',np.maximum(0,np.maximum(old.interpolated-old.gain_upper,old.gain_lower-old.interpolated))/old.gain_upper,.0005)
    assert np.all(table.loss_upper_pct+1e-12>=table.loss_lower_pct)
    save(table,'band_decisions')

def roots(root,ch,save):
    base=root/'results'/'root'
    data=lambda name:rd.read(base/(name+'.csv'))
    t=rd.read(root/'logs'/'root'/'pilot'/'benchmark.csv')
    ch('root_zero_frequency',t.static,1e-10)
    ch('root_tip_control',t.tip,1e-9)
    controls=[rd.tag(n,om)for n in (4,8)for om in rd.speeds]
    z=pd.concat([data(n+'_check')for n in controls])
    ch('root_moment_balance',z.root_error/z.root_peak,1e-4)
    ch('root_rigid_integral',z.rigid,1e-10)
    ch('root_port_equilibrium',z.port_error/z.port_peak,1e-10)
    g=pd.concat([data(n)for n in controls],ignore_index=True)
    keys='Omega family fraction ratio id output'.split()
    q=lambda n,stride:g[(g.subdivision==n)&(g.stride==stride)].set_index(keys)
    reference=q(8,1)
    assert len(reference)==1035*9*3 and reference.index.is_unique
    err=reference[['peak','omega','mode']].copy()
    err['delta_mesh']=q(4,1).peak/reference.peak-1
    err['delta_grid']=q(8,2).peak/reference.peak-1
    err=err.reset_index()
    err=err[err.peak>0].copy()
    save(err,'demand_resolution')
    for name,test,lim in [('mesh','delta_mesh',.001),('grid','delta_grid',.0005)]:
        for field,select in [('bare',err.family==0),('response',(err.family>0)&(err.output<=3)),('device',(err.family>0)&(err.output>3))]:
            ch('root_'+name+'_'+field,err.loc[select,test],lim)
    v=reference.reset_index()
    high=pd.concat([data(rd.tag(8,om)+'_bare')for om in rd.speeds],ignore_index=True)
    hx=high.groupby(['Omega','output','stride']).peak.max().unstack()
    ch('root_bare_refined_step',hx[2]/hx[1]-1,.0005)
    tmp=high[high.stride==1]
    pk=tmp.loc[tmp.groupby(['Omega','output']).peak.idxmax(),['Omega','output','mode','omega','peak']].copy()
    old=v[(v.family==0)&(v.output<=3)][['Omega','output','peak']].rename(columns={'peak':'grid_peak'})
    pk=pk.merge(old,on=['Omega','output'],validate='one_to_one')
    pk['grid_effect_pct']=100*(pk.grid_peak/pk.peak-1)
    ch('root_bare_production_grid',pk.grid_effect_pct/100,.0005)
    for row in pk.itertuples():
        j=(v.family==0)&(v.Omega==row.Omega)&(v.output==row.output)
        assert j.sum()==1
        v.loc[j,['peak','omega','mode']]=[row.peak,row.omega,row.mode]
    save(pk,'bare_resolution')
    previous=rd.read(root/'results'/'gravity_beam.csv')
    previous=previous.loc[(previous.subdivision==8)&(previous.N==4)&(previous.step==.005)].copy()
    previous['fraction']=2-previous.path
    v0=v[(v.family==1)&(v.output==1)&(v.fraction!=.5)].merge(previous,on=['Omega','fraction','ratio','id'],validate='one_to_one')
    assert len(v0)==1536
    ch('library_harmonic_upgrade',v0.peak/v0.worst-1,.0005)

    match=pd.concat([rd.read(root/'results'/'enclosure'/('periodic_%03d.csv'%round(100*x)))for x in rd.speeds])
    previous=match.loc[match.step<.006].rename(columns={'method':'id'})
    v1=v[(v.family==2)&(v.output==1)].merge(previous,on=['Omega','fraction','ratio','id'],validate='one_to_one')
    assert len(v1)==711
    ch('proposals_recovered_tip',v1.peak/v1.interpolated-1,1e-9)
    labels=['family','fraction','ratio','id','k_kNm','d_kNsm']
    h=v.loc[v.groupby(labels+['output']).peak.idxmax()].sort_values(labels+['output'])
    save(h,'root_peaks')
    a=h.pivot(index=labels,columns='output',values='peak')
    a.columns=rd.labels
    a=a.reset_index()
    s=a[a.family==0].iloc[0]
    for name in ['tip','root','beam']:a['reduction_'+name+'_pct']=100*(1-a[name]/s[name])
    save(a,'engineering')
    comp=[]
    criteria=['tip','root','beam']
    for (x,r),u in a[a.family==1].groupby(['fraction','ratio']):
        relative=100*(u[criteria]/u[criteria].min()-1)
        ind=relative.max(axis=1)
        for k in criteria+['compromise']:
            j=u[k].idxmin() if k!='compromise' else ind.idxmin()
            v0=u.loc[j]
            comp.append([x,r,k,v0.id,v0.k_kNm,v0.d_kNsm,*v0[rd.labels],
                         *relative.loc[j],ind[j],100*(v0.device/u.device.min()-1),100*(v0.elastic/u.elastic.min()-1)])
    fields='fraction ratio criterion chosen k_kNm d_kNsm'.split()+rd.labels+' tip_loss_pct root_loss_pct beam_loss_pct max_loss_pct travel_increase_pct force_increase_pct'.split()
    save(pd.DataFrame(comp,columns=fields),'compromise')
    rows=[]
    for (group,x,r),u in a[(a.family==1)|((a.family==2)&(a.id<=7))].groupby(['family','fraction','ratio']):
        for k in ['tip','root','beam']:
            m=u.loc[u[k].idxmin()]
            rows.append([group,x,r,len(u),k,m.id,m.k_kNm,m.d_kNsm,*m[rd.labels].values,
                        *[100*(m[name]/u[name].min()-1)for name in ['tip','root','beam']],
                        *[100*(1-m[name]/s[name])for name in ['tip','root','beam']]])
    cols='family fraction ratio count criterion chosen k_kNm d_kNsm'.split()+rd.labels+' tip_loss_pct root_loss_pct beam_loss_pct tip_reduction_pct root_reduction_pct beam_reduction_pct'.split()
    decisions=pd.DataFrame(rows,columns=cols)
    save(decisions,'objective_switch')

    steps=[]
    for n,stride in [(4,1),(8,2),(8,1)]:
        v=q(n,stride).reset_index()
        v=v[(v.output<=3)&((v.family==1)|((v.family==2)&(v.id<=7)))]
        a=v.groupby(labels+['output']).peak.max().unstack('output').reset_index()
        a=a.rename(columns=dict(enumerate(rd.labels[:3],1)))
        for (family,x,r),u in a.groupby(['family','fraction','ratio']):
            for k in ['tip','root','beam']:
                m=u.loc[u[k].idxmin()]
                ss=u.sort_values(k)
                gap=100*(ss[k].iloc[1]/ss[k].iloc[0]-1)
                steps.append([n,stride,family,x,r,k,m.id,gap,*[100*(m[name]/u[name].min()-1)for name in ['tip','root','beam']]])
    z=pd.DataFrame(steps,columns='subdivision stride family fraction ratio criterion chosen margin_pct tip_loss_pct root_loss_pct beam_loss_pct'.split())
    save(z,'objective_resolution')

def second_box(root,ch,save):
    import second_box as sb
    base=root/'results'/'second_box'
    read=lambda n:sb.table(base/(n+'.csv'))
    u=read('candidates')
    v=read('starts')
    cols=['path','ratio','method']
    assert len(v)==392 and len(u)==64 and v.success.min()==1
    g=v.groupby(cols).agg(n=('calls','size'),calls=('calls','sum'),predicted=('predicted','min'))
    best=u[u.method>0].set_index(cols)
    ch('second_box_budget',g.predicted/best.predicted-1,1e-10)
    assert g.n.min()==7 and g.n.max()==7
    save(g.reset_index(),'second_budget')
    data=pd.concat([read(sb.name(d,w))for d in [4,8]for w in sb.sr.angles],ignore_index=True)
    def selected(div,stride):
        return data[(data.subdivision==div)&(data.stride==stride)].set_index(cols+['Omega'])
    fine=selected(8,1).copy()
    assert len(fine)==192 and fine.index.is_unique
    fine['change_mesh_pct']=100*(selected(4,1).worst/fine.worst-1)
    fine['change_step_pct']=100*(selected(8,2).worst/fine.worst-1)
    ch('second_box_mesh',fine.change_mesh_pct/100,.001)
    ch('second_box_step',fine.change_step_pct/100,.0005)
    save(fine.reset_index(),'second_resolution')
    winners=fine.reset_index()
    z=winners.loc[winners.groupby(cols).worst.idxmax()]
    sel=u.merge(z,on=cols,validate='one_to_one')
    a=sel[sel.method==0]
    ch('second_catalogue_repeat',a.predicted/a.worst-1,1e-9)
    ref=sel[sel.method>0].groupby(cols[:2]).worst.min().rename('best')
    sel=sel.merge(ref.reset_index(),on=cols[:2],validate='many_to_one')
    sel['loss_pct']=100*(sel.worst/sel.best-1)
    sel['no_gravity_error_pct']=100*(sel.no_gravity/sel.worst-1)
    sel['predictor_error_pct']=100*(sel.predicted/sel.worst-1)
    save(sel,'second_wide')

def paths(root,ch,save):
    import joint as jo
    base=root/'results'/'joint'
    test=bc.read(root/'logs'/'joint'/'pilot'/'trial.csv')
    ch('joint_quadratic',test.pencil,1e-10)
    ch('joint_samples',np.maximum(0,test.excess),1e-9)
    load=lambda k:pd.concat([bc.read(base/(jo.name(w)+k+'.csv')) for w in bc.speeds],ignore_index=True)
    a=load('');c=load('_cross')
    detail=load('_cells')
    assert len(a)==18 and len(c)==9 and detail.margin.min()>0 and detail.amplification.max()<1
    keys=['method','Omega','mode']
    ch('joint_area',a.area/4-1,1e-12)
    ch('joint_balance',(detail.upper-detail.polynomial-detail['tail']-detail.complement)/detail.upper,1e-10)


    for index,part in detail.groupby(keys):
        assert np.isclose(part.upper.max(),a.set_index(keys).loc[index,'upper'],atol=1e-11,rtol=1e-12)
        edges=np.unique(np.r_[part.left.values,part.right.values])
        assert edges[0]==5 and edges[-1]==9
        for lo,hi in zip(edges,edges[1:]):
            s=part[(part.left<=lo)&(part.right>=hi)].sort_values('x0')
            assert s.x0.iloc[0]==0 and s.x1.iloc[-1]==1
            assert (s.x0.values[1:]==s.x1.values[:-1]).all()
    U=c[c.uniform_min.notna()].sort_values('Omega')
    assert len(U)==2 and (U['mode'].values==[1,3]).all()
    lo,hi=U.iloc[0],U.iloc[1]
    assert lo.lo0>hi.hi0 and hi.lo1>lo.hi1 and U.uniform_min.min()>c.uniform_max.max()
    save(c,'path_switch')
    save(a,'path_coverage')
    lower=bc.read(root/'results'/'frequency'/'lower.csv')
    low=lower[lower.fraction<0].lower.iloc[0]
    top=a.upper.max()
    joint_high=a.groupby('method').upper.max().min()
    z=bc.read(root/'tables'/'band_decisions.csv')
    finals=[]
    for j in [9,10]:
        d=z[z.method==j].iloc[0]
        cover=a[a.method==j]
        up=cover.upper.max()
        assert low<=joint_high and d.gain_lower<=up
        finals.append([j,d.ratio,d.k_kNm,d.d_kNsm,d.gain_lower,up,low,joint_high,
                       max(0,100*(d.gain_lower/joint_high-1)),100*(up/low-1),cover.intervals.sum(),cover.evaluations.sum()])
    z=pd.DataFrame(finals,columns='method ratio k_kNm d_kNsm gain_lower gain_upper best_lower best_upper loss_lower_pct loss_upper_pct cells trials'.split())
    ch('joint_regret',z.loss_upper_pct/100,.001)
    save(z,'path_continuum')

