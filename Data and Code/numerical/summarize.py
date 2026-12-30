from pathlib import Path
import numpy as np
import pandas as pd
import sys,json,hashlib,os
BASE=Path(__file__).resolve().parent
def checksum(f):
    with f.open('rb')as s:return hashlib.file_digest(s,'sha256').hexdigest()
def verify(root):
    hits=[]; ck=root/'logs'/'checkpoints'
    assert len(list(ck.glob('*.json')))>=21
    for file in sorted(ck.glob('*.json')):
        item=json.loads(file.read_text(encoding='utf-8'))
        folder=root/'logs'/'smoke' if file.stem in ('modules','pilot') else root/'results'
        for out,sha in item['outputs'].items():
            f=folder/out
            if not f.exists() or checksum(f)!=sha:raise ValueError('Checkpoint changed '+out)
            hits.append([file.stem,out,f.stat().st_size,sha])
    pd.DataFrame(hits,columns=['job','output','bytes','sha256']).to_csv(root/'logs'/'output_manifest.csv',index=False)
    tests=pd.read_csv(root/'logs'/'smoke'/'matlab_tests.csv')
    assert tests.passed.all() and not tests.failed.any()
    print('Verified',len(tests),'MATLAB tests and',len(hits),'files.')
    return len(hits)
def main(root):
    root=Path(root)
    verify(root)
    tab=root/'tables';tab.mkdir(exist_ok=True)
    data=lambda name:pd.read_csv(root/'results'/(name+'.csv'),dtype=str).astype(float)
    save=lambda frame,name:frame.to_csv(tab/(name+'.csv'),index=False,float_format='%.17g')
    p=data('transfer_bounds')
    assert len(p)==12 and len(data('grid_fine'))==768 and len(data('mixed_fine'))==1536
    assert (p.loss_lower_pct<=p.loss_upper_pct).all()
    save(p,'continuous')
    save(data('transition'),'branch_points')

    cfg=json.loads((BASE/'config'/'study.json').read_text(encoding='utf8'))
    def rows(x,name,headers):save(pd.DataFrame(x,columns=headers.split()),name)
    def frac(a,b):return 100*(a/b-1)
    def maxerr(a,b):return np.max(abs(np.asarray(a)/np.asarray(b)-1))
    def choices(g,vals,truth='worst'):
        out=[]
        for term in vals:
            h=g[term].idxmin();v=g[truth].idxmin()
            out.append([term,h,v,g.loc[h,term],g.loc[h,truth],g.loc[v,truth],frac(g.loc[h,truth],g.loc[v,truth]),frac(g.loc[h,term],g.loc[h,truth])])
        return out
    cols='method chosen best estimated realized optimal loss_pct signed_gain_error_pct'

    g=data('grid_fine')
    v=data('variants')
    basekeys=['collective','lower','upper','worst','one_input','one_output','isolated']
    out=[];abl=[];cost=[];proj=[]
    for ratio,group in g.groupby('ratio'):
        a=group.groupby('id')[basekeys].max()
        pool=v[v.ratio==ratio]
        for case,key in [(9,'tower'),(10,'gravity'),(11,'detached'),(12,'archive'),(13,'frequency_only')]:
            a[key]=pool[pool.case_id==case].groupby('id').worst.max()
        for z in choices(a,a.columns):out.append([ratio,*z])
        for case,b in pool.groupby('case_id'):
            z=b.groupby('id')[['worst','isolated']].max()
            own=z.worst.idxmin();ext=a.worst.idxmin()
            abl.append([case,ratio,own,z.loc[own,'worst'],ext,frac(a.loc[own,'worst'],a.worst.min()),frac(z.loc[ext,'worst'],z.worst.min())])
        cost.extend([[ratio,j,*row.to_list()] for j,row in a.iterrows()])
    rows(out,'method_choices','ratio '+cols)
    rows(abl,'variant_choices','case_id ratio chosen own_min baseline_chosen loss_on_baseline_pct baseline_loss_on_case_pct')
    rows(cost,'candidate_surface','ratio id '+' '.join(a.columns))
    sweep=data('speed_sweep')
    continuous=[]
    for (ratio,m),u in sweep.groupby(['ratio','method']):
        v0=u.loc[u.worst.idxmax()]
        selected=u[u.Omega.round(4).isin([.75,1.,1.27])]
        continuous.append([ratio,m,int(v0.start),v0.k,v0.d,v0.worst,v0.Omega,v0.omega_worst,int(v0['mode']),frac(v0.worst,selected.worst.max())])
    rows(continuous,'speed_max','ratio method start k d gain Omega omega mode additional_pct')
    run=data('continuous_search')
    vfy=data('continuous_verification')
    logs=[]
    for (r,m),t in run.groupby(['ratio','method']):
        a=vfy[(vfy.ratio==r)&(vfy.method==m)]
        obj=['isolated','tower','worst'][int(m)-1]
        probes=a.groupby('start')[obj].max()
        chosen=t.loc[t.estimated_peak.idxmin()]
        logs.append([r,m,t.evaluations.sum(),t.converged.sum(),min(probes),probes[chosen.search],frac(probes[chosen.search],min(probes)),max(probes.values/t.estimated_peak.values-1)])
    rows(logs,'search_budget','ratio method evaluations success best_verified selected_verified gap_pct max_relative_overshoot')
    mt=data('stationary_check')
    t=mt.groupby(['method','ratio']).max().reset_index()
    b=t[t.method==2].set_index('ratio')
    a=t[t.method==1].set_index('ratio')
    branch=pd.DataFrame({'k_single':a.k,'d_single':a.d,'region_single':a.region,'k_tower':b.k,'d_tower':b.d,'region_tower':b.region,
        'gain_single':a.worst,'gain_tower':b.worst,'peak_C':b.collective,'peak_L':b.lower,'peak_U':b.upper,
        'loss_vs_tower_pct':frac(a.worst,b.worst),'activation_margin':a.tower-a.matched,
        'max_stationarity_check':np.maximum(abs(a.matched/a.prediction-1),abs(b.tower/b.prediction-1))})
    save(branch.reset_index(),'continuation')
    a=data('new_grids');x=a[a.N==8];new=[]
    for key,sub in x.groupby(['MW','ratio']):
        y=sub.groupby('id')[['isolated','tower','worst']].max()
        for z in choices(y,y.columns):new.append([*key,*z])
    rows(new,'new_choices','MW ratio '+cols)

    d=data('demand');peaks=[]
    for key,y in d[d.N==8].groupby(['ratio','method','response']):
        r=y.loc[y.peak.idxmax()]
        peaks.append([*key,r.peak,r.Omega,r.frequency,int(r['mode'])])
    rows(peaks,'device_peaks','ratio method response peak Omega omega mode')
    demand=data('library_demand')
    subset=demand[demand.N==8]
    choice=[];sets=[]
    for ratio,u in subset.groupby('ratio'):
        p=u.groupby('id')[['gain','coordinate','elastic','inertial','dissipation']].max()
        cn=['gain','coordinate','elastic']
        a=p[cn].values

        p['front']=[int(not np.any(np.all(a<=row,axis=1)&np.any(a<row,axis=1))) for row in a]
        p['move_ratio']=p.coordinate/p.coordinate.min();p['force_ratio']=p.elastic/p.elastic.min()
        p['cost_pct']=frac(p.gain,p.gain.min())
        for j,row in p.iterrows():sets.append([ratio,j,*row.values])
        for lm in cfg['nonprimary']['limits_relative']:
            for lf in cfg['nonprimary']['limits_relative']:
                ok=p[(p.move_ratio<=lm)&(p.force_ratio<=lf)]
                idx=ok.gain.idxmin() if len(ok) else 0
                choice.append([ratio,lm,lf,len(ok),idx,p.gain[idx] if idx else np.nan,p.cost_pct[idx] if idx else np.nan])
    rows(sets,'pareto','ratio id '+' '.join(p.columns))
    rows(choice,'capacity','ratio motion_factor force_factor feasible chosen gain loss_pct')
    mix=data('mixed_fine');out=[];gaps=[]
    for (pattern,ratio),u in mix.groupby(['pattern','ratio']):
        m=u.groupby('id')[['diagonal','operator','row_bound']].max()
        sym=g[g.ratio==ratio].groupby('id').worst.max()
        m['symmetric']=sym
        m['uniform']=v[(v.ratio==ratio)&(v.case_id==(15 if pattern==2 else 1))].groupby('id').worst.max()
        for z in choices(m,m.columns,'operator'):out.append([pattern,ratio,*z])
        for idx,row in m.iterrows():gaps.append([pattern,ratio,idx,*row.values,100*(1-row.diagonal/row.operator),frac(row.row_bound,row.operator)])
    rows(out,'mistuned_choices','pattern ratio '+cols)
    rows(gaps,'mistuned_gains','pattern ratio id '+' '.join(m.columns)+' diag_low_pct bound_high_pct')
    amp=data('amplitude');out=[]
    for key,u in amp[amp.N==7].groupby(['ratio','id','pattern','epsilon']):
        diag,equal,op=u[['diagonal','equal','operator']].max()
        out.append([*key,diag,equal,op,100*(1-diag/op),100*(equal-diag)/op,100*(1-equal/op)])
    rows(out,'load_classes','ratio id pattern epsilon diagonal equal operator total_pct phase_only_pct amplitude_pct')
    mt=data('modal_response')
    ms=mt[(mt.N==4)&(mt.step==.01)].groupby(['subdivision','path','modes','ratio','method']).worst.max().reset_index()
    save(ms,'modal_peaks')
    cases=data('ports_grid')
    main=cases[(cases.subdivision==4)&(cases.step==.005)]
    grav=data('gravity_beam'); full=grav[(grav.subdivision==8)&(grav.N==4)&(grav.step==.005)]
    out=[];errors=[];sel=[];point_err=[]
    labels=['first','eight','static','moment','mesh']
    for (path,ratio),reference in full.groupby(['path','ratio']):
        pool=main[(main.path==path)&(main.ratio==ratio)]
        truth=reference.groupby('id').worst.max()
        z=pd.DataFrame({'periodic_beam':truth})
        for modelid,lab in enumerate(labels,1):
            q=pool[pool.model==modelid].groupby('id')[['collective','worst']].max()
            z[lab]=q.worst
            if modelid in [1,5]:z[lab+'_single']=q.collective
        z['primary_single']=g[g.ratio==ratio].groupby('id').isolated.max()
        z['primary_periodic']=g[g.ratio==ratio].groupby('id').worst.max()
        zs=z.copy()
        for ch in z:
            err=frac(z[ch],truth)
            errors.append([path,ratio,ch,err.min(),np.median(abs(err)),abs(err).max(),err.max(),abs(err).idxmax()])
            point_err.extend([[path,ratio,j,ch,val,abs(val),z.loc[j,ch],truth.loc[j]]for j,val in err.items()])
        for a0 in choices(z,z.columns,'periodic_beam'):out.append([path,ratio,*a0])
        for a0 in choices(z,z.columns,'mesh'):sel.append([path,ratio,*a0])
    rows(out,'beam_decisions','path ratio '+cols)
    rows(sel,'beam_no_gravity','path ratio '+cols)
    rows(errors,'beam_errors','path ratio method min_signed median_abs max_abs max_signed id_max')
    rows(point_err,'beam_library','path ratio id method signed_pct absolute_pct estimated reference')

    truth=main[(main.path!=3)&(main.model==5)].set_index(['path','ratio','Omega','id']).worst
    entries=[]
    for j,lab in enumerate(labels,1):
        b=main[(main.path!=3)&(main.model==j)].set_index(['path','ratio','Omega','id']).worst
        q=frac(b,truth).reset_index()
        for tag,u in q.groupby('path'):
            entries.append([tag,lab,len(u),u.worst.min(),np.median(abs(u.worst)),max(abs(u.worst)),u.worst.max()])
    rows(entries,'residual_error','path model count min_pct median_abs_pct max_abs_pct max_pct')
    stat=data('ports_static')
    stat=stat[(stat.Omega==0)&(stat.path.isin([1,2]))].copy()
    stat['residual_fraction']=stat.residual/stat.total
    stat['static_error_pct']=frac(stat.total,stat.integral)
    save(stat,'flexibility')


    check=[]
    def log(name,value,tol,n=1,units='relative'):
        v=float(value)
        check.append([name,n,v,tol,units,'pass' if np.isfinite(v) and v<=tol else 'review'])
    fine=data('grid_fine');primary=data('grid_primary')
    log('harmonic_peak',maxerr(primary.worst,fine.worst),.0005,len(fine))
    log('mixed_peak',maxerr(data('mixed_primary').operator,mix.operator),.0005,len(mix))
    log('added_grid',maxerr(data('new_grids').query('N==6').worst,data('new_grids').query('N==8').worst),.0005,len(data('new_grids'))//2)
    for tag,fieldname,tol in [('new_matrix','err_channels',1e-9),('cycle_checks','time_error',.0001),('cycle_checks','direct_error',1e-9),('mixed_time','time_error',.0001),('mixed_time','svd_error',1e-9),('ports_direct','rel_norm',.0005),('ports_physical','relative_error',.0001),('gravity_spots','frequency_error',.0005),('gravity_spots','truncation_error',.0005),('legacy_comparison','identity_error',1e-9),('amplitude','vector_error',1e-9),('ports_bounds','max_bound_ratio',1.000001)]:
        u=data(tag)
        log(tag+'_'+fieldname,abs(u[fieldname]).max(),tol,len(u),'ratio' if tag=='ports_bounds' else 'relative')
    log('amplitude_peak',maxerr(amp[amp.N==5].equal,amp[amp.N==7].equal),.0005,len(amp)//2)
    log('amplitude_phase_upper',amp[amp.N==7].max_point_bound.max(),.0005,len(amp)//2)
    log('continuous_global',data('global_bounds').gap_pct.max()/100,.0005,12)
    log('branch_envelope',branch.max_stationarity_check.max(),1e-5,len(branch)*2)
    log('transition_global',data('transition_bounds').gap_pct.max()/100,.0005,4)
    log('demand_gain',maxerr(subset.gain,fine.worst),.0005,len(fine))
    log('library_channel',maxerr(demand[demand.N==6].iloc[:,6:11],demand[demand.N==8].iloc[:,6:11]),.0005,len(subset)*5)
    log('full_demand',maxerr(d[d.N==6].peak,d[d.N==8].peak),.0005,len(d)//2)
    q=data('equivalence')
    log('published_spring',q.abs_err_k.max(),1e-6,len(q),'N/m')
    log('published_damping',q.abs_err_d.max(),1e-5,len(q),'N s/m')
    for tag in ['floquet','more_stability']:
        u=data(tag)
        log(tag+'_radius',u.rho512.max(),1-1e-12,len(u),'modulus')
        log(tag+'_refinement',u.abs_change.max(),.0005,len(u),'modulus')
    standalone=data('finite_element')
    log('bare_mesh',maxerr(standalone[standalone.subdivision==4].FE_Hz,standalone[standalone.subdivision==8].FE_Hz),.001,len(standalone)//4)
    q=data('projection').iloc[0][['M','K','S','G','H','C']].values
    q2=pd.read_csv(root/'logs'/'smoke'/'python_projection.csv').iloc[0].values
    log('projection',maxerr(q,q2),1e-9,len(q))
    log('static_port',max(abs(stat[stat.subdivision==8].static_error_pct))/100,.001,2)
    log('modal_mesh',maxerr(mt[(mt.subdivision==2)&(mt.N==4)].worst,mt[(mt.subdivision==4)&(mt.N==4)].worst),.001,len(mt[(mt.subdivision==2)&(mt.N==4)]))
    sub=mt[(mt.subdivision==4)&(mt.modes==8)]
    log('modal_harmonics',maxerr(sub[sub.N==4].worst,sub[(sub.N==6)&(sub.step==.01)].worst),.0005,len(sub)//3)
    log('modal_frequency',maxerr(sub[(sub.N==6)&(sub.step==.01)].worst,sub[(sub.N==6)&(sub.step==.005)].worst),.0005,len(sub)//3)
    for path in (1,2):
        g0=ms[(ms.subdivision==4)&(ms.path==path)]
        log('modes_5_to_8_path'+str(path),maxerr(g0[g0.modes==5].worst,g0[g0.modes==8].worst),.001,len(g0)//5)

    pairs=['path','Omega','ratio','id']
    def pair(xx,yy,lab,tol=.0005):
        xx=xx.set_index(pairs).worst; yy=yy.set_index(pairs).worst
        assert xx.index.is_unique and yy.index.is_unique and xx.index.symmetric_difference(yy.index).empty
        z=abs(xx/yy-1)
        for path in (1,2):
            log(lab+'_path'+str(path),z.loc[path].max(),tol,len(z.loc[path]))
    mesh=cases[(cases.model==5)&(cases.path!=3)]
    pair(mesh[(mesh.subdivision==4)&(mesh.step==.005)],mesh[(mesh.subdivision==8)&(mesh.step==.005)],'blade_mesh',.001)
    pair(mesh[(mesh.subdivision==4)&(mesh.step==.005)],mesh[(mesh.subdivision==4)&(mesh.step==.0025)],'blade_frequency')
    pair(grav[(grav.subdivision==4)&(grav.N==4)&(grav.step==.005)],full,'gravity_mesh',.001)
    pair(grav[(grav.subdivision==4)&(grav.N==4)&(grav.step==.01)],grav[(grav.subdivision==4)&(grav.N==6)],'gravity_harmonics')
    pair(grav[(grav.subdivision==8)&(grav.step==.01)],full,'gravity_frequency')
    sys.path.insert(0,str(BASE/'extension'))
    from checks import summarize as extras
    additional=extras(root)
    check.extend(additional.values.tolist())
    rows(check,'verification','test n maximum tolerance unit result')
    print('Review entries',[(q[0],q[2]) for q in check if q[-1]!='pass'])

    a=cases[(cases.subdivision==4)&(cases.step==.005)&(cases.model==5)]
    offset=a.groupby(['path','ratio','id']).worst.max().unstack(0)
    offset.columns=['fixed','tapered','polynomial']
    offset['calibration_pct']=frac(offset.polynomial,offset.fixed)
    offset['path_pct']=frac(offset.fixed,offset.tapered)
    save(offset.reset_index(),'matched_paths')

    srcs=list(tab.glob('*.csv'))
    save(pd.DataFrame([[s.name,checksum(s)]for s in sorted(srcs)],columns=['table','sha256']),'../logs/table_manifest')

    print('Analysis tables complete.')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else BASE)
