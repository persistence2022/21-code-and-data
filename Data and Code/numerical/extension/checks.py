from pathlib import Path
import sys,json,os,hashlib
import numpy as np
import pandas as pd
import wide
import refine

def section_integrals(root):




    from scipy.integrate import quad
    station=Path(__file__).resolve().parents[1]/'input'
    data=[]
    for mw in (5,10):
        a=np.loadtxt(station/f'blade{mw}.csv',skiprows=1,delimiter=',')
        z=a[:,0]-a[0,0];L=z[-1];EI=a[:,2]
        assert np.all(np.diff(z)>0) and EI.min()>0
        if mw==5:
            t=pd.read_csv(root/'tables'/'flexibility.csv',float_precision='round_trip')
            t=t[(t.subdivision==8)&(t.Omega==0)]
            refs={q.path:(q.arm,q.integral) for q in t.itertuples()}
        else:
            t=pd.read_csv(root/'tables'/'second_flexibility.csv',float_precision='round_trip')
            t=t[t.subdivision==8]
            refs={q.path:(q.offset,q.analytic) for q in t.itertuples()}
        assert set(refs)=={1,2}
        for path,(arm,ref) in refs.items():
            def unit(x):
                r=1. if path==1 else (1.-x/L)
                return r*r/np.interp(x,z,EI)
            def integral(left):
                return quad(unit,left,L,points=z[(z>left)&(z<L)],epsabs=1.e-23,epsrel=2.e-13,limit=240)[0]
            def fixed(left):
                u,w=np.polynomial.legendre.leggauss(32)
                zz=np.r_[left,z[z>left]]
                mid=(zz[:-1]+zz[1:])*.5
                hh=np.diff(zz)*.5
                return (unit(mid[:,None]+hh[:,None]*u)@w)@hh
            d=integral(0);c=fixed(0.)
            for frac in (.01,.05,.10,.20):
                v=integral((1.-frac)*L)/d
                vc=fixed((1.-frac)*L)/c
                data.append([mw,path,frac,arm,ref,d*arm**2,v,vc,abs(vc/v-1),abs(d*arm**2/ref-1)])
    return pd.DataFrame(data,columns='MW path outer_fraction arm_m prior_compliance adaptive_compliance share gauss_share relative_delta total_delta'.split())

def summarize(folder):
    root=Path(folder).resolve()
    logs=root/'logs';results=root/'results';tab=root/'tables'
    wide.main(root)
    refine.main(root)
    def load(n):return pd.read_csv(results/(n+'.csv'),dtype=str).astype(float)
    def save(p,n):p.to_csv(tab/(n+'.csv'),index=False,float_format='%.17g')
    check=[];hashes=[]
    def ch(label,v,threshold):
        t=np.array(v).ravel()
        x=np.max(np.abs(t))
        check.append([label,t.size,x,threshold,'relative','pass' if x<=threshold else 'review'])
    def verify(j,f,fld):
        r=json.loads(f.read_text(encoding='utf8'))
        for name,sha in r['outputs'].items():
            s=fld/name
            assert wide.digest(s)==sha
            hashes.append([j,s.relative_to(root).as_posix(),s.stat().st_size,sha,r['seconds']])
    for tag in ['test','search','evaluation']:
        verify('wide_'+tag,logs/('wide_'+tag+'.json'),logs/'wide_pilot' if tag=='test'else results)
    for f in sorted((logs/'path').glob('*.json')):
        verify('path_'+f.stem,f,logs/'path'/'pilot'if f.stem=='pilot' else results/'path')
    orig=load('wide_candidates')
    js=load('path/joint_candidates')
    opt=load('wide_search')
    ext=load('path/joint_search')
    assert len(orig)==132 and len(js)==237 and len(opt)==924 and len(ext)==14 and opt.success.min()==ext.success.min()==1
    group=['fraction','ratio','method']
    w=opt.groupby(group).agg(calls=('calls','sum'),n=('calls','size'),ok=('success','sum'),best=('estimated','min')).reset_index()
    ch('search_retrieval',w.set_index(group).best/orig.set_index(group).predicted-1,1e-12)
    save(w,'wide_budget')
    zz=load('wide_spots')
    ch('wide_spot_interpolation',zz.interp_error,.0005)
    ch('wide_spot_joint_change',zz.discretization_error,.001)
    ids=[*group,'Omega']
    a=pd.concat([load('path/'+refine.tag(v,n,s)) for v,n in [(4,4),(8,6)] for s in wide.conf['speeds']],ignore_index=True)
    u=a[a.step==.005].copy()
    fine=u[u.subdivision==8].set_index(ids).sort_index()
    base=u[u.subdivision==4].set_index(ids).sort_index()
    l=load('wide_gravity')
    o=l[l.step==.005].set_index(ids).sort_index()
    assert len(fine)==len(base)==711 and fine.index.is_unique and base.index.equals(fine.index)
    ch('endpoint_mix_solver',base.loc[o.index,'worst']/o.worst-1,1e-9)
    ch('joint_mesh_and_order',base.worst/fine.worst-1,.001)
    ch('joint_step',a[(a.step==.01)&(a.subdivision==8)].set_index(ids).worst/fine.worst-1,.0005)
    peaks=[]
    for div,h in ((4,base),(8,fine)):
        m=h.reset_index()
        z=m.loc[m.groupby(group).worst.idxmax()].set_index(group)
        z['best_own']=z[z.index.get_level_values(2)<=7].groupby(level=[0,1]).worst.min().reindex(z.index.droplevel(2)).values
        z['loss_pct']=(z.worst/z.best_own-1)*100
        z['method_pred']=js.set_index(group).mesh
        z['gravity_pct']=(z.worst/z.method_pred-1)*100
        peaks.append(z)
    coarse,strong=peaks
    strong['coarse_peak']=coarse.worst
    strong['change_pct']=100*(strong.worst/coarse.worst-1)
    strong['coarse_loss_pct']=coarse.loss_pct
    strong['delta_loss_pp']=strong.loss_pct-coarse.loss_pct
    strong=strong.reset_index()
    s=strong[(strong.method<=7)&(strong.fraction.isin([0,1]))].copy()
    s['path']=np.where(s.fraction==1,1,2)
    s=s.merge(orig,on=group+['k_kNm','d_kNsm'],how='left',validate='one_to_one')
    z=s.groupby(['fraction','ratio']).worst.transform('min')
    assert len(s)==56 and s.predicted.notna().all() and np.all(s.best_own==z)
    save(s,'wide_decisions')
    q=strong[strong.ratio==refine.r0]
    q=q[q.method.isin([2,3,5,7,8,9,10,11,12])].copy()
    q=q.merge(orig[orig.method==7][['fraction','ratio','loading','residual','shift_kNm','mass']],on=['fraction','ratio'],how='left',validate='many_to_one')
    assert len(q)==189 and q.loading.notna().all()
    save(q,'wide_mixing')
    x=q.loc[q.groupby('method').worst.idxmax()][['method','k_kNm','d_kNsm','fraction','Omega','mode','worst','best_own','loss_pct']]
    x['largest_loss_pct']=x.method.map(q.groupby('method').loss_pct.max())
    x['worst_path_known_gap_pct']=(x.worst/q.groupby('fraction').best_own.first().max()-1)*100
    save(x,'shared_decisions')
    rem=load('path/rematched')
    rem=rem[rem.subdivision==8]
    idx=['Omega','k_kNm','d_kNsm']
    yy=rem.pivot(index=idx,columns=['fixed','rematched'],values='peak')
    v=yy[(1,0)]
    h=pd.DataFrame(dict(taper=yy[(0,0)],fixed=v,rematched=yy[(1,1)],rematch_pct=100*(yy[(1,1)]/v-1),path_pct=100*(v/yy[(0,0)]-1)))
    save(h.reset_index(),'rematch_control')
    ch('rotating_match',rem[rem.rematched==1].beta_used/wide.beta-1,1e-12)
    z=load('path/static_flexibility')
    ch('integral_polynomial',z.identity_error,1e-10)
    ch('integral_residual',z[z.subdivision==8].mesh_error,.001)

    h=q.pivot(index='fraction',columns='method',values='k_kNm')
    z=h[[2,3,5,7]].copy()
    z.columns=['first','scalar','moment','mesh']
    z['analytic_shift']=q[q.method==7].set_index('fraction').shift_kNm
    z['mesh_shift']=z.mesh-z['first'];z['scalar_shift']=z.scalar-z['first']
    z['moment_shift']=z.moment-z['first']
    save(z.reset_index(),'spring_shift')
    import routes
    routes.main(root)
    rs='routes/'
    for f in sorted((logs/'routes').glob('*.json')):
        verify('routes_'+f.stem,f,logs/'routes'/'pilot'if f.stem=='pilot' else results/'routes')
    g=pd.concat([load(rs+routes.name(s))for s in wide.conf['speeds']])
    spots=pd.concat([load(rs+routes.name(s)+'_spots')for s in wide.conf['speeds']])
    gk=['Omega','onset','method']
    short=g[g.step==.005].set_index(gk)
    assert len(short)==120 and short.index.is_unique
    ch('geometry_step',g[g.step==.01].set_index(gk).peak/short.peak-1,.0005)
    ch('geometry_spots',spots.relative_error,.001)
    free=load(rs+'route_no_gravity').set_index(['onset','method'])
    u=free[free.subdivision==8].copy()
    assert len(u)==120 and u.index.is_unique
    u['coarse']=free[free.subdivision==4].gain
    ch('geometry_mesh',u.coarse/u.gain-1,.001)
    z=load(rs+'route_ports')
    ch('geometry_beta',z.beta/wide.beta-1,1e-9)
    ch('geometry_static',z[z.subdivision==8].relative_error,.001)
    u['mesh_pct']=100*(u.coarse/u.gain-1)
    u['periodic']=short.groupby(level=[1,2]).peak.max()
    u['gravity_vs_coarse_pct']=100*(u.periodic/u.coarse-1)
    v=u.reset_index()
    v=v.merge(z.loc[z.subdivision==8,['onset','terminal','chord_fraction','loading','tip_share']],on='onset',validate='many_to_one')
    for name,field in [('loss_pct','gain'),('periodic_loss_pct','periodic')]:
        ref=v[v.method<=7].groupby('onset')[field].min()
        v[name]=100*(v[field]/v.onset.map(ref)-1)
    save(v,'route_decisions')
    edges=v[v.onset.isin([0.,1.])&(v.method<=7)].rename(columns={'onset':'fraction'})
    edges=edges.merge(s,on=['fraction','method'],suffixes=['_retract','_mix'])
    edges=edges[edges.ratio==refine.r0]
    ch('geometry_endpoints_k',(edges.k_kNm_retract-edges.k_kNm_mix)/2000,1e-5)
    ch('geometry_endpoints_d',(edges.d_kNsm_retract-edges.d_kNsm_mix)/210,1e-5)
    y=load(rs+'route_search')
    assert len(y)==525 and y.success.min()==1
    import peak_grid,enclose_beam,multiblade,ritz_check
    peak_grid.main(root)
    enclose_beam.main(root)
    multiblade.main(root)
    ritz_check.main(root)
    def extra_markers(k):
        for f in sorted((logs/k).glob('*.json')):
            verify(k+'_'+f.stem,f,logs/k/'pilot' if f.stem.endswith('pilot') else results/k)
    for k in ('enclosure','mbc','ritz'):extra_markers(k)
    p=load('enclosure/design_bounds');r=load('enclosure/loss_bounds')
    absgrid=pd.concat([load('enclosure/'+peak_grid.name(s))for s in peak_grid.stable])
    p['width_pct']=100*(p.upper/p.lower-1)
    p['candidate_upper_loss_pct']=100*(p.candidate/p.lower-1)
    assert len(p)==9 and len(r)==57
    assert (p.upper>=p.lower).all() and (r.loss_upper_pct>=r.loss_lower_pct).all()
    ch('cover_area',p.area/260000-1,1e-10)
    ch('coverage_width',p.width_pct/100,.001)
    ch('cover_candidate',p.candidate_upper_loss_pct/100,.001)
    ch('condensed_operator',load('enclosure/bound_checks').matrix_error,1e-9)
    ch('beam_raw_sampling',absgrid.loc[absgrid.step<.006,'raw_peak']/absgrid.loc[absgrid.step<.006,'interpolated']-1,.0005)
    save(p,'beam_design_bounds')
    save(r,'beam_grid_bounds')
    mbc=pd.concat([load('mbc/mbc_'+s) for s in ['075','100','127']],ignore_index=True)
    read_ritz=lambda k:pd.concat([load('ritz/ritz_'+s+'_'+k) for s in ['075','100','127']],ignore_index=True)
    poles=read_ritz('poles');fixed=read_ritz('points');band=read_ritz('band')
    assert len(mbc)==396 and len(fixed)==99 and len(band)==198
    ch('MBC_check',pd.read_csv(logs/'mbc'/'pilot'/'mbc_test.csv').gain_error,1e-9)
    ch('MBC_reference_pole',pd.read_csv(logs/'mbc'/'pilot'/'mbc_test.csv').absolute_error,.0005)
    ch('Ritz_static',mbc.static_error,1e-9)
    ch('Ritz_3P_harmonics',mbc.sideband_change,.0005)
    ch('Ritz_fixed',mbc.gain_error,.001)
    ch('Ritz_pole_step',mbc.rho_change,.0005)
    ch('Ritz_poles',mbc.rho256,1-1e-10)
    cols=['Omega','family','path','ratio','method']
    y=mbc.pivot(index=cols,columns='retained',values='rho256')
    delta=abs(y[12]-y[8])
    ch('Ritz_order_8_to_12',delta,.0005)
    assert delta[delta>.0005].index.equals(poles.set_index(cols).index.unique().sort_values())
    z=poles.sort_values('retained').groupby(cols).tail(1).set_index(cols)
    ch('further_order',z.modal_change,.0005)
    ch('further_step',poles.step_change,.0005)
    ch('further_poles',poles.rho256,1-1e-10)
    final=delta.copy();final.loc[z.index]=z.modal_change
    ch('Ritz_final_change',final,.0005)
    f=y.copy()
    f['first_delta']=delta
    f['retained_final']=12.
    f['checked_radius']=f[12]
    f.loc[z.index,'retained_final']=z.retained
    f.loc[z.index,'checked_radius']=z.rho256
    f['last_delta']=final
    save(f.reset_index(),'ritz_refinement')
    v=band.pivot(index=cols,columns='damping',values='peak')
    v.columns=['mass_proportional','equal_modal']
    v['damping_pct']=100*(v.equal_modal/v.mass_proportional-1)
    v['reference']=fixed.set_index(cols).control
    v['mass_error_pct']=100*(v.mass_proportional/v.reference-1)
    ch('Ritz_profile',v.mass_error_pct/100,.001)
    ch('Ritz_centre',fixed.base_change,.001)
    ch('Ritz_damping_centre',fixed.alternative_change,.001)
    ch('Ritz_interpolation',band.step_change,.0005)
    save(v.reset_index(),'ritz_sensitivity')
    save(mbc,'mbc_orders')
    save(poles,'mbc_refinement')
    import second_rotor as rotor
    rotor.main(root)
    extra_markers('second')
    sec=pd.concat([load('second/'+rotor.tag(div,n,om))for div,n in [(4,4),(8,6)]for om in rotor.angles],ignore_index=True)
    ra=pd.concat([load('second/static_'+str(n)) for n in [4,8]])
    save(ra,'second_flexibility')
    ch('second_static',ra[ra.subdivision==8].error,.001)
    ch('second_projection',pd.read_csv(logs/'second'/'pilot'/'benchmark.csv').freq_error,1e-5)
    ch('second_port',pd.read_csv(logs/'second'/'pilot'/'benchmark.csv').operator_error,.0001)
    keys=['path','ratio','Omega','id']
    secbeam=sec[sec.model==0]
    eq=lambda div,stride:secbeam[(secbeam.subdivision==div)&(secbeam.stride==stride)].set_index(keys).worst
    ch('second_mesh',eq(4,1)/eq(8,1)-1,.001)
    ch('second_step',eq(8,2)/eq(8,1)-1,.0005)
    assert len(eq(8,1))==1536
    pool=sec[(sec.subdivision==4)&(sec.stride==1)&(sec.model>0)]
    out=[];errs=[]
    for path in [1,2]:
        a=pool[pool.path==path]
        b=a.pivot(index=['ratio','Omega','id'],columns='model',values='worst')
        for j in range(1,6):
            g=100*(b[j]/b[5]-1)
            errs.append([path,j,len(g),g.min(),np.median(abs(g)),g.max(),abs(g).max()])
        for r0 in wide.conf['ratios']:
            s=a[a.ratio==r0]
            ref=eq(8,1).xs((path,r0),level=['path','ratio']).groupby(level='id').max()
            for j,lab in enumerate(['first','eight','static','moment','mesh'],1):
                for single in ([False,True]if j in (1,5)else [False]):
                    pred=s[s.model==j].groupby('id')['collective' if single else 'worst'].max()
                    idx=pred.idxmin()
                    out.append([path,r0,lab+('_single' if single else ''),idx,ref.idxmin(),pred[idx],ref[idx],ref.min(),100*(ref[idx]/ref.min()-1),100*(pred[idx]/ref[idx]-1)])
    save(pd.DataFrame(out,columns='path ratio method chosen best estimated realized optimal loss_pct signed_gain_error_pct'.split()),'second_decisions')
    save(pd.DataFrame(errs,columns='path model count min_pct median_abs_pct max_pct max_abs_pct'.split()),'second_errors')
    import periodic_audit as pa
    pa.bc.main(root)
    extra_markers('frequency')
    pa.band(root,ch,save)
    pa.rd.main(root)
    extra_markers('root')
    pa.roots(root,ch,save)
    import second_box as sb
    sb.main(root)
    extra_markers('second_box')
    pa.second_box(root,ch,save)
    import joint as jo
    jo.main(root)
    extra_markers('joint')
    pa.paths(root,ch,save)
    import limits_audit as cap
    cap.limits.main(root)
    extra_markers('limits')
    cap.summarize(root,ch,save)
    import compatibility_audit as ca
    ca.ct.main(root)
    extra_markers('compatibility')
    ca.precision.main(root)
    extra_markers('precision')
    ca.summarize(root,ch,save)
    import screen_audit as sc
    sc.se.main(root)
    extra_markers('screen')
    sc.summarize(root,ch,save)
    import witness_audit as wa
    wa.witness.main(root)
    extra_markers('witness')
    wa.summarize(root,ch,save)
    import ties
    ties.main(root)
    extra_markers('ties')
    ties.summarize(root,ch,save)
    import last_precision as lp
    lp.main(root)
    extra_markers('last_precision')
    lp.summarize(root,ch,save)
    spans=section_integrals(root)
    ch('tip_share_quadrature',spans.relative_delta,1e-9)
    ch('total_compliance_integral',spans.total_delta,1e-9)
    save(spans,'compliance_shares')
    pd.DataFrame(hashes,columns=['job','file','size','sha256','job_seconds']).to_csv(logs/'extension_manifest.csv',index=False)
    checks=pd.DataFrame(check,columns=['test','n','maximum','tolerance','unit','result'])
    save(checks,'extension_checks')
    print('Supplementary review entries',checks.loc[checks.result!='pass','test'].tolist(),flush=True)
    return checks
if __name__=='__main__':summarize(sys.argv[1] if len(sys.argv)>1 else wide.BASE)





