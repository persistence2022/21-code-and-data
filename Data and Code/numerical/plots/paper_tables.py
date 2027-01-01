from decimal import Decimal as D,ROUND_FLOOR as DOWN,ROUND_CEILING as UP,localcontext
from pathlib import Path
import sys,os,io,argparse,json,csv,hashlib
root=Path(__file__).resolve().parents[1]
def dec(x):return x if isinstance(x,D)else D(str(x))
def fmt(x,n=4,rd=None):
    y=dec(x)
    t=y.quantize(D('1e-'+str(n)),rounding=rd)
    if y and not t:

        return sci(y)
    return str(t) if y!=0 else '0'
def sci(x,n=4):
    v=dec(x)
    if not v:return '0'
    a,p=format(v,'.%de'%n).split('e')
    return '$'+a+r'\times 10^{'+str(int(p))+'}$'
def pair(lo,hi,n=4):
    if dec(lo)>dec(hi):raise ArithmeticError((lo,hi))
    return '['+fmt(lo,n,DOWN)+', '+fmt(hi,n,UP)+']'
def loss(q,n=4):
    return pair((dec(q['lower'])-1)*100,(dec(q['upper'])-1)*100,n)
def coded(rows):
    f=io.StringIO()
    w=csv.writer(f,lineterminator='\n');w.writerows(rows)
    return f.getvalue().encode('utf-8-sig')
def build(home,w,partial=False):
    output={};pages=[];sources=[]
    def get(path):
        full=path+'.csv'
        parent=w if full.split('/')[0]in ('resolution_results','decision_checks','decision_windows','transition',
                             'postanalysis','family_results','threshold_results','moment_results','static_check',
                             'setpoint_results','sharpen_results','implementation_results','error_results','radius_results','mesh_results','reserve_results','border_results','peak_results','coupling_results','cross_results')else home
        blob=(parent/full).read_bytes()
        r=list(csv.DictReader(io.StringIO(blob.decode('utf-8-sig'))))
        if not r:raise ValueError(full)
        sources.append((full,len(r),hashlib.sha256(blob).hexdigest()))
        return r
    with (root.parent/'Captions.csv').open(encoding='utf-8-sig',newline='') as stream:
        labels={r['Number']:r['Caption'].removeprefix('Table '+r['Number']+' ').split('. Note. ',1)
                for r in csv.DictReader(stream) if r['Kind']=='Table'}
    def tab(num,sec,columns,widths,data,align=1):
        title,remark=labels[num]
        assert len(columns)==len(widths)and sum(widths)==170 and all(len(row)==len(columns)for row in data)
        pages.append(dict(id=num,section=sec,title=title,headers=columns,widths=widths,data=data,
                          note=remark,right=align,origins=list(dict.fromkeys(sources))))
        output['Table_'+num+'.csv']=coded([columns]+data)
        sources.clear()
    rotor=get('results/rotors')
    settings=json.loads((home/'config/study.json'if (home/'config/study.json').exists()else root/'config/study.json').read_text('utf-8'))['model']
    sources.append(('config/study.json','',hashlib.sha256((root/'config/study.json').read_bytes()).hexdigest()))
    physical=[]
    for k,desc,unit,scale,n in [('span','Blade span','m',1,1),('total','Integrated blade mass','kg',1,4),
            ('M','Generalized mass','kg',1,4),('K','Generalized stiffness','kN/m',1000,4),('blade_Hz','First bending frequency','Hz',1,4),
            ('MT','Tower mass parameter','kg',1,4),('KT','Tower stiffness','MN/m',1000000,5),('CT','Tower damping','kN s/m',1000,4),
            ('mi','Inertance scale','t',1000,4),('mc','Cable mass coefficient','kg',1,4),('kc','Cable stiffness','kN/m',1000,4)]:
        physical.append([desc,unit,*[fmt(dec(r[k])/scale,n) for r in rotor]])
    physical.extend([['Carrier interval','rad/s','5 to 9','4.4521 to 8.0138'],['Rotor speeds','rad/s or rpm','0.75, 1.00, 1.27 rad/s','6, 7.8, 9.6 rpm']])
    tab('1','2.1',['Quantity','Unit','5 MW','10 MW'],[57,29,44,40],physical,2)
    locked='anchor_results/locked/refined/'
    a=get(locked+'geometry')
    P,Q=[sorted([r for r in a if r['profile']==str(i)],key=lambda z:int(z['node']))for i in range(2)]
    pts=[]
    for p,q in zip(P,Q,strict=True):
        assert p['x_m']==q['x_m']
        pts.append([{'0':'Root','7':'Tip'}.get(p['node'],p['node']),fmt(p['x_m']),fmt(p['e_m'],6),fmt(q['e_m'],6),
                    fmt(p['fy'],6),fmt(q['fy'],6),fmt(p['M_m'],6),fmt(q['M_m'],6)])
    tab('2','4.1',['Point','$x$\n(m)','P offset\n(m)','Q offset\n(m)','P force\n(1)','Q force\n(1)','P arm\n(m)','Q arm\n(m)'],[16,21,22,22,23,23,21,22],pts)
    pv=[]
    for code,which,n,H in [('primary','Free angle',384,6),('refined','Free angle',576,8),('locked/primary','Fixed ends',384,6),
                             ('locked/refined','Fixed ends',576,8),('discrete/refined','Discrete',576,8)]:
        folder='anchor_results/'+code+'/'
        a=get(folder+'match')[0];opt=get(folder+'optimum');u=opt[-1]
        assert u['owner']=='2'
        st=get(folder+'static')
        A=max(abs(dec(st[0][k])/dec(st[1][k])-1)for k in ('beta','Caa','Cta'))
        pv.append([which,str(n),str(H),sci(A),fmt(u['k_kNm']),fmt(u['d_kNsm']),loss(u)])
    tab('3','4.3.1',['Constraint','Elements','$H$','Largest\nmismatch','$k$\n(kN/m)','$d$\n(kN s/m)','Joint excess\n(%)'],[24,20,9,33,22,23,39],pv,1)
    if not partial:
        sr=get('threshold_results/sensitivity')
        check=[]
        for r in sr:
            check.append([fmt(r['amplitude_m'],2),r['n_el'],r['H'],'Frozen'if r['geometry']=='fixed'else'Refit',
              sci(r['rel_beta']),pair(r['lower_pct'],r['upper_pct'],5),pair(r['retained_low_pct'],r['retained_high_pct'],5)])
        tab('4','4.4',['$a$\n(m)','Elements','$H$','Path','Modal\nmismatch','Optimized\n(%)','Retained\n(%)'],[19,19,8,17,31,38,38],check,4)
    ref=get('resolution_results/readout/12/reference')
    switch=get('resolution_results/readout/12/switch')[0]
    sit=[]
    for u in ref:
        st='Independent'if u['mode']=='separate'else 'Absent' if u['mode']=='absent'else'Same load'
        referr=fmt(dec(u['relative_reference'])*100,2)if u['relative_reference'] else 'N/A'
        sit.append([st,referr,fmt(u['position_m']),u['larger'],fmt(u['strict_half_nm_N'],4),fmt(u['at_old_position_nm_N'],4)])
    tab('5','6.1.2',['Reference','Error (%)','Station (m)','Larger','Best (nm/N)','Fixed (nm/N)'],[30,23,26,22,33,36],sit,1)
    if not partial:
        coarse=get('radius_results/cases')
        fine=get('mesh_results/cases')
        adjusted=get('border_results/cases')
        cross=get('cross_results/comparison')
        settings=[]
        for c in coarse:
            if c['policy']!='retuned'or c['route']!='0':continue
            tag=c['case']
            tension=get('radius_results/'+tag+'/reassembled')
            force=fmt(dec(tension[0]['tension_N'])/1000)
            rows=[r for r in adjusted if r['case']==tag]
            q,v=rows
            test=[r for r in fine if r['case']==tag]
            assert [r['determination']for r in test]==['exceeds','pass']
            assert all(r['domain_out_ppm']==c['shared_excluded_ppm'] and r['pass_ppm']==q['pass_ppm']for r in rows)
            assert all(all(dec(u[b])==dec(c[b])for b in ('k_kNm','d_kNsm'))for u in rows+test)
            keep_high=max([dec(x['effective_high_pct'])for x in rows]+[dec(h['upper_pct'])for h in coarse
                                                   if h['case']==tag and h['policy']=='retuned'])
            settings.append([force,'Fixed',fmt(c['k_kNm']),fmt(c['d_kNsm']),
                             q['pass_ppm'],q['fixed_out_ppm'],fmt(keep_high,6,UP)])
            for name,word in [('coarse','576'),('fine','768'),('joint','Joint')]:
                t,=[h for h in cross if h['case']==tag and h['policy']==name]
                assert t['integer_resolved']=='1' and t['fixed']==q['pass_ppm']
                hi=dec('.1')+dec(t['upper_minus_cap_ppm'])/10000
                settings.append([force,word,fmt(t['k_kNm']),fmt(t['d_kNsm']),
                                 t['feasible_ppm'],t['excluded_ppm'],fmt(hi,6,UP)])
        tab('6','6.6',['Tension\n(kN)','Model or\nrule','$k$\n(kN/m)','$d$\n(kN s/m)','Pass\n(ppm)','Fail\n(ppm)','Excess\nupper (%)'],
            [22,25,25,26,21,21,30],settings,0)
    obs=get('postanalysis/tables/contacts')
    data=[]
    for u in obs:
        if u['stage']!='primary':continue
        data.append([dict(apex='Apex',stations='Stations',turn='Late turn')[u['case']],
                     dict(common='Shared',separate='Independent',reported='Reported')[u['method']],
                     fmt(u['critical_pct']),fmt(u['guided_R_nmN']),fmt(u['straight_R_nmN']),
                     '['+u['shared_low_pct']+', '+u['shared_high_pct']+']'])
    tab('S1','S1.2',['Turn','Readings','Error (%)','Guided\n(nm/N)','Straight\n(nm/N)','Joint loss (%)'],[24,31,22,25,25,43],data,2)
    bt=get('postanalysis/tables/selected_bounds')
    def select(path):
        z=next(t for t in bt if t['selected']==path)
        return '['+z['shared_low_pct']+', '+z['shared_high_pct']+']'
    data=[]
    for tag,model in [('Span','exact_control/integral'),('Fixed section','exact_control/length'),('Stiffness','length_effect/stiffness'),
                 ('Mass','length_effect/mass'),('Restored','length_effect/area')]:
        row=[tag]
        for lab in ['15','30','45','60']:
            base=model
            if lab=='60' and tag in ['Fixed section','Stiffness']:
                base='length_effect/tight_'+('length'if tag=='Fixed section'else'stiffness')
            row.append(select(base+'/'+lab))
        data.append(row)
    tab('S2','S2.2',['Coefficients','0.15 m','0.30 m','0.45 m','0.60 m'],[26,36,36,36,36],data)

    proof=get('family_results/inclusion/summary')
    replay=get('family_results/replay/integer_replay')
    data=[]
    for u in proof:
        k=u['metric'];q=[r for r in replay if r['metric']==k]
        data.append([k.capitalize(),'Interval',u['slabs'],fmt(u['contraction'],6,UP),fmt(u['ratio'],6,UP),
             fmt(u['min_margin'],7,DOWN),pair(u['inertia_low'],u['inertia_high'],5)])
        data.append([k.capitalize(),'Integer',str(len(q)),fmt(max(dec(r['lipschitz_upper'])for r in q),6,UP),
              fmt(max(dec(r['image_ratio_upper'])for r in q),6,UP),fmt(min(dec(r['overlap_lower'])for r in q),7,DOWN),
              pair(min(dec(r['moment_slope_lower'])for r in q),max(dec(r['moment_slope_upper'])for r in q),5)])
    tab('S3','S3.1',['Matching','Arithmetic','Slabs','Contraction','Image ratio','Join','Moment per m'],[23,23,13,24,22,23,42],data,2)
    preload=get('resolution_results/preload/preload')
    data=[]
    for u in preload:
        data.append([fmt(dec(u['tension_N'])/1000),str(int(u['div'])*48),
                 *[fmt(dec(u[k+'_signed_pct'])*10000)for k in ('beta','Caa','Cta')],
                 pair(u['preset_low_pct'],u['preset_high_pct']),pair(u['joint_low_pct'],u['joint_high_pct'])])
    tab('S4','S3.2',['Force\n(kN)','Elements','$\\beta$\n(ppm)','$A$\n(ppm)','$R$\n(ppm)','Retained (%)','Optimized (%)'],[18,18,20,20,18,38,38],data)
    pol=get('anchor_results/policy/designs')
    data=[]
    for u in pol:
        if dec(u['eps_pct']) not in (D(0),D(1),D(5)):continue
        data.append([{'all':'All','integral':'Nominal','length':'Real length'}[u['goal']],u['required'].replace(' ', ', '),fmt(u['eps_pct'],1),
                     fmt(u['position_m']),fmt(u['half_gap_nmN'],5),sci(u['crosscheck_nmN'])])
    tab('S5','S4.2',['Design rule','Pairs (cm)','Force (%)','Station (m)','Limit (nm/N)','Check (nm/N)'],[27,34,20,24,30,35],data,2)
    q=get('resolution_results/verification/witness_summary')
    op=get('resolution_results/tests/operators/operator_tests')
    data=[]
    for u in op:
        data.append([str(int(u['div'])*48),u['H'],fmt(u['Omega'],2),u['r'],fmt(u['direct_s']),fmt(u['iterative_s']),
                    fmt(dec(u['direct_s'])/dec(u['iterative_s']),2),sci(u['relative_gain']),sci(u['residual'])])
    tab('S6','S5.2',['Elements','$H$',r'$\Omega$'+'\n(rad/s)','Block','Direct\n(s)','Iterative\n(s)','Ratio','Gain error','Residual'],[18.5,7,15.5,13,17,17,14,34,34],data)
    tr=get('transition/full/ranking')
    data=[]
    for r in tr:
        if r['route']!='0' or dec(r['speed']) not in (D('1.0425'),D('1.050625')):continue
        pair2=[r,next(row for row in tr if row['route']=='1'and all(r[k]==row[k]for k in ('n_el','H','speed')))]
        data.append([r['n_el'],r['H'],r['speed'],
                     *[pair(u['upper_minus_collective_low'],u['upper_minus_collective_high'],5) for u in pair2],
                     fmt(min(dec(u['margin'])for u in pair2),5,DOWN)])
    tab('S7','S5.3',['Elements','$H$',r'$\Omega$'+'\n(rad/s)','P difference\n(μm/N)','Q difference\n(μm/N)','Lead\n(μm/N)'],[20,11,23,46,46,24],data)
    q=get('tables/port_summary')
    data=[]
    for u in q:
        data.append([u['model'],u['method'].replace('Full, gravity off','Full without gravity'),u['within'],u['above'],
              pair(u['max_lower'],u['max_upper']),u['calls'],u['min_calls']+' to '+u['max_calls']])
    tab('S8','S6.3',['ID','Selection model','Met','Missed','Worst loss (%)','Calls','Per task'],[12,48,11,17,39,17,26],data,2)
    q=get('tables/design_ranges')
    data=[]
    for u in q:
        if u['fraction']!='1':continue
        data.append([u['MW'],fmt(u['ratio'],2),fmt(u['wide_k']),pair(u['range_low'],u['range_high']),
                     pair(u['spacing_low'],u['spacing_high']),pair(u['total_low'],u['total_high'])])
    tab('S9','S7.3',['MW','Ratio','Spring (kN/m)','Range (%)','Spacing (%)','Combined (%)'],[13,15,32,36,36,38],data)
    q=get('tables/compromise')
    data=[]
    for u in q:
        if abs(dec(u['ratio'])-D('1.07'))>D('1e-10'):continue
        data.append([{'0':'Taper','0.5':'Midpoint','1':'Constant'}[u['fraction']],
                     {'tip':'Tip','beam':'Beam','root':'Support','compromise':'Balanced'}[u['criterion']],
                     u['chosen'],fmt(u['tip']),fmt(u['root']),fmt(u['beam']),fmt(u['max_loss_pct'])])
    tab('S10','S10',['Offset','Selection','ID','Tip (μm/N)','Support (m)','Beam (m)','Worst (%)'],[22,24,12,27,29,27,29],data,2)
    if not partial:
        moment=get('moment_results/full/summary')
        rows=[]
        for r in moment:
            paired=r['lower']!=''
            rows.append([r['modes'],r['directions'].replace('none','None'),r['width'],
                         *[sci(r[v]) for v in ['max_static_CC','max_static_TC','max_moment_TC','max_point_error']],
                         r['unique_lower'] if paired else ''])
        tab('S11','S11.2',['Modes','Loads','Size','Static\nCC','Static\nTC','Moment\nTC','Gain error','Lower'],[14,14,11,29,29,29,29,15],rows,2)
    if not partial:


        initial=get('setpoint_results/cases')
        sharpened=get('sharpen_results/cases')
        rows=[];shares=[]
        for r in sharpened:
            group=[v for v in initial if v['case']==r['case']]
            tension=get('setpoint_results/'+r['case']+'/reassembled')
            force=fmt(dec(tension[0]['tension_N'])/1000)
            shares.append(fmt(100*dec(r['share']),4,UP)+'%')
            for method,rule,operation in [('22','Cap','q4'),('23','Share','q4'),
                                          ('23','Share','q1'),('23','Share','q0')]:
                v,=[m for m in group if m['source_method']==method and m['operation']==operation]
                desc=v['criterion']
                prior=pair(v[desc+'_low_pct'],v[desc+'_high_pct'],6 if operation=='q4'else 4)
                other=''
                if method=='23'and operation=='q4':
                    assert all(r[n]==v[n]for n in ('k_kNm','d_kNsm'))
                    assert prior==pair(r['before_low_pct'],r['before_high_pct'],6)
                    other=pair(r['after_low_pct'],r['after_high_pct'],6)
                rows.append([force,rule,v['k_kNm'],v['d_kNsm'],prior,other])
        tab('S12','S16.3',['Tension\n(kN)','Rule','$k$\n(kN/m)','$d$\n(kN s/m)','Initial bounds\n(%)','Tighter bounds\n(%)'],
           [18,16,20,22,47,47],rows,2)


        info=get('implementation_results/cases');gap_rows=[];across=[]
        for g in sharpened:
            tag=g['case']
            choices=[x for x in info if x['case']==tag and x['role']=='2'and x['group']=='all']
            saved,=[x for x in choices if x['command']=='known']
            common,=[x for x in choices if x['command']=='common']
            assert saved['robust_lower_pct']==common['robust_lower_pct']
            assert common['cover_complete']=='1'and saved['status']=='pass'
            a,b=map(dec,[common['robust_lower_pct'],common['robust_upper_pct']])
            used=dec(saved['high_pct'])
            assert 0<used<=dec('.1')<a<=b
            points=get('implementation_results/'+tag+'/constraints')
            assert len(points)==2
            den=get('peak_results/'+tag+'/denominators')
            tension=get('setpoint_results/'+tag+'/reassembled')
            assert den[0]['path']=='0'and dec(den[0]['low'])>dec(den[1]['high'])
            assert [(int(p['route']),int(p['sector']),dec(p['Omega']))for p in points]==[(0,3,dec('1.27')),(1,1,dec('.75'))]
            k=fmt(dec(tension[0]['tension_N'])/1000)
            gap_rows.append([k,*[fmt(h['omega'],5)for h in points],pair(a,b,5),fmt(used,5,UP),
                             fmt(10000*(a-used),4,DOWN),fmt((a-used)*dec(den[0]['low'])/100,5,DOWN)])
            across.append((used,a))


        low=max(a for a,b in across);high=min(b for a,b in across)
        start=fmt(low,5,UP);end=fmt(high,5,DOWN)
        assert low<=dec(start)<dec(end)<high
        tab('S13','S16.3',['Tension\n(kN)','P carrier\n(rad/s)','Q carrier\n(rad/s)','Shared minimum\n(%)','Separate\nupper (%)',
             'Gap floor\n(ppm)','Gain saved\n(μm/N)'],[18,20,20,40,24,22,26],gap_rows,0)
        rows=[]
        for role,part in [('Separate','separate'),('Original','nominal'),('Retuned','retuned'),('Transfer','mesh')]:
            main=coarse if part!='mesh'else fine
            sel=[q for q in main if q.get('policy',part)==part]
            assert len(sel)==6 and all(r['unique']=='1'for r in sel)
            total=0;mx=[];norms=[];decay=[];caps=[]
            for tag in dict.fromkeys(r['case']for r in sel):
                root0={'mesh':'mesh_results','separate':'error_results'}.get(part,'radius_results')+'/'+tag+'/'
                def logs(name):
                    return [v for v in get(root0+name)if 'policy'not in v or int(v['policy'])==int(part=='retuned')]
                spans=logs('slabs');q=logs('metric')
                total+=len(spans)
                mx.extend(dec(x['increment'])*1000000 for x in spans)
                norms.extend(dec(x['metric_low'])for x in q)
                decay.extend(dec(x['decay'])for x in q)
                caps.extend(dec(x['rho_ceiling'])for x in q)
            assert len(caps)==36 and min(norms)>0 and min(decay)>0 and max(caps)<1
            rows.append([role,str(total),fmt(max(mx),4,UP),fmt(min(dec(x['factor'])for x in sel),4,DOWN),
                         fmt(min(norms),4,DOWN),fmt(min(decay),4,DOWN),fmt(max(caps),7,UP)])
        tab('S14','S16.6.2',['Policy','Slabs','Remainder\n(pm/N)','Gap ratio','Metric\nfloor','Decay\nfloor','Multiplier\nceiling'],
            [28,16,28,22,21,23,32],rows,1)
    if not partial:
        comp=get('coupling_results/formal/summary')
        groups={}
        for r in comp:
            key=(r['case'],r['group'])
            col=groups.setdefault(key,{})
            assert r['rule'] not in col and dec(r['least'])>=dec(r['guarded'])
            col[r['rule']]=r
        rows=[]
        for (name,group),subs in groups.items():
            r=subs['slope']
            force={'0':'0','100':'26.3894','500':'131.9469'}[name.split('load')[-1]]
            assert len(subs)==4 and len({(s['n_el'],s['H'],s['target'],s['ppm']) for s in subs.values()})==1
            counts=[subs[opt]['boxes']for opt in ['single','equal','slope','envelope']]
            rows.append([force,r['n_el'],r['ppm'],fmt((dec(r['target'])-1)*1000000),*counts])
        assert len(rows)==9
        tab('S15','S16.9.4',['Tension\n(kN)','Elements','Radius\n(ppm)','Target\n(ppm)','Single','Equal','Slope','Envelope'],
            [24,21,20,24,19,19,19,24],rows,0)
    output['study_tables.json']=(json.dumps(pages,indent=1,ensure_ascii=False)+'\n').encode()
    output['sources.csv']=coded([['table','section','source','rows','sha256']]+[
        [p['id'],p['section'],*v]for p in pages for v in p['origins']])
    return output
def execute():
    pa=argparse.ArgumentParser()
    g=pa.add_mutually_exclusive_group(required=True)
    g.add_argument('--archive',action='store_true')
    g.add_argument('--work',type=Path)
    pa.add_argument('--pilot',action='store_true',help='Checks existing tables before the additional mesh study is available')
    pa.add_argument('--check-only',action='store_true',help='Compare generated tables to this run without overwriting')
    a=pa.parse_args()
    home=root if a.archive else (a.work/'run').resolve();w=root if a.archive else a.work.resolve()
    if not a.archive and (w.is_relative_to(root) or root.is_relative_to(w)):raise ValueError('Use a separate work directory')
    with localcontext()as ctx:
        ctx.prec=60
        docs=build(home,w,a.pilot)
        folder=w/('table_pilot'if a.pilot else'paper_tables')
        if not a.archive and not a.check_only:folder.mkdir(exist_ok=True)
        for k,v in docs.items():
            if not a.archive and not a.check_only:(folder/k).write_bytes(v)
            if (folder/k).read_bytes()!=v:raise ArithmeticError(k)
        print('Study tables',len(docs)-2,'checked at',folder)
if __name__=='__main__':execute()
