import csv,re,math,collections,sys
from pathlib import Path
from decimal import Decimal as N

I=Path(__file__).resolve().parent
from locations import NUMERICAL as C
def entries(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def need(x,msg):
    if not x:raise ValueError(msg)
def finite(x):
    return x!=''and math.isfinite(float(x))
def blank(x):return not x.strip()
def nan(x):return x.lower()=='nan'
def check_model(d,rows):
    out=[]
    def rule(fields,test,description,token=blank):
        ks=fields.split() if isinstance(fields,str)else fields
        n=0
        for i,r in enumerate(rows):
            val=bool(test(r))
            for k in ks:
                need(token(r[k])==val, (d,i+1,k,val,r[k][:50]))
                n+=int(val)
        if n:out.append([d,'NaN'if token==nan else'blank',len(rows),n,' · '.join(ks),description])
    name=Path(d).name
    if not rows:
        if d.endswith('_points.csv')and d.startswith('results/compatibility/'):
            other=entries(C/d.replace('_points.csv','_decisions.csv'))
            need(len(other)==12 and all(r['kind']in ('0','1')for r in other),d)
            v=other[0]
            b,=[r for r in entries(C/'tables/design_ranges.csv')if r['MW']==v['MW']and r['fraction']==v['kind']and N(r['ratio'])==N(v['ratio'])]
            top=min([N(b['wide_upper'])]+[N(r['gain_upper'])for r in other])
            need(all(N(r['best_lower'])==N(b['wide_lower'])and N(r['best_upper'])==top for r in other),d+' reused optimum')
            need(len(entries(C/d.replace('_points.csv','_cover.csv')))>0,d)
            text='The constant arm and the taper use the bounds in design_ranges. The 12 decisions and their scans share these bounds. Only intermediate paths require new control points.'
        else:
            need(d=='logs/limits/pilot/cap_10_1_107_catalogue.csv',d)
            b,=entries(C/d.replace('_catalogue.csv','_decisions.csv'))
            need(finite(b['lib_low'])and finite(b['lib_high'])and N(b['lib_low'])<=N(b['lib_high'])and not b['nearest_alternative'],d)
            full=entries(C/'results/limits/cap_10_1_107_catalogue.csv')
            need(len(full)>1 and any(finite(x['upper'])for x in full),d)
            text='The small problem evaluates one candidate. The full calculation compares the sizing library.'
        return [[d,'header',0,0,'',text]]
    if name=='bound_trace.csv':
        rule('k_kNm d_kNsm witness',lambda r:r['finished']=='1','The cover is complete. Unfinished rows retain stiffness, damping and the frequency that excludes a candidate.',nan)
        need(all(N(r['area'])==260000 and N(r['lower'])>0 for r in rows if r['finished']=='1'),d)
    if name=='ports_static.csv':
        rule('integral',lambda r:N(r['Omega'])!=0,'The stationary beam integral applies at zero speed. Separate fields give the projections and dynamic quantities at each speed.',nan)
        need(all(finite(r['total'])and finite(r['residual'])for r in rows),d)
    if name=='projection.csv':
        rule('locked threshold spring_star',lambda r:r['case_id']=='8','For two speeds of the 10 MW blade, projectionAudit.m retains the mass, stiffness and frequency and skips three fixed point outputs. These rows contain no spring sign test.',nan)
        need(all(N(r['M'])>0 and N(r['K'])>0 and N(r['bare_Hz'])>0 for r in rows),d)
    if name=='route_candidates.csv':
        rule('predicted',lambda r:r['method']in ('9','11','12'),'Methods 9, 11 and 12 transfer existing settings and have no local prediction. Each is evaluated on the blade without gravity.',nan)
        reevaluate=entries(C/d.replace('route_candidates','route_no_gravity'))
        for r in rows:
            need(any(all(a[j]==r[j]for j in ('method','onset','k_kNm','d_kNsm'))and finite(a['gain'])for a in reevaluate),d+' reevaluation')
    if name=='stationary.csv':
        rule('omega2 peak2',lambda r:r['region']=='1','A single peak supplies only one frequency and value. The paired branch supplies both.',nan)
        need(all(finite(r['omega1'])and finite(r['peak1'])for r in rows),d)
    if d.startswith('cross_results/') and name=='points.csv':
        rule('original_lower original_upper original_evals',lambda r:r['checked']=='0','Two search orders are paired at the two controlling corners of the single grid retuning problem. The scans of all corners are in observations/scans.')
        need(all(N(r['screened_evals'])>0 and N(r['search_evals'])>0 and N(r['upper'])>=N(r['lower'])>0 for r in rows),d)
    if name=='periodic.csv':
        rule('omega sector point_um_N mbc_um_N relative_difference',lambda r:r['frequency_checked']=='0','The periodic check at this speed has no specified common carrier for comparison.')
        rule('mode_change',lambda r:int(r['retained'])==12,'The first truncation order has no preceding order.')
        need(all(finite(r['rho'])for r in rows),d)
    elif name in ('checks.csv','convergence.csv') and 'controlling'in rows[0]:
        rule('sector omega reference_um_N mbc_um_N rel_gain_change',lambda r:r['controlling']=='0','Only the controlling case records the witness frequency, input sector and gain at that point.')
        rule('mode_change',lambda r:int(r['retained'])==12,'The first order has no reference order.')
    elif name=='periodic_steps.csv':
        rule('mode_diff',lambda r:int(r['retained'])==12,'The first order has no reference order.')
    elif name.endswith('_actions.csv') or name=='target_candidates.csv':
        rule('kept_lower kept_upper',lambda r:r['excluded']=='1','The lower bound excludes this candidate from the retained scan.')
        need(all(r['chosen']=='0'and r['calls']=='0'for r in rows if r['excluded']=='1'),d)
    elif name.endswith('_rectangles.csv'):
        rule('k d trial_peak',lambda r:r['ok']=='1','The cover is complete and requires no further candidate.')
    elif name.endswith('_catalogue.csv')or name=='discrete_witnesses.csv':
        rule('upper',lambda r:r['ref']=='0','The lower bound excludes this library entry before the band maximum is bounded above.')
        tables=collections.defaultdict(list)
        for r in rows:tables[tuple(r.get(n)for n in ('MW','fraction','ratio'))].append(r)
        for catalog in tables.values():
            used=[N(r['upper'])for r in catalog if r['upper']]
            need(used and all(N(r['lower'])>=min(used)for r in catalog if r['ref']=='0'),d+' catalogue screening')
    elif name in ('covers.csv','exclusions.csv'):
        rule('k_kNm d_kNsm',lambda r:r['complete']=='1','The cover is complete and requires no further control point.')
    elif name.endswith('_checks.csv')and 'compatibility'in rows[0]:
        rule('compatibility',lambda r:r['kind']!='0','The equivalence residual applies to the constant offset. Rank and port errors are checked separately.')
    elif name=='port_matrix_checks.csv':
        rule('identity',lambda r:r['kind']!='0','Only the corresponding reference path uses the matrix identity.')
    elif name=='calibration.csv':
        rule('phase_rank',lambda r:r['calibration']=='frozen','The geometry is held fixed without solving the phase conditions again.')
    elif 'rejected_by'in rows[0]:
        rule('rejected_by',lambda r:r['eligible']=='1','An eligible design has no reason for rejection.')
    elif 'old_at_feasible_min_pct'in rows[0]:
        rule('old_at_feasible_min_pct',lambda r:r['policy']!='nominal','Only the nominal design row compares its response at the new error half width.')
    elif name=='candidates.csv'and 's_upper'in rows[0]:
        rule('s_upper',lambda r:r['reachable']=='0','No attainable upper bound on the share exists for this candidate.')
    elif name=='candidates.csv'and 'scale_upper'in rows[0]:
        rule('scale_upper',lambda r:r['allowed']=='0','The candidate fails the criterion and has no upper scale factor.')
    elif name=='sign_cases.csv':
        rule('max_chord_fraction max_angle_deg physical_if_closed',lambda r:r['closed']=='0','Sign patterns that fail closure do not enter the checks on closed configurations.')
    elif name=='branch.csv':
        rule('join_mixed',lambda r:r['index']=='0'or d=='continuum_results/pilot/branch.csv','The first interval has no predecessor. The reduced calculation checks two nonadjacent end intervals.')
    elif name=='attempts.csv':
        rule('e0 e1 e2 e3 residual phase_error port_rank jac_rank calls gap min_arm max_fraction max_angle',lambda r:r['status']=='start_geometry','The starting geometry failed the screen before the matching equations were solved. Its starting point is retained.')
    elif name in ('moments.csv','modules.csv'):
        rule('protected_static_row protected_moment_block',lambda r:r['directions']=='none','A purely modal basis includes no static direction and therefore no associated protected row or block.')
    elif name=='trials.csv'and 'gap'in rows[0]:
        rule('gap',lambda r:r['vertices']=='1','One corner already determines the point test. No separation across all corners is calculated.')
    elif name=='reference.csv':
        rule('relative_reference',lambda r:r['mode']=='absent','No common load reference instrument is present.')
    elif name=='summary.csv' and 'matched_pure_modes'in rows[0]:
        rule('matched_pure_modes lower higher ties unique_lower unique_higher',lambda r:r['variant']not in ('T','C','B','TC','TB','CB','TCB'),'Only seven specified enriched bases have pure modal controls of equal dimension.')
    elif name.endswith('_cross.csv')or name=='path_switch.csv':
        rule('uniform_min lo0 hi0 omega0 lo1 hi1 omega1',lambda r:r['trials']!='0','A row excluding an interval by its upper bound has no endpoint lower bound.')
        rule('uniform_max',lambda r:r['trials']=='0','The lower bound at a witness requires no exclusion bound over the interval.')
    elif d=='continuum_results/pilot/summary.csv':
        rule('min_join',lambda r:r['mode']=='pilot','The two end intervals of the reduced problem are nonadjacent.')
    elif d=='logs/limits/pilot/cap_10_1_107_decisions.csv':
        rule('nearest_alternative',lambda r:True,'A single candidate has no alternative for comparison.')
    elif d=='paper_tables/sources.csv':
        rule('rows',lambda r:r['source']=='config/study.json','A JSON configuration has no CSV row count.')
    elif d=='paper_tables/Table_S11.csv':
        rule('Lower',lambda r:r['Loads']=='None' or int(r['Modes'])!=24,'The dimension count applies only to the specified comparison bases.')
    elif d=='paper_tables/Table_S12.csv':
        rule(['Tighter bounds\n(%)'],lambda r: not (r['Rule']=='Share'and len(r['$k$\n(kN/m)'].partition('.')[2])==4),'The refined reference is given only for the four digit command at the critical share.')
    elif d=='scale_results/applied.csv':
        rule('share',lambda r:r['method'] in ('24','25'),'The physical load multiplier cases use no share parameter.')
    elif d=='scale_results/envelope.csv':
        rule('excluded_after excluded_before',lambda r:r['region']=='all','The whole axis is feasible. There is no excluded interval.')
    elif d=='sharpen_results/pilot/constraints.csv':
        rule('direct difference direct_residual direct_symmetry',lambda r:r['route']=='1','Only P is evaluated point by point from the original equations in the reduced calculation. The fields for Q carry no error estimate.')
    elif d=='static_check/mode.csv':
        rule('max_prior_relative',lambda r:r['order']=='8','The initial order has no preceding result.')
    elif d=='tables/band_decisions.csv':
        rule('grid_loss_upper_pct interpolated',lambda r:r['method']=='0'or(r['method']=='10'and N(r['fraction'])==-1),'No interpolated counterpart exists. The bounds on the band peak remain available.')
    elif d=='tables/capacity.csv':
        rule('gain loss_pct',lambda r:r['feasible']=='0','No size satisfies the capacity limits. The feasibility flag retains this outcome.')
    elif d=='tables/route_decisions.csv':
        rule('periodic gravity_vs_coarse_pct periodic_loss_pct',lambda r:round(float(r['onset']),5)not in (-1,.75,.90,.95,.98),'Five additional starts use periodic gravity. Other static comparisons carry no periodic result.')
    return out
def inspect():

    from locations import HERE, SOURCE
    archive=C==SOURCE
    out=[]
    fields=lines=empty=invalid=0
    token=re.compile(r'(?i)^[+-]?(?:nan|inf(?:inity)?|1\.#[isq][^ ]*)$')
    for r in entries(HERE/'layout.csv'):
        d=r['path']
        if not d.endswith('.csv'):continue
        if archive and d.startswith('logs/'):continue
        n=b=z=0
        with (C/d).open(encoding='utf-8-sig',newline='') as f:
            stream=csv.reader(f,strict=True)
            header=next(stream)
            width=len(header)
            need(width and len(set(header))==width,(d,header))
            for n,row in enumerate(stream,1):
                need(len(row)==width,(d,n,'width'))
                b+=sum(not v.strip() for v in row)
                z+=sum(1 for v in row if v and v[0] in 'nNiI+-1' and token.fullmatch(v.strip()))
        lines+=n
        fields+=width*n
        empty+=b
        invalid+=z
        if n and not b and not z:continue
        t=check_model(d,entries(C/d))
        need(t and sum(k[3] for k in t if k[1]=='NaN')==z and
             sum(k[3] for k in t if k[1]=='blank')==b,(d,b,z,t))
        out.extend(t)
    print('Rows, fields, conditional blanks, conditional NaN and checks',lines,fields,empty,invalid,len(out))
    need(len(out)==(415 if archive else 428),'Unexpected conditional fields')
    return out
