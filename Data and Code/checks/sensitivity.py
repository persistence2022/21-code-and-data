import csv
import math
import sys
from fractions import Fraction
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parents[1]


def need(value, name):
    if not value:
        raise ArithmeticError(name)


def read(file):
    with file.open('r', encoding='utf-8-sig', newline='') as stream:
        rows = list(csv.DictReader(stream, strict=True))
    need(rows and all(None not in r and None not in r.values() for r in rows), file)
    return rows


def close(a, b, tol=5.e-10):
    return math.isclose(float(a), float(b), rel_tol=tol, abs_tol=tol)


def curvature(path):
    rows = read(path / 'contact.csv')
    expected = {(m, g, s) for g in ('apex', 'stations', 'turn')
                for m in ('384', '576') for s in
                (('common', 'reported', 'separate') if m == '384' else ('common',))}
    need(len(rows) == 12 and {(r['elements'],r['layout'],r['protocol']) for r in rows}
         == expected, 'Contact coverage')
    for r in rows:
        need(0 <= float(r['max_relative_difference']) < 1.e-9 and
             abs(float(r['change_pp'])) < 1.e-8 and
             close(r['reference_pct'], r['reconstructed_pct'], 1.e-8) and
             float(r['gap_below']) < 0 < float(r['gap_above']), 'Contact brackets')
    rows = read(path / 'quadrature.csv')
    need(len(rows)==32, 'Quadrature coverage')
    for row in rows:
        kind = row['quantity']
        limit = 2.e-11 if kind in ('M','K','S','G','H') else 2.e-4
        need(0 <= float(row['relative_difference']) < limit, kind)
        if row['comparison']=='rule':
            need(abs(float(row['eight_Hz'])/float(row['six_Hz'])-1) < 7.5e-7, 'Rule change')
    sw, pk = [read(path / f) for f in ['switch.csv','peaks.csv']]
    need(len(sw)==192 and len(pk)==12, 'Frequency count')
    for row in sw:
        p, q, a, b = (float(row[k]) for k in ['P_gap','Q_gap','self','cross'])
        need(p > 0 > q and a > 0 > b and close(p-q,a+b), 'Load or contribution')
    for row in pk:
        p, q, a, b = (float(row[k]) for k in ['P','Q','self','cross'])
        need(close(p-q,a+b), 'Peak decomposition')
    for name in ('curvature','matched'):
        for m in ['24','48','96']:
            part = [r for r in sw+pk if r['calibration']==name and r['modes']==m]
            need(len(part)==34, 'Contrast count')
            if m=='96':
                gap=max(float(r['max_abs_um_N']) for r in part)
                need(gap < 5.e-5, 'Contrast precision')
    print('Curvature and quadrature calculations, 12 contacts and 204 response comparisons')


def calibration(path):
    refs = read(path / 'references.csv')
    choices = read(path / 'decisions.csv')
    radii = read(path / 'radii.csv')
    need([len(z) for z in [refs,choices,radii]]==[6,12,3], 'Calibration coverage')
    for label, ppm in zip(['0','100','500'],[921,922,927]):
        case = 'n576_H8_load'+label
        root = path/case/'joint'
        entry, = [z for z in radii if z['case']==case]
        need(int(entry['pass_ppm'])==ppm and int(entry['fail_ppm'])==ppm+1,'Joint integers')
        rule = [x for x in choices if x['case']==case]
        need(len(rule)==4 and len({(x['k_kNm'], x['d_kNsm']) for x in rule})==1,'Joint command')
        base=read(HERE/'numerical/cross_results'/case/'joint/trials.csv')[-1]
        need(all(int(x['ppm'])==ppm and all(close(x[k],base[k]) for k in ['k_kNm','d_kNsm'])
                 for x in rule), 'Same delivered setting')
        for g in ('C','F'):
            result = root/g
            ref, = [x for x in refs if x['case']==case and x['grid']==g]
            lo,hi,q = (Fraction(ref[k]) for k in ['lower_P','upper_P','upper_Q'])
            need(q < lo <= hi, 'Reference ranking')
            lines = read(result/'channels.csv')
            need(len(lines)==72 and all(float(x['lo'])<=float(x['hi']) for x in lines), 'Channel search')
            ceilings = read(result/'metric.csv')
            need(len(ceilings)==12 and max(float(x['rho_ceiling']) for x in ceilings)<1, 'Periodic metric')
            cells = read(result/'slabs.csv')
            for i,om,j in product([0,1],[.75,1.,1.27],[1,2,3]):
                spans = sorted((Fraction(x['left']),Fraction(x['right'])) for x in cells
                               if int(x['route'])==i and float(x['Omega'])==om and int(x['sector'])==j)
                end = 5
                for a,b in spans:
                    need(a==end and b>a, 'Band cover')
                    end=b
                need(end==9, 'Band endpoint')
            corners=read(result/'corners.csv')
            for i in [0,1]:
                z, = [x for x in rule if x['grid']==g and int(x['route'])==i]
                need((int(z['u']),int(z['v']))==((-1,1) if i==0 else (1,-1)), 'Corner signs')
                need(Fraction(z['gap'])>Fraction(z['four_remainders'])>0, 'Strict corner')
                need(Fraction(z['lower_ppm'])<=Fraction(z['upper_ppm'])<0, 'Command feasibility')
                vals=[Fraction(c['gain_high']) for c in corners if int(c['receiver'])==i]
                need(len(vals)==4 and max(vals) < Fraction(1001,1000)*lo, 'Full band corner cap')
                need(abs(float(10**6 * (max(vals)/lo-Fraction(1001,1000)))-
                         float(z['upper_ppm']))<1.e-6, 'Reference and upper gain')
        worst = -max(float(x['upper_ppm']) for x in rule)
        need(close(worst,entry['smallest_pass_margin_ppm']), 'Joint clearance')
        witness=read(root/'witnesses.csv')
        need([(r['mesh'],int(r['route']),int(r['sector'])) for r in witness]==
             [('F',0,3),('C',1,1)], 'Exclusion witnesses')
        dom = read(root/'domains.csv')[-1]
        leaves=read(root/'leaves.csv')
        need(int(dom['ppm'])==ppm+1 and int(dom['pending'])==0 and
             len(leaves)==int(entry['leaves'])==int(dom['leaves']), 'Partition size')
        cover = sorted((Fraction(int(c['key']),4**int(c['level'])),
                        Fraction(int(c['key'])+1,4**int(c['level']))) for c in leaves)
        edge=0
        for left,right in cover:
            need(left==edge and right>left, 'Overlapping or missing regions')
            edge=right
        low=min(Fraction(x['minimum']) for x in leaves)
        need(edge==1 and low>Fraction(dom['threshold'])>Fraction(1001,1000)
             and low==Fraction(entry['excluded_minimum']), 'Exclusion of the next integer')
        print(case, 'feasible', ppm, 'excluded', ppm+1, 'leaves',len(leaves))


def compare(original, result):
    ref=sorted(f.relative_to(original) for f in original.rglob('*.csv'))
    cur=sorted(f.relative_to(result) for f in result.rglob('*.csv'))
    need(cur==ref, 'Result file set')
    changed=[f for f in ref if (result/f).read_bytes()!=(original/f).read_bytes()]
    if changed:
        raise ArithmeticError(('The runs differ at stored precision', changed[:12]))
    print('Equal at stored precision', original.name, len(ref), 'tables')



def value(a, b):
    return math.isfinite(float(a)) and math.isfinite(float(b)) and math.isclose(
        float(a),float(b),rel_tol=2.e-12,abs_tol=2.e-15)


def check_calibration(path):
    import json
    cfg = json.loads((HERE/'numerical/config/study.json').read_text('utf-8-sig'))['model']
    damp = read(path/'curvature/damping.csv')
    need(len(damp)==3 and {int(x['elements']) for x in damp}=={384,576,768}, 'Damping grids')
    for row in damp:
        coef = 4 * math.pi * cfg['zeta5'] * float(row['frequency_Hz'])
        need(value(coef,row['alpha_curvature_s_inv']), 'Mass damping relation')
        delta = 1.e6 * (float(row['alpha_assembled_s_inv'])/float(row['alpha_curvature_s_inv'])-1)
        need(value(delta,row['relative_ppm']), 'Relative damping change')
    refs = read(path/'calibration/references.csv')
    cmds = read(path/'calibration/decisions.csv')
    st = (.75,1.,1.27)
    sector = {1,2,3}
    corners = list(product((-1,1),repeat=2))
    nslab = nmet = nband = 0
    for ref in refs:
        case, grid = ref['case'],ref['grid']
        ne = 576 if grid=='C' else 768
        dr, = [x for x in damp if int(x['elements'])==ne]
        need(value(ref['alpha_s_inv'],dr['alpha_curvature_s_inv']), 'Damping on receiving grid')
        sub = path/'calibration'/case
        op, = read(sub/grid/'optimum.csv')
        lo, hi = (Fraction(ref[k]) for k in ('lower_P','upper_P'))
        need(0 < lo <= hi and hi/lo-1 < Fraction(41,10**9) and
             value(lo,op['lower']) and value(hi,op['upper']), 'Reference bounds')
        q = read(sub/grid/'Q_bands.csv')
        need(len(q)==9 and {(float(r['Omega']),int(r['sector'])) for r in q}==
             set(product(st,sector)) and value(ref['upper_Q'],max(Fraction(r['hi']) for r in q)),
             'Q comparison with P optimum')
        folder = sub/'joint'/grid
        errors = read(folder/'decision.csv')
        need(errors==[r for r in cmds if (r['case'],r['grid'])==(case,grid)], 'Decision table')
        tests = read(folder/'corners.csv')
        channels = read(folder/'channels.csv')
        bands = read(folder/'slabs.csv')
        metrics = read(folder/'metric.csv')
        fourier = read(folder/'fourier.csv')
        interior = read(folder/'interior.csv')
        nslab += len(bands)
        nmet += len(metrics)
        nband += len(channels)
        need(len(tests)==8 and len(set(x['scan'] for x in tests))==8, 'Eight corner probes')
        need(len(interior)==18 and {(int(z['route']),float(z['Omega']),int(z['sector'])) for z in interior}
             ==set(product((0,1),st,sector)), 'Interior selection')
        need(all(float(x['actual_remainder']) <= float(x['bound']) and
                 abs(float(x['projected'])-float(x['iterated_gain'])) <= float(x['projected_error'])
                 for x in interior), 'Interior response')
        p = errors[0]
        for seq in (bands,metrics,fourier,interior,errors):
            need(all(x['k_kNm']==p['k_kNm'] and x['d_kNsm']==p['d_kNsm'] for x in seq),
                 'Nominal command for the error box')
        for x in channels+q:
            need(float(x['left'])==5 and float(x['right'])==9 and float(x['gap'])==0 and
                 0 <= float(x['lo']) <= float(x['hi']) and 5 <= float(x['omega']) <= 9,
                 'Frequency band endpoints')
        for x in bands:
            h, z, y = [float(x[t]) for t in ('h_norm','z_norm','input_norm')]
            need(0 < h < 1 and z > 0 and y > 0 and float(x['gamma']) < .95 and
                 float(x['schur'])>0, 'Resolvent bounds')
            inc = 1.e6*h*z*y/(1-h)**3
            need(value(inc,x['increment']) and inc <= 1.5e-6*float(lo), 'Interpolation remainder')
        need(len(fourier)==48 and {(int(z['route']),float(z['Omega']),int(z['retained'])) for z in metrics}
             ==set(product((0,1),st,(24,48))), 'Periodic basis')
        for m in metrics:
            h = float(m['harmonic'])
            mode = [a for a in fourier if all(a[k]==m[k] for k in ('route','Omega','retained'))]
            need(len(mode)==4 and {(int(a['u']),int(a['v'])) for a in mode}==set(corners),
                 'Metric corner coverage')
            decay = [float(a['constant'])-float(a['first'])-float(a['second']) for a in mode]
            low = float(m['lam_min'])-h
            high = float(m['lam_max'])+h
            need(low>0 and min(decay)>0 and value(low,m['metric_low']) and value(high,m['metric_high'])
                 and all(value(v,a['decay']) for v,a in zip(decay,mode,strict=True))
                 and value(min(decay),m['decay']), 'Uniform dissipation')
            bound = math.exp(-math.pi*min(decay)/(float(m['Omega'])*high))
            need(value(bound,m['rho_ceiling']) and 0 < float(m['rho256']) < bound < 1 and
                 abs(float(m['rho128']) - float(m['rho256'])) <= 1.e-6, 'Period and amplitude bound')
        for x in errors:
            route = int(x['route'])
            r = Fraction(x['ppm'])/10**6
            lead = (int(x['u']),int(x['v']))
            vertex = {}
            for c in tests:
                if int(c['receiver'])!=route:
                    continue
                match = [v for v in corners if all(
                    value(Fraction(x[key])*(1+s*r),c[key])
                    for key,s in zip(('k_kNm','d_kNsm'),v,strict=True))]
                need(len(match)==1 and value(c['common_low'],lo) and value(c['common_high'],hi),
                     'Realized stiffness, damping and reference')
                lines = [a for a in channels if a['run']==c['scan']]
                need(len(lines)==9 and {(float(a['Omega']),int(a['sector'])) for a in lines}==
                     set(product(st,sector)) and all(x['route']==a['route'] and
                     all(a[k]==c[k] for k in ('k_kNm','d_kNsm')) for a in lines),
                     'Corner with nine channels')
                pair = tuple(max(Fraction(a[k]) for a in lines) for k in ('lo','hi'))
                need(value(pair[0],c['gain_low']) and value(pair[1],c['gain_high']), 'Band maximum')
                vertex[match[0]] = pair
            need(set(vertex)==set(corners) and lead in vertex,'Complete delivery errors')
            gap = vertex[lead][0]-max(t[1] for k,t in vertex.items() if k!=lead)
            rem = 4*max(Fraction(f['increment']) for f in bands if f['route']==x['route'])
            need(gap>rem>0 and value(x['gap'],gap) and value(x['four_remainders'],rem),
                 'Corner dominance from channel envelopes')
            need(value(x['lower_ppm'],10**6*(vertex[lead][0]/hi-Fraction(1001,1000)))
                 and value(x['upper_ppm'],10**6*(vertex[lead][1]/lo-Fraction(1001,1000)))
                 and value(x['multiplier_bound'],max(float(z['rho_ceiling']) for z in metrics)),
                 'Normalized margin and stability bound')
        w, = [t for t in read(sub/'joint/witnesses.csv') if t['mesh']==grid]
        need(value(hi,w['reference']) and int(w['ppm'])==int(p['ppm'])+1
             and float(w['relative_error'])<1.e-10 and
             abs(float(w['direct'])/float(w['condensed'])-1)<1.e-10, 'Fixed carrier exclusion')
    print('Damping and delivery bounds', nslab,'frequency slabs', nmet,'periodic metrics',
          nband,'corner channels')


def check_response(path):
    group = path/'curvature'
    for row in read(group/'contact.csv'):
        mesh = {'384':'primary','576':'refined'}[row['elements']]
        src, = read(HERE/'numerical/acquisition_results'/mesh/row['protocol']/row['layout']/'contact.csv')
        need(row['mesh']==mesh and value(src['critical_pct'],row['reference_pct']) and
             abs(float(row['log_residual']))<1.e-9 and
             value(float(row['reconstructed_pct'])-float(row['reference_pct']),row['change_pp']),
             'Contact data and residuals')
    q = read(group/'quadrature.csv')
    need({(s['elements'],s['comparison'],s['quantity']) for s in q}==
         set(product(('384','576'),('rule','assembly'),('M','K','S','G','H','bare','alpha','rest_slope'))),
         'Quadrature and assembly combinations')
    ref = HERE/'Article/Section_5/Figures/Figure_11/data'
    sw, pk = [read(ref/f) for f in ('contrast_check.csv','port_witness.csv')]
    spectra = read(group/'switch.csv')
    peaks = read(group/'peaks.csv')
    names = ['curvature','matched']
    modes = ['24','48','96']
    def ident(r, cols):
        return tuple(r[k] for k in cols)
    for new,old,c,s,kind,base in [
          (spectra,sw,['elements','H','speed_rad_s','upper_source','collective_source'],
            ['elements','H','Omega','upper_reference','collective_reference'],
            ['P_gap','Q_gap','self','cross'],['fixed_P','fixed_Q','self_contrast','cross_contrast']),
          (peaks,pk,['speed_rad_s','sector','carrier_rad_s'],['Omega','sector','omega'],
           ['P','Q','self','cross'],['P_um_N','Q_um_N','A_um_N','C_um_N'])]:
        targets={ident(z,s):z for z in old}
        actual={(z['calibration'],z['modes'],ident(z,c)) for z in new}
        need(len(actual)==len(new) and len(old)==len(targets) and actual==set(product(names,modes,targets)),
             'Carrier, path and basis coverage')
        for z in new:
            other=targets[ident(z,c)]
            need(all(value(z['original_'+k],other[j]) for k,j in
                     zip(['P','Q','self','cross'],base,strict=True)), 'Figure comparison values')
            gap=max(abs(float(z[k])-float(other[j])) for k,j in zip(kind,base,strict=True))
            need(value(gap,z['max_abs_um_N']), 'Recomputed contrast difference')


if __name__=='__main__':
    where = Path(sys.argv[1]).resolve(strict=True) if len(sys.argv)>1 else HERE
    for name,check in [('curvature',curvature),('calibration',calibration)]:
        if len(sys.argv)>2 and sys.argv[2]!=name:
            continue
        check(where/name)
        if where!=HERE:
            compare(HERE/name,where/name)
    if len(sys.argv)<=2:
        check_calibration(where)
        check_response(where)
