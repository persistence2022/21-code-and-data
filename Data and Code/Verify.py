from pathlib import Path
from collections import Counter, defaultdict
from decimal import Decimal
import csv
import hashlib
import json
import math
import sys

base = Path(__file__).resolve().parent
rows = []
used = set()


def read(name):
    q = base / (name + '.csv')
    if not q.is_file():
        q = base / 'numerical' / (name + '.csv')
    used.add(q.relative_to(base).as_posix())
    with q.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, strict=True))


def filtered(a, **items):
    return [r for r in a if all(r[k] == str(v) for k, v in items.items())]


def one(a, **items):
    r, = filtered(a, **items)
    return r


def values(a, col):
    return [float(v[col]) for v in a]


def same(x, y, n):
    return abs(float(x)-float(y)) <= 0.500001*10**(-n)


def check(section, name, value, test, criterion):
    if not test:
        raise ArithmeticError((section, name, value, criterion))
    rows.append([section, name, str(value), criterion, ' | '.join(sorted(used))])


def begin():
    used.clear()


def audit():
    index = base / 'Files.csv'
    if not index.is_file():
        raise FileNotFoundError(index)
    entries = read('Files')
    for r in entries:
        f = (base.parent / r['File']).resolve(strict=True)
        if not f.is_relative_to(base.parent) or not f.is_file():
            raise ValueError(r['File'])
        with f.open('rb') as handle:
            value = hashlib.file_digest(handle, 'sha256').hexdigest()
        if f.stat().st_size != int(r['Bytes']) or value != r['SHA256']:
            raise IOError(f)
    map_rows = read('numerical/Figure_map')
    figures = base.parent / 'Figures'
    roots = [figures / 'Sources']
    if (figures / 'Main_Manuscript').is_dir():
        roots = [figures / part / 'Sources' for part in ('Main_Manuscript', 'Supplementary_Information')]
    items = []
    origin = {}
    for masters in roots:
        with (masters / 'Index.csv').open(encoding='utf-8-sig', newline='') as fp:
            batch = list(csv.DictReader(fp, strict=True))
        paths = {i['Path'] for i in batch}
        if len(batch) != len(paths) or paths != {f.relative_to(masters).as_posix() for f in masters.rglob('*.py')}:
            raise ValueError('Figure source inventory')
        if set(origin).intersection(paths):
            raise ValueError('Duplicate source paths')
        origin.update({k: masters for k in paths})
        items.extend(batch)
    if len({r['paper_id'] for r in map_rows}) != len(map_rows) or len(map_rows) != 97:
        raise ValueError('Figure identifiers')
    linked = {(r['paper_id'], r['program_or_slide']) for r in map_rows if r['program_or_slide'].endswith('.py')}
    expected = {(n, r['Path']) for r in items if r['Role'] == 'primary' for n in r['Figures'].split()}
    if len(linked) != 92 or linked != expected:
        raise ValueError('Figure mapping')
    for i in items:
        source = (base / i['Path']).resolve(strict=True)
        masters = origin[i['Path']]
        copy = (masters / i['Path']).resolve(strict=True)
        if not source.is_relative_to(base) or not copy.is_relative_to(masters):
            raise ValueError('Relative source paths')
        if source.read_bytes() != copy.read_bytes() or hashlib.sha256(source.read_bytes()).hexdigest() != i['SHA256']:
            raise ValueError('Drawing source differs ' + i['Path'])
    print('Drawing source files matched', len(items))
    print('Matched', len(entries), 'recorded files')


def stationary():
    begin()
    a = read('postanalysis/tables/contacts')
    raw = [one(a, method='reported', case=c) for c in ['apex','stations','turn']]
    q = values(raw, 'critical_pct')
    check('S1.2','First overlap for reported readings (%)',q,all(same(x,y,4)for x,y in zip(q,[0.3604,1.0292,3.5080],strict=True)),'Nearest fourth decimal place')
    x = float(one(a, method='common', stage='refined', case='apex')['shared_high_pct'])
    y = float(one(a, method='separate', case='apex')['shared_low_pct'])
    check('S1.2','Apex joint loss limits (%)',[x,y],x < 0.1 < y,'Shared upper < 0.1 < separate lower')
    begin()
    a = read('equal_observations/design_primary/attempts')
    b = filtered(a,status='eligible')
    c = {(r['x1'],r['x2']) for r in a}
    d = {(r['x1'],r['x2']) for r in b}
    e = one(read('observations/geometry/guide_shooting'),level='full')
    x = float(e['turning_station_m'])
    s = {k for k in c if float(k[0]) < x < float(k[1])}
    counts = [len(a),sum(t['status']!='start_geometry' for t in a),len(b),len(c),len(d),len(s),len(s-d)]
    check('S2.1','Starts and distinct station pairs',counts,counts==[18972,1593,1512,153,136,72,6],'Count station pairs independently of offset and phase')
    check('S2.1','Shooting maximum (m)',x,43.7727 < x < 43.7728,'Inside the continuous interval')
    begin()
    a = read('family_results/inclusion/inclusion')
    for key in ('discrete','integral'):
        b = sorted(filtered(a,metric=key),key=lambda z:float(z['lower_m']))
        ends = [Decimal(r['lower_m']) for r in b]+[Decimal(b[-1]['upper_m'])]
        cover = all(abs(float(s)-i*0.009375) < 2e-15 for i,s in enumerate(ends))
        cover &= all(Decimal(z['upper_m'])>=y for z,y in zip(b,ends[1:],strict=True))
        cover &= all(Decimal(z['lower_m'])<=Decimal('0.009375')*j and Decimal(z['upper_m'])>=Decimal('0.009375')*(j+1) for j,z in enumerate(b))
        q = [max(values(b,k))for k in ('contraction','image_radius_ratio','chord_max','angle_max_deg')]
        check('S3.1',key+' interval count and upper envelopes',[len(b),*q],len(b)==128 and cover and all(v<u for v,u in zip(q,[.01994,.43882,.47684,8.79],strict=True)) and min(values(b,'inertia_low'))>0,'Connected coverage from 0 to 1.20 m, valid contraction and image, positive moment per amplitude')
    begin()
    a = read('anchor_results/policy/designs')
    key = ['all','all','integral','length']
    b = [one(a,goal=g,eps_pct=j) for g,j in zip(key,[0,5,5,5],strict=True)]
    q = values(b,'half_gap_nmN')
    check('S4.2','Critical errors per unit indicated force (nm/N)',q,all(same(x,y,5)for x,y in zip(q,[10.57485,2.79258,5.43164,2.79258],strict=True)) and q[1]==q[3] and q[1]<q[2],'Display to five places, use the unrounded half gaps for strict tests')
    check('S4.2','All-pair station positions (m)',values(b,'position_m')[:2],all(same(x,y,4)for x,y in zip(values(b,'position_m')[:2],[53.8148,28.0960],strict=True)),'Zero and five percent force error')


def discretization():
    begin()
    a = filtered(read('tables/demand_resolution'),family=0)
    q = 100*max(map(abs,values(a,'delta_grid')))
    b = read('tables/bare_resolution')
    x = max(map(abs,values(b,'grid_effect_pct')))
    levels = defaultdict(dict)
    for tag in ('075','100','127'):
        for r in read('results/root/control_8_'+tag+'_bare'):
            d = levels[r['Omega'],r['output']]
            k = r['stride']
            d[k] = max(d.get(k,0.),float(r['peak']))
    delta = 100*max(abs(pair['2']/pair['1']-1) for pair in levels.values())
    check('S5.1','Uncontrolled rotor peak sensitivity (%)',[q,x,delta],len(a)==len(b)==len(levels)==9 and same(q,.0930,4) and x<.0046 and same(delta,.0000199,7),'Initial grid pair, production versus local reference, refined grid pair')
    begin()
    a = read('tables/mbc_orders')
    k = defaultdict(dict)
    for r in a:
        key = tuple(r[f] for f in ('Omega','family','path','ratio','method'))
        k[key][int(r['retained'])] = float(r['rho256'])
    change = {u:abs(z[12]-z[8])for u,z in k.items()}
    b = filtered(read('tables/mbc_refinement'),retained=48)
    hit = {x for x in change if change[x]>.0005}
    passed = {tuple(r[f]for f in ('Omega','family','path','ratio','method')) for r in b}
    result = [len(k),len(hit),max(change.values()),max(map(abs,values(b,'modal_change')))]
    check('S5.2','Largest multiplier modulus under basis refinement',result,len(k)==99 and len(hit)==12 and hit==passed and same(result[2],.0423,4) and result[3]<1.75e-8,'Refine precisely the cases exceeding 0.0005')
    begin()
    n = filtered(read('tables/modal_peaks'),subdivision=4)
    gaps = []
    for route in (1,2):
        pairs = defaultdict(dict)
        for r in filtered(n,path=route):
            pairs[r['method'],r['ratio']][int(r['modes'])] = float(r['worst'])
        gaps.append(100*max(abs(q[5]/q[8]-1)for q in pairs.values()))
    check('S6.2','Five versus eight modes (%)',gaps,same(gaps[0],7.9422,4) and same(gaps[1],.0305,4),'Same path, ratio and method')
    begin()
    a = read('tables/port_pairs')
    b = filtered(a,new=2,baseline=1)
    c = filtered(a,new=12,baseline=3)
    d = min(values(c,'saving_min_pct')),max(values(c,'saving_max_pct'))
    check('S6.3','Reversals and gains with static terms',[len(filtered(b,comparison='worse')),len(c),*d],len(b)==len(c)==18 and len(filtered(b,comparison='worse'))==8 and all(r['kind']=='0' for r in filtered(b,comparison='worse')) and d[0]>0,'Eight taper reversals, eighteen gains with the cross term')
    v = read('tables/port_summary')
    good = [int(r['model'])for r in v if float(r['max_upper'])<=.1]
    check('S6.3','Models within 0.1% throughout',good,good==[7,8,9,10,11] and sum(int(r['calls'])for r in v)==90249,'All 18 tasks for each model and 90249 objective calls')
    begin()
    a = read('tables/wide_decisions')
    choices = [one([r for r in a if same(r['ratio'],1.07,10)],fraction=i,method=j)for i in [0,1]for j in [2,7]]
    stiffness = values(choices,'k_kNm')
    check('S7.1','One mode and distributed beam (kN/m)',stiffness,all(same(x,y,4)for x,y in zip(stiffness,[81.6289,65.6677,82.2570,1010.0392],strict=True)),'Taper followed by constant, ratio 1.07')
    begin()
    a = read('tables/design_ranges')
    v = [sum(float(z['range_low'])>float(z['spacing_high'])for z in filtered(a,fraction=1)),sum(float(z['spacing_low'])>float(z['range_high'])for z in filtered(a,fraction=0))]
    check('S7.3','Range dominance and spacing dominance',v,v==[8,8],'Disjoint penalty bounds by arm type')
    begin()
    a = read('results/gravity_bounds')
    x = read('gravity/curves')
    fields = ['ratio','k','d','Omega','sector']
    def key(r):
        return tuple(float(r[n]) for n in fields)
    count = Counter(key(r) for r in a)
    dups = [r for r in count if count[r] > 1]
    check('S8.1','Rule records, distinct parameter sets and duplicates',[len(a),len(count),len(dups)],len(a)==108 and len(count)==90 and len(dups)==18 and set(count)==set(key(r) for r in x) and len(x)==len(count) and all(r[1]==0 and float(r[0]) in (.95,1.) for r in dups),'Inertance ratio, spring, damping, speed and cyclic sector. Equal physical settings counted once')
    ph = read('gravity/projection')
    errors = read('gravity/comparison')
    e0 = max(values(ph,'error'))
    e1 = max(max(values(errors,c)) for c in ['no_gravity','full'])
    e2 = max(max(values(errors,c)) for c in ['max_relative_change','odd_fraction'])
    er = max(max(values(x,tag+'max_residual')) for tag in ('','fine_'))
    ep = max(max(values(x,tag+'parity_error')) for tag in ('','fine_'))
    check('S8.1','Independent projection, peak gains, fractions, residuals and parity',[e0,e1,e2,er,ep],len(ph)==14 and len(errors)==108 and e0<3.e-11 and max(e1,e2)<5.e-10 and er<1.e-12 and ep<1.e-9,'Both grids with terminal and tower coordinates retained. Relative projections and peaks. Absolute fraction errors')
    for tag,expected in [('',[.0025,.0260,1.1890,1.8518,4]),('fine_',[.0024,.0260,1.1965,1.8516,3])]:
        fall = [-float(s[tag+'change_pct']) for s in x]
        ratios = [-float(s[tag+'even_change_sq'])/float(s[tag+'odd_sq']) for s in x]
        shifted = sum(Decimal(r[tag+'omega_no_rad_s'])!=Decimal(r[tag+'omega_full_rad_s'])for r in x)
        v = [min(fall),max(fall),min(ratios),max(ratios),shifted]
        valid = all(same(a,b,4) for a,b in zip(v,expected,strict=True)) and min(ratios)>1. and min(fall)>0.
        valid &= all(abs(sum(float(r[tag+k]) for k in ['odd_sq','even_change_sq','frequency_shift_sq'])-float(r[tag+'total_change_sq']))<3.e-12 for r in x)
        check('S8.1','Peak reduction (%), ratio of even loss to odd gain, peak moves on '+('1601' if tag else '801')+' carriers',v,valid,'For each case evaluate even and odd parts at the modulated maximum. Scaled squared norm balance within 3e-12')
    correction=[(float(s['fine_change_pct'])-float(s['change_pct']))*1.e4 for s in x]
    g=max(map(abs,correction))
    ok=2.2942<g<2.2943 and all(float(r['frequency_shift_sq'])<=0. and float(r['fine_frequency_shift_sq'])<=0. for r in x)
    check('S8.1','Change in relative peak shift on refining the grid (ppm)',[min(correction),max(correction)],ok,'Signed difference in relative peak shifts, 1601 minus 801 samples. Nonpositive peak relocation term on both grids')
    begin()
    a = read('tables/load_classes')
    w1 = max(a,key=lambda s: float(s['total_pct']))
    w2 = max(a,key=lambda s: float(s['phase_only_pct']))
    measure = [float(w1['total_pct']),float(w2['phase_only_pct'])]
    check('S8.2','Largest shortfall and phase recovery at fixed amplitude (% and percentage points)',measure,len(a)==32 and same(measure[0],14.8866,4) and same(measure[1],.004041,6) and all(same(t['epsilon'],.05,8)for t in [w1,w2]),'Across all 32 records both maxima occur at 5% stiffness change')
    begin()
    a = read('results/split_scaling')
    v = []
    for n in (1,2,3):
        b = filtered(a,case_id=n)
        u,t = [next(float(s['relative_gap'])for s in b if abs(float(s['epsilon'])-q)<1.e-12)for q in (1e-5,2e-5)]
        v.append(math.log2(t/u))
    check('S8.2','Local log slopes',v,all(same(x,y,4)for x,y in zip(v,[2.0005,1.0176,1.9998],strict=True)),'Ratio of gaps at 20 and 10 ppm')
    b = filtered(read('tables/mistuned_choices'),method='diagonal')
    q, = [v for v in b if v['chosen']!=v['best']]
    cost = 100*(float(q['realized'])/float(q['optimal'])-1)
    check('S8.2','Only changed choice and excess (%)',[q['pattern'],q['ratio'],q['chosen'],q['best'],cost],len(b)==8 and q['chosen']=='44' and q['best']=='53' and same(cost,.4558,4),'Common evaluator, separate input channels')

def amplitudes():
    import numpy as np
    import Gravity
    begin()
    used.update(['numerical/input/blade5.csv','numerical/input/shapes.csv','numerical/config/study.json'])
    p=Gravity.parameters()
    rows0=[r for r in read('results/demand') if r['response'] in ('2','3')]
    nphase=4096
    counts=Counter()
    actual={}
    peak_diff=parseval=0.
    for r in rows0:
        H=int(r['N'])
        key=tuple(float(r[q]) for q in ('ratio','k','d','Omega'))+((0,1,-1)[int(r['mode'])-1],)
        val=Gravity.solve(p,key,np.array([float(r['frequency'])]),H,device=True)
        j=int(r['response'])-2
        h=val[j][0]
        nu=np.arange(-H,H+1)
        rms=np.linalg.norm(h)
        n=64
        y=np.fft.ifft(h,n=n,norm='forward')/math.sqrt(3.)
        parseval=max(parseval,abs(3.*np.mean(abs(y)**2)/rms**2-1.))
        peak_diff=max(peak_diff,abs(rms/float(r['peak'])-1.))
        counts[H,j]+=1
        if abs(key[0]-1.07)<1.e-12 and H==8 and r['method']=='3':
            u=np.max(abs(np.fft.ifft(h,n=nphase,norm='forward')))/math.sqrt(3.)
            v=u+np.sum(nu**2*abs(h))*(math.pi/nphase)**2/(2.*math.sqrt(3.))
            if j not in actual or actual[j][0]<rms:
                actual[j]=[float(rms),float(u),float(v),float(key[3]),float(r['frequency']),int(key[4])]
    data=[sorted(counts.items()),float(peak_diff),float(parseval),actual]
    check('S9.2','Harmonic norms and local envelopes at the selected carriers',data,
          counts==Counter({(i,j):108 for i in (6,8) for j in (0,1)}) and
          peak_diff<5.e-10 and parseval<1.e-12 and same(actual[0][0],10.9584,4) and same(actual[1][0],50.1993,4)
          and all(r/math.sqrt(3.)<=l<=u<r for r,l,u,*_ in actual.values())
          and all(same(t,b,4) for j,b in enumerate([6.4216,29.3434]) for t in actual[j][1:3]),
          'Direct terminal solutions, the three-blade mean square and the single-device bound at 4096 phases')


def calibration():
    begin()
    z = one(read('results/rotors'),MW=5)
    beta, mi, mc, kc = (float(z[k]) for k in ('beta','mi','mc','kc'))
    q = read('results/projection')
    results = []
    for id0 in (3,1):
        m = one(q,case_id=id0,Omega='1.27')
        a = float(m['M'])+2*beta*beta*mc
        lam = (float(m['K'])+1.27**2*float(m['S'])+beta**2*kc)/a
        k = (mi+2*mc)*lam-beta**2*mc*(kc+mc*lam)/a-kc
        if abs(k-float(m['spring_star']))>1e-6:
            raise ArithmeticError(k)
        results.append(k/1000)
    check('S9.1','Equal-height spring at 1.27 rad/s (kN/m)',results,same(results[0],5.6018,4)and same(results[1],-178.2517,4),'Unscaled and scaled blade mass, absolute agreement within 0.000001 N/m')
    begin()
    g = [r for r in read('results/grid_fine') if abs(float(r['ratio'])-1.14)<1e-10]
    wins = []
    for col in ('one_input','one_output','worst'):
        heights = {j:max(values(filtered(g,id=j),col)) for j in range(1,65)}
        wins.append(min(heights,key=heights.get))
    check('S9.2','Library winner by input and output rule',wins,len(g)==192 and wins==[43,43,44],'Minimize each three-speed maximum at 1.14')
    begin()
    a = [r for r in filtered(read('tables/engineering'),family=1) if abs(float(r['ratio'])-1.07)<1e-10]
    for frac,keys in [(0,[11,28,19,20]),(1,[52]*4)]:
        g = filtered(a,fraction=frac)
        cols = ['tip','root','beam']
        lo = [min(values(g,col)) for col in cols]
        ratios = {int(r['id']):max(float(r[col])/h for col,h in zip(cols,lo,strict=True)) for r in g}
        chosen = [int(min(g,key=lambda s:float(s[col]))['id'])for col in cols]+[min(ratios,key=ratios.get)]
        loss = 100*(min(ratios.values())-1)
        check('S10','Response and compromise minimizers at fraction '+str(frac),[chosen,loss],len(g)==64 and chosen==keys and same(loss,6.8378 if not frac else 0.,4),'Independent minima, then the minimum worst ratio')
    begin()
    t = read('threshold_results/sensitivity')
    p = [v for v in t if same(v['amplitude_m'],.76,9)]
    q = [v for v in t if same(v['amplitude_m'],.77,9)]
    c = one(p,n_el=384)
    result = [max(values(p,'upper_pct')),min(values(q,'lower_pct')),float(c['retained_low_pct']),float(c['upper_pct'])]
    check('S11.1','Retuned and retained excesses (%)',result,len(p)==len(q)==5 and result[0]<.1<result[1] and result[2]>.1004 and result[3]<.0993,'Classify the full intervals on each grid')
    a = read('coordinate_results/points')
    unique = {tuple(x[k]for k in ('case','receiver','k_kNm','d_kNsm','sector','Omega','omega'))for x in a}
    q = [len(a),len(unique),max(map(abs,values(a,'relative_24'))),max(map(abs,values(a,'err_TA')))]
    check('S11.2','Matched carrier checks and projection error',q,q[:2]==[88,80] and q[2]<7.81e-14 and q[3]<2.55e-10,'Deduplicate within each group and compare the stated enrichments')
    begin()
    a = read('closure_checks/radii')
    lo = filtered(a,calibration='locked/refined')
    b = one(lo,floor=0,roof=0,tilt=0)
    c = one(lo,floor=1,roof=1,tilt=1)
    v = [1000*float(t['low_m'])for t in (b,c)]
    widths = [Decimal(z['high_m'])-Decimal(z['low_m'])for z in a]
    check('S12.1','Closure and geometric radii (mm)',v,len(a)==24 and set(widths)=={Decimal('1e-14')} and same(v[0],5.7835,4) and same(v[1],20.7475,4) and all(j['n_before']=='2' for j in a),'Compare all three calibrations and eight constraint sets')
    a = sorted(filtered(read('closure_checks/floor_curve'),calibration='locked/refined'),key=lambda t:float(t['minimum_m']))
    slope = values(a,'slope_mid')
    check('S12.2','Contact derivative at the endpoints',[slope[0],slope[-1]],all(y<x for x,y in zip(slope,slope[1:])) and same(slope[0],.03324,5) and same(slope[-1],.03073,5),'Decreasing over the evaluated offsets')
    begin()
    history = read('continuum_results/refined/modes')
    m = one(history,iteration=16)
    lam = float(m['rayleigh_s2_low'])
    ratios = []
    for data in history:
        gap = Decimal(data['gap_s2'])
        norm = Decimal(data['trial_norm'])
        if min(gap,norm) <= 0 or data['isolated'] != '1':
            raise ArithmeticError(('Isolation',data['iteration']))
        relative = Decimal(data['residual_s2'])/gap
        independent = Decimal(data['projection_error'])/norm
        if abs(relative-independent)>Decimal('1e-26'):
            raise ArithmeticError(('Projection',data['iteration']))
        ratios.append(relative)
    q = [float(m['trace_s2_high']),lam,1/math.sqrt(lam),float(ratios[-1]),float(m['projection_error'])]
    ok = [int(t['iteration']) for t in history] == list(range(17))
    ok &= all(y<x for x,y in zip(ratios,ratios[1:])) and ratios[-1]<Decimal('9.9213e-21')
    check('S13.1','Trace, leading eigenvalue, frequency, relative and absolute projection bounds',q,ok and same(q[0],.02332,5) and same(q[1],.02132,5) and same(q[2],6.8484,4) and q[4]<3.73e-19,'Residual divided by gap and absolute distance divided by trial norm')
    begin()
    a = read('order_results/full/fine')
    x = [1000*min(values(a,'slope_t_low')),1000*max(values(a,'slope_t_high')),1000*min(values(a,'rate_a_low')),1000*max(values(a,'rate_a_high'))]
    q = [100*min(values(a,'compensation_low')),100*max(values(a,'compensation_high'))]
    condition = len(a)==1024 and -.1962<x[0]<x[1]<-.1788 and 42.3272<x[2]<x[3]<43.2001
    condition &= all(float(r['held_low'])>0>float(r['fit_high']) and float(r['span1_low'])+float(r['span3_low'])>0 and float(r['span4_low'])>0 for r in a)
    check('S14','Slopes in pm units and compensation bounds (%)',x+q,condition and 90.51<q[0]<q[1]<91.28,'Normalized derivative negative, dimensional derivative positive')
    begin()
    a = filtered(read('tangent_results/contrasts'),micro=500)
    p = filtered(a,metric='joint')
    s = one(p,contrast='force_initial')
    t = one(p,contrast='offsets_loaded')
    u = one(p,contrast='combined')
    r = one(a,metric='retained',contrast='combined')
    x = [float(t0[k])*1e4 for t0 in [s,t,u]for k in ['lo','hi']]
    check('S15.2','Crossed contributions to the minimax ratio (ppm)',x,x[1]<0<x[2] and x[4]<0<x[5] and float(r['lo'])>0,'Opposed terms and unresolved net effect under retuning, positive net effect at retained command')
    begin()
    a = read('tangent_results/guides')
    selected = [max(filtered(a,case=j), key=lambda r: abs(float(r['P_N'])-float(r['Q_N']))) for j in sorted(set(z['case']for z in a))]
    h = [abs(float(r['P_N'])-float(r['Q_N']))/2000 for r in selected if r['n_el']=='576']
    check('S15.3','Half gap in guide force (kN)',h,len(selected)==5 and all(q['node']=='5'for q in selected) and same(h[0],6.7919,4) and same(h[1],33.9591,4),'Maximize the absolute signed difference on each receiver')


def tuning():
    begin()
    a = read('peak_results/comparison')
    counts = [sum(float(z['P_raw_high_pct'])<=.1 for z in a),sum(float(z['individual_low_pct'])>.1 for z in a)]
    check('S16.1','P settings meeting common cap and exclusions with individual references',counts,counts==[25,15],'Use the corresponding upper and lower response bounds')
    begin()
    study=read('peak_results/summary')
    factor=1.00027/.99973
    result=[]
    for r in study:
        ind=(1.+float(r['individual_low_pct'])/100.)/factor
        cap=(1.+float(r['absolute_high_pct'])/100.)*factor
        result.append([int(r['micro']),1.e6*(ind-1.001),1.e6*(1.001-cap)])
    check('S16.1','Margins in ppm at 270 ppm relative gain error',result,
          sorted(v[0] for v in result)==[0,100,500] and all(t['n_el']=='576' and t['H']=='8' for t in study)
          and min(v[1] for v in result)>.0952 and min(v[2] for v in result)>157.8664,
          'Matched pairs on 576 elements, individual exclusion and common feasibility using opposite gain errors')
    begin()
    a = read('coupling_results/formal/summary')
    q = Counter()
    for v in a:
        if float(v['area'])!=260000. or float(v['least'])<float(v['guarded']) or 4*int(v['leaves'])!=3*int(v['boxes'])+1:
            raise ArithmeticError(v)
        q[v['rule']]+=int(v['boxes'])
    check('S16.9.4','Rectangle visits by rule',dict(q),len(a)==36 and sorted(q.values())==[1721,2249,50441,361061],'All guarded lower bounds, areas and full quadtree identities')
    begin()
    a = [z for z in read('cross_results/comparison') if z['case']!='pilot']
    b = [z for z in read('cross_results/corners') if z['case']!='pilot']
    c = sorted(read('observations/policy_breaks'),key=lambda x:float(x['tension_N']))
    caps = []
    for r in c:
        rows1 = filtered(a,case=r['case'])
        p = [one(rows1,policy=i)for i in ('joint','coarse','fine')]
        v = [int(p[0]['fixed'])]+[int(q['feasible_ppm'])for q in p]
        assert v==[int(r[k])for k in ('retained_ppm','joint_ppm','coarse_ppm','fine_ppm')]
        assert all(int(x['excluded_ppm'])==int(x['feasible_ppm'])+1 and float(x['upper_minus_cap_ppm'])<0<float(x['least_lower_minus_cap_ppm'])for x in rows1)
        caps.append(v)
    check('S16.10.2','Integer limits in ppm by increasing tension',caps,caps==[[920,921,923,923],[921,922,924,924],[925,927,928,928]] and sum(int(r['leaves'])for r in a)==1482,'Fixed, joint, coarse and fine')
    m = [-max(values(filtered(b,case=r['case'],policy='joint'),'upper_ppm')) for r in c]
    check('S16.10.2','Worst accepted response margins (ppm)',m,all(x>lo for x,lo in zip(m,[.4918,.5702,.0222],strict=True)) and min(values(a,'least_lower_minus_cap_ppm'))>.0040,'Worst feasible corner and tightest excluded rectangle')
    begin()
    a = read('observations/point_factors')
    b = filtered(a,comparison='both')
    rejects = [r for r in b if float(r['lower_ppm'])>0]
    check('S16.10.4','Transfers exceeding cap',[len(b),len(rejects)],len(b)==54 and len(rejects)==6 and all(r['signs']=='adverse'for r in rejects)and sum(float(r['upper_ppm'])<=0 for r in b)==48,'After updating both the numerator and the reference')

def device():
    begin()
    z = read('demand/primary/settings')
    def design(v):
        return tuple(v[x]for x in ('n','H','tension_N','k_kNm','d_kNsm'))
    first = {design(v)for v in z if v['paired']=='1'}
    second = {design(v)for v in z if v['reference']=='1'}
    unique = {(design(v),v['receiver'],v['Omega'],v['sector'])for v in z}
    counts = [len(first),len(second),len(first&second),len(first|second),len(unique)]
    check('S17.1.2','Physical settings, overlap and channel cases',counts,counts==[20,36,7,49,882] and len(z)==len(unique),'Identity uses mesh, cutoff, tension and both unrounded command components')
    begin()
    a = read('demand/refined/fine_peaks')
    by_id = {(v['id'],v['quantity']):v for v in a}
    delta = min(float(by_id[k,'centre_force']['first'])-float(by_id[k,'centre_stroke']['last'])for k in {v['id']for v in a})
    check('S17.2','Separation of carrier peaks (rad/s)',delta,len(a)==len(by_id)==6174 and delta>.04785,'Earliest possible carrier force peak minus latest carrier travel peak')
    w = [1e6*max(float(r['upper'])/float(r['lower'])-1 for r in filtered(a,quantity=f))for f in ('tip','elastic','stroke')]
    check('S17.4.2','Peak interval widths (ppm)',w,all(x<y for x,y in zip(w,[.020,.500,.500],strict=True)),'Peak gap relative to lower bound')
    begin()
    su = read('spectral/comparison')
    co = read('common_orders/paired')
    def key(r):
        return tuple(r[j]for j in ('P','Q','method','n1','n2'))
    def sign(r,c):
        field = c+'_ppm_' if c+'_ppm_lo' in r else c+'_'
        lo,hi = (float(r[field+k])for k in ['lo','hi'])
        assert lo<=hi
        value = 1 if lo>0 else -1 if hi<0 else 0
        assert value!=0 and value==int(r[c])
        return value
    aa,bb = [{key(r):(sign(r,'fixed'),sign(r,'free'))for r in g}for g in (su,co)]
    overlap = set(aa)&set(bb)
    assert all(aa[k]==bb[k]for k in overlap)
    for a0,n0,n1 in [(su,5544,28),(co,9936,180)]:
        rev = [r for r in a0 if int(r['fixed'])!=int(r['free'])]
        test = all(r['channel']=='U2' and r['command']=='joint' and r['fixed']=='-1'and '-1'in (r['n1'],r['n2'])for r in rev)
        check('S17.5','Rank reversals in '+str(n0)+' comparisons',len(rev),test and len(rev)==n1 and len(a0)==n0,'All involve order minus one, the upper travelling input at 1.00 rad/s and joint tuning')
    pairs = set(aa)|set(bb)
    q = [len(aa),len(bb),len(overlap),len(pairs),len({k[:2] for k in pairs})]
    check('S17.6.2','Matched selections and distinct channel conditions',q,q==[5544,9936,1104,14376,132],'Shared path and channel keys, identical signed selections, same interval signs')
    begin()
    b = read('carrier_readings/margins')
    a = filtered(b,method='matched')
    v = min(values(a,'minimum'))
    q = [int(one(b,channel=h,method='separate')['not_decided']) for h in ('C2','L3')]
    check('S17.6.2','Separate undecided counts and smallest matched margin (ppm)',q+[v],q==[2328,421] and v>.8320 and sum(values(a,'number'))==14376 and sum(values(a,'not_decided'))==0,'Every paired sign is resolved over the midpoint interval')
    begin()
    z = read('carrier_readings/branches')
    test = all(r['command']=='joint' and float(r['common_high'])< -634.6217 and float(r['free_low'])>218.7080 for r in z)
    check('S17.6.3','Peak-branch reversals',len(z),len(z)==188 and test,'Signs checked against both bounds')
    a = read('physical_blades/equations')
    x = [sum(int(r[j]) for r in a)for j in ('stored_peak','crossed_site')]
    x.extend([sum(r['stored_peak']==r['crossed_site']=='1' for r in a),len({(r['id'],r['omega'])for r in a})])
    high = max(max(values(a,j+'_difference'))for j in ['tip','force','travel'])
    check('S17.6.3','Physical solutions and maximum spectrum error',x+[high],x==[2646,508,9,3145]and high<8.71e-15,'Matched load and frequency after restoring blade phase')
    begin()
    a = read('switch_review/path_channels')
    c = Counter(r['pattern']for r in a)
    assert min(values(a,'tip_gap_ppm'))>.2009
    q = [sum(r['total_dir']==u for r in a) for u in ('down','up')]
    check('S17.7','Tip channel pairs and switch changes',[dict(c),q],dict(c)=={'C1/C1':12,'U3/C1':35,'U3/U3':2} and q==[37,12],'One record per distinct physical setting')
    limits = []
    for pat,j,k in [('C1/C1','tip','band'),('U3/U3','band','tip')]:
        a0 = filtered(a,pattern=pat)
        limits.extend([max(Decimal(x[j+'_ratio_hi'])for x in a0),min(Decimal(x[k+'_ratio_lo'])for x in a0)])
    check('S17.7','Common disagreements (MN/m)',[str(x)for x in limits],limits[0]<Decimal('3.3359')<Decimal('3.9179')<limits[1] and limits[2]<Decimal('3.9480')<Decimal('4.2885')<limits[3],'Use the interior of the disagreement intervals')
    s = []
    for r in a:
        freq = [r['band_'+j+'_path']==r['freq_'+j+'_path'] for j in ('force','travel')]
        if freq==[False,True]:
            s.append(('lower',Decimal(r['band_force_hi'])/Decimal(r['band_travel_lo']),r['case'],r['command']))
        elif freq==[True,False]:
            s.append(('upper',Decimal(r['band_force_lo'])/Decimal(r['band_travel_hi']),r['case'],r['command']))
        else:
            assert all(freq)
    lo = max(z for z in s if z[0]=='lower')
    up = min(z for z in s if z[0]=='upper')
    edges = read('allowance/common_interval')
    assert all(abs(z[1]-Decimal(one(edges,edge=z[0])['safe_MNm']))<Decimal('1e-15') for z in (lo,up))
    ok = lo[2:]==('n576_H8_T100','P') and up[2:]==('n576_H8_T500','Q')
    ok &= Decimal('3.9322')<lo[1]<Decimal('3.9323')<Decimal('3.9473')<up[1]<Decimal('3.9474')
    check('S17.7','Inward intersection in MN/m',[str(lo[1]),str(up[1])],len(s)==14 and ok,'Travel-only recovery sets the lower endpoint and force-only recovery sets the upper')
    b = read('allowance/probes')
    x = [len(filtered(b,ratio_MNm=t,outcome='higher')) for t in ['3.9322','3.9323','3.94','3.9473','3.9474','3.60']]
    check('S17.7','Overestimates at both neighbours, three interior points and 3.60 MN/m',x,x==[1,0,0,0,1,12]and len(b)==294 and all(Decimal(r['excess_pct_lo'])>0 for r in filtered(b,outcome='higher')),'Positive lower bound for every overestimate')



def operating():
    def op(tag):return read('operating/results/'+tag)
    def extra(tag):return read('design/results/'+tag)
    def largest(r,k):return max(values(r,k))
    def smallest(r,k):return min(values(r,k))
    def signature(v):return v['case'],v['command'],v['external']
    def groups(kv,keys):
        data=defaultdict(list)
        for v in kv:data[tuple(v[k]for k in keys)].append(v)
        return data
    begin()
    unit=op('force_test')
    checks=op('loads')
    x=op('governing')
    peaks=groups(checks,['n','external','Omega','route'])
    for r in x:
        for route in 'PQ':
            a=peaks[r['n'],r['external'],r['Omega'],route]
            v=one(a,sector=r[route])
            diff=float(v['lower'])-max(float(t['upper'])for t in a if t!=v)
            if len(a)!=3 or not same(diff,r[route+'_margin'],11) or diff<=0:raise ValueError('Channels')
    lists=[]
    for v in [0,1]:
        f=filtered(x,n=576,external=v)
        g=filtered(x,n=768,external=v)
        assert len(f)==66 and len(g)==13
        assert all(one(f,Omega=y['Omega'])[i]==y[i]for y in g for i in 'PQ')
        lists.append([float(y['Omega'])for y in f if y['P']!=y['Q']])
    check('S18.2','Virtual work and elimination',[len(unit),largest(unit,'work'),largest(unit,'relative')],
          len(unit)==48 and largest(unit,'work')<6.1315e-16 and largest(unit,'relative')<=2.5743e-14,
          'Physical and projected work, dense and eliminated coordinates')
    check('5.1','Split speeds and peak errors',[lists,len(checks),largest(checks,'relative')],
          len(checks)==948 and largest(checks,'relative')<3.9635e-11 and largest(checks,'balance')<1.e-10 and
          all(len(a)==len(b)and all(same(i,j,9)for i,j in zip(a,b))for a,b in zip(lists,[[1.0425,1.050625],[1.075,1.083125,1.09125]])),
          'Strict separation on all 66 speeds and identical choices on the two grids at 13 common speeds')
    begin()
    objectives=op('targets')
    cuts=op('cuts')
    ranges=op('target_bands')
    value=[]
    for external in (0,1):
        t={s['objective']:s for s in filtered(objectives,external=external)}
        assert set(t)=={'P','Q','relative','common'}
        assert all(float(s['lower'])<=float(s['upper'])and same(s['area'],260000,5) for s in t.values())
        assert float(t['relative']['lower'])>1.001 and float(t['common']['upper'])<1.001
        fixed=filtered(ranges,objective='retained',external=external)
        prior=[max(largest(filtered(fixed,path=p),k)/float(t[p][other])for p in 'PQ')for k,other in [('lower','upper'),('upper','lower')]]
        value.append([(b-1)*100 for b in prior])
    check('6.4','Two objectives and prior setting',value,len(cuts)==16 and largest(cuts,'relative')<2.1095e-15
          and value[0][1]<.1543 and value[1][0]>.5116,'Losses in percent normalized separately for each forcing convention')
    begin()
    for keys,box,sub,ch,corners in [
       (['id','n','path'],'joint','joint_slabs','joint_channels','joint_vertices'),
       (['id','n','path','branch'],'frontier_box','frontier_segment','frontier_channel','frontier_vertex'),
       (['id','n','path','branch','digits'],'frontier_display_box','frontier_display_segment','frontier_display_channel','frontier_display_vertex'),
       (['id','n','path','decimals'],'precision_settings','precision_segments','precision_channels','precision_corners')]:
        begin()
        select=op if box=='joint' else extra
        reports=select(box)
        k=keys+['Omega','sector']
        intervals=groups(select(sub),k)
        limits=groups(select(ch),k)
        raw=groups(select(corners),k)
        assert set(intervals)==set(limits)==set(raw)
        bounds=defaultdict(list)
        for ident,rr in intervals.items():
            xs=sorted(rr,key=lambda t:float(t['left']))
            assert float(xs[0]['left'])==5 and float(xs[-1]['right'])==9
            assert all(float(q['right'])==float(u['left'])for q,u in zip(xs,xs[1:]))
            assert smallest(xs,'schur')>0 and largest(xs,'gamma')<.95 and largest(xs,'h_norm')<1
            rem=largest(xs,'increment')
            row,=limits[ident]
            corners0=raw[ident]
            ref=max(corners0,key=lambda t:float(t['lower']))
            gap=float(ref['lower'])-max(float(t['upper'])for t in corners0 if t!=ref)
            hi=float(ref['upper'])if gap>4*rem else largest(corners0,'upper')+rem
            assert same(rem,row['remainder'],13) and same(gap,row['gap'],12) and same(hi,row['high'],11)
            bounds[ident[:-2]].append(hi)
        for item in reports:
            xx=bounds[tuple(item[q]for q in keys)]
            assert len(xx)==9 and same(max(xx),item['hi'],11)
            assert same((max(xx)/float(item['ref_lo'])-1)*1.e6,item['excess_U'],7)
        check('S19.1',box,[len(reports),len(limits),sum(map(len,intervals.values()))],
            len(bounds)==len(reports) and len(limits)==9*len(reports),'Interval coverage, corner dominance, remainder and upper excess')
    begin()
    cases=op('joint')
    tests=op('tradeoffs')
    exc=op('exclusions')
    bands=extra('frontier')
    covers=extra('frontier_exclusions')
    support=extra('frontier_cuts')
    for t in tests:
        g=largest(filtered(cases,id=t['pass_id']),'excess_U')
        h=float(one(exc,id=t['exclusion_id'])['excess_L'])
        assert g<=1000<h and same(h,t['lower_excess'],7)and same(g,t['upper_excess'],7)
    assert len(support)==38 and largest(support,'relative')<1.e-9
    for s in bands:
        r=one(covers,id=s['id'])
        assert same(r['area'],260000,5) and same((float(r['lower'])-1)*1.e6,s['lower'],7)
        assert same(largest(filtered(extra('frontier_box'),id=s['id']),'excess_U'),s['upper'],7)
        assert int(s['next_m'])-int(s['dm'])+int(s['next_kd'])-int(s['dk_dd'])==1
    check('6.7','Joint integer thresholds',[int(r['accepted'])for r in tests],
          [int(r['accepted'])for r in tests]==[59,59,58,774,377]and len(bands)==19 and
          largest(bands,'upper')<1000<smallest(bands,'lower'),'One full feasible box and full-domain exclusion at the next integer')
    begin()
    resolved=extra('frontier_display')
    witnesses=extra('frontier_display_box')
    baseline=extra('frontier')
    for t in resolved:
        base=one(baseline,id=t['id'])
        allboxes=filtered(witnesses,id=t['id'])
        assert t['policy']==base['policy'] and same(t['full_upper'],base['upper'],10)
        for precision in sorted({4,int(t['digits'])}):
            subgroup=filtered(allboxes,digits=precision)
            assert {(r['n'],r['path'])for r in subgroup}=={(n,path)for n in ['576','768']for path in 'PQ'}
            for r in subgroup:
                p=r['path']
                for c in ('k','d'):
                    value=float(format(float(base[c+'_'+p]),'.'+str(precision)+'f'))
                    if float(r[c])!=value:raise ArithmeticError('Delivered setting')
                    if precision==int(t['digits'])and float(t[c+'_'+p])!=value:raise ArithmeticError('Selected digits')
            prefix='four_'if precision==4 else ''
            for key,field in (('high','excess_U'),('low','excess_L')):
                bound=largest(subgroup,field)
                assert same(t[prefix+key],bound,10)
                if precision==int(t['digits']):assert same(t[key],bound,10)
    failed=sum(float(t['four_low'])>1000 for t in resolved)
    check('S19.2','Decimal commands at the joint boundaries',[len(resolved),failed,largest(resolved,'high')],
          len(resolved)==19 and largest(resolved,'high')<1000 and failed==2 and
          float(one(resolved,id='separate_0')['four_low'])>1000 and float(one(resolved,id='common_125')['four_low'])>1000,
          'Use one decimal precision across both paths and grids at each boundary')
    begin()
    pr=extra('precision_settings')
    check('S19.2','Published settings',[len(pr),largest(pr,'excess_U')],
          len(pr)==20 and all(int(t['decimals'])==4 and int(t['feasible'])==1 for t in pr) and largest(pr,'excess_U')<1000,
          'Each displayed coefficient used in all nine channels')
    begin()
    budgets=extra('precision_reserve')
    prs=extra('precision_settings')
    tfs=op('tradeoffs')
    def boundary(t):
        key=t['id']
        U=largest(filtered(prs,id=key),'excess_U')
        e=float(t['gain_error_inclusive_ppm'])*1.e-6
        ok=0<e<1 and abs((1+U*1.e-6)*(1+e)/(1-e)-1.001)<5.e-15
        if key=='measured':return ok and not t['next_test'] and not t['gain_error_strict_ppm']
        tr=one(tfs,pass_id=key)
        L=float(tr['lower_excess'])
        a=float(t['gain_error_strict_ppm'])*1.e-6
        return ok and tr['exclusion_id']==t['next_test'] and 0<a<1 and abs((1+L*1.e-6)*(1-a)/(1+a)-1.001)<5.e-15
    q=[float(one(budgets,id=key)[field])for key,field in [('separate_joint','gain_error_inclusive_ppm'),
        ('separate_joint','gain_error_strict_ppm'),('measured','gain_error_inclusive_ppm')]]
    check('S19.3','Uniform gain errors for printed settings and nearest exclusions',q,
          len(budgets)==6 and len({b['id']for b in budgets})==6 and all(boundary(t)for t in budgets)
          and 1.4416<q[0]<1.4417 and .5446<q[1]<.5447 and 42.1153<q[2]<42.1154,
          'Opposite multiplicative changes to a perturbed peak and the larger nominal optimum')
    begin()
    cases=op('joint')
    exc=op('exclusions')
    q=largest(filtered(cases,id='measured'),'excess_U')
    check('S19.3','Measured adjustment',q,q<915.7577 and float(one(exc,id='unknown_separate')['excess_L'])>1170.4179,
          'Four independent coordinates including the reading times the spring error')
    begin()
    fl=extra('floquet')
    interior=extra('interior')
    check('S19.4','Free motion and forced response',[largest(fl,'ceiling'),largest(interior,'fraction')],
          len(fl)==24 and smallest(fl,'storage')>.8206 and smallest(fl,'decay')>.8828 and largest(fl,'ceiling')<.9996 and
          max(abs(float(t['rho128'])-float(t['rho256']))for t in fl)<2.17e-11 and
          len(interior)==288 and largest(interior,'fraction')<.0961 and largest(interior,'balance')<1.2403e-14,
          'Reduced periodic stability and direct interior comparisons')
    begin()
    orig=op('pure_limits')
    fail=filtered(orig,verdict='higher')
    y=[len(orig),len(filtered(orig,limiting='force')),len(orig)-len(fail),
       len(set((s['tension_N'],s['k_kNm'],s['d_kNsm'])for s in fail))]
    check('7.2','Restricted cyclic search',y,y==[49,40,37,4],'Configurations, correct constraints, correct limits and distinct failed settings')
    begin()
    x=op('allocation')
    measurements=[]
    for fam in ('sector','equal','local','combined','cap600','cap700','cap800','cap900','cap975'):
        fetch=extra if fam.startswith('cap')else op
        v=fetch(fam+'_limits')
        details=fetch(fam+'_peaks')
        proof=fetch(fam+'_realization')
        tiles=groups(fetch(fam+'_bands'),['id'])
        assert len(tiles)==588 and len(v)==98 and len(details)==1176 and len(proof)==1176
        assert len({signature(q)for q in v})==98
        for z in tiles.values():
            z.sort(key=lambda r:float(r['left']))
            assert float(z[0]['left'])==5 and float(z[-1]['right'])==9
            assert all(float(a['right'])==float(b['left'])for a,b in zip(z,z[1:]))
            assert largest(z,'gamma')<.95 and smallest(z,'margin')>0
        scan={}
        for e in details:
            rr=tiles[e['id'],]
            name=e['quantity']
            assert same(largest(rr,name+'_low'),e['lower'],11) and same(largest(rr,name+'_high'),e['upper'],11)
            assert float(e['upper'])<=float(e['lower'])*(1+5.00001e-7)
            scan[e['id'],name]=e
        for h in proof:
            r=scan[h['id'],h['quantity']]
            assert abs(float(h['amplitude'])/float(r['amplitude'])-1)<1.e-10
            p=[math.hypot(float(h['f'+j+'_re']),float(h['f'+j+'_im']))for j in '123']
            assert abs(sum(x*x for x in p)-1)<1.e-11
            if fam.startswith('cap'):assert max(p)<=int(fam[3:])/1000+1.e-12
        for z in v:
            assert z['elastic_path']=='P'and z['stroke_path']=='Q'and float(z['elastic_Omega'])==1.27 and float(z['stroke_Omega'])==.75
            for j,k in [('lo','hi'),('hi','lo')]:
                peak=min(3.6/float(z['elastic_'+k]),1./float(z['stroke_'+k]))
                assert same(peak,z['input_'+j],12)
        measurements.append([fam,largest(proof,'balance'),largest(proof,'difference')])
    check('S20.2','Load allocation and coherent phasing',measurements,
          all(max(r[1:])<2.016e-14 for r in measurements),'Full frequency range, peak brackets, unit force norm and phased direct solutions')
    begin()
    conc=extra('concentration')
    gp=groups(conc,['case','command','external'])
    for a in gp.values():
        a.sort(key=lambda t:float(t['cap']))
        assert len(a)==7 and all(float(p['input_hi'])<float(q['input_lo'])for q,p in zip(a,a[1:]))
    x=op('allocation')
    check('7.3','Free and cyclic switch ratios',[largest(x,'combined_switch_hi'),smallest(x,'sector_switch_lo')],
          len(gp)==98 and largest(x,'combined_switch_hi')<3.89<smallest(x,'sector_switch_lo') and
          min(smallest(x,'elastic_share'),smallest(x,'stroke_share'))>.99 and largest(x,'free_from_local_pct_hi')<.382,
          'Both force systems, all configurations and seven nested amplitude sets')

    begin()
    u=extra('interference')
    vs=op('loads')
    lookup={(y['n'],y['Omega'],y['route'],y['sector'],y['external']):y for y in vs}
    for r in u:
        key=(r['n'],r['Omega'],r['route'],r['sector'])
        pr=lookup[key+(r['anchor'],)]
        assert same(r['carrier'],pr['carrier'],12)
        assert same(r['paired'if r['anchor']=='0'else'tip_only'],pr['tip_um_N'],8)
        assert same(float(r['interference'])+float(r['square']),r['change'],10)
        assert same(float(lookup[key+('1',)]['upper'])-float(lookup[key+('0',)]['lower']),r['delta_hi'],10)
        assert same(float(lookup[key+('1',)]['lower'])-float(lookup[key+('0',)]['upper']),r['delta_lo'],10)
    t=[v for v in u if 1.03<float(v['Omega'])<1.11 and v['sector']=='U']
    v=[smallest(t,'interference'),largest(t,'interference'),largest(t,'square'),max(largest(t,'shift_hi'),-smallest(t,'shift_lo'))]
    check('S18.2','Coherent suppression of the upper peak',v,len(u)==948 and len(t)==80 and
          largest(u,'direct_error')<7.7494e-14 and largest(u,'relative')<1.1378e-11 and
          v[0]>-.908 and v[1]<-.8938 and v[2]<.0031 and v[3]<3.03e-5,
          'Both choices of carrier on both paths and grids at ten speeds')
    begin()
    q=extra('integrations')
    r=extra('constant')
    fixed=filtered(q,modes=16,steps=768)
    values0=[largest(filtered(q,modes=16,steps=v),'row_error')for v in (96,192,384,768)]
    check('S20.2','Time integration against harmonic balance',values0,len(q)==32 and len(r)==6 and
          len(fixed)==4 and len({(x['quantity'],x['external'])for x in fixed})==4 and largest(q,'closure')<1.e-13 and
          largest(filtered(q,modes=8,steps=768),'row_error')<2.52e-10 and values0[-1]<2.2765e-11 and
          all(a>b>0 for a,b in zip(values0,values0[1:])) and float(one(r,steps=768)['error'])<6.542e-12,
          'All four force and travel peaks at the retained command, including the direct tower input')
    begin()
    q=extra('resolution')
    v=[[len(t),largest(t,'elastic_max'),largest(t,'stroke_max')]for t in (filtered(q,contrast=c)for c in ('mesh','order','combined'))]
    check('S20.2','Spatial and spectral resolution of nine load classes',v,len(q)==1440 and
          v[0][0]==v[1][0]==432 and v[0][1]<10.7948 and v[0][2]<7.7484 and v[1][1]<.6045 and v[1][2]<.4997,
          'Two fixed commands per positive tension and two force systems')

def information():
    import contextlib
    import io
    sys.path.insert(0,str(base/'design'))
    import policy_check,distance_check
    def fresh(label):return read('design/results/'+label)
    begin()
    r=fresh('information')
    views=fresh('distance_information')
    rules=fresh('distance_benefit')
    def bounds(n,p,b):
        a,=[v for v in views if int(v['grids'])==n and v['policy']==p and float(v['b'])==b]
        return [float(a[k])for k in ('lower_ppm','upper_ppm')]
    def pair(n,b):return bounds(n,'identified',b)
    def shared(n,b):return bounds(n,'shared',b)
    q=[max(t-s for s,t in [pair(2,b)for b in policy_check.B]+[shared(2,b)for b in policy_check.B]),
       max(float(v['width_ppm'])for v in r)]
    check('S21.1','Joint reading problem',[len(r),len(views),len(rules),*q],
          len(r)==20 and len(views)==34 and len(rules)==17 and q[0]<.2036 and q[1]>8.80,
          'Two grids for policy design and two additional grids for transfer')
    begin()
    a=fresh('policy_ends')
    c=fresh('control_interior')
    t=fresh('distance_channels')
    v=fresh('distance_interior')
    main=filtered(t,family='policy')
    stats=[len(a),len(c),sum(int(z['uniform'])for z in main),sum(int(z['weighted'])for z in main),
           min(values(main,'weighted_ratio')),max(values(c,'fraction')),max(values(v,'fraction'))]
    with contextlib.redirect_stdout(io.StringIO()):
        policy_check.check()
        report=distance_check.check()
    check('S21.2','Vertex separation and interior reconstruction',[*stats,report],
          len(main)==720 and stats[:4]==[57,960,620,720]and stats[4]>2.0194 and stats[5]<.06516 and
          stats[6]<.0003421 and len(v)==100 and report['midpoints']==100,
          'Signed coefficient boxes, frequency slabs, terminal distances and full blade comparisons')
    begin()
    u=fresh('control_slopes')
    jets=fresh('control_derivatives')
    g=[min(values(u,'slope')),max(values(u,'slope')),max(values(jets,'difference')),max(abs(float(r['error']))for r in u if r['error'])]
    check('S21.3','Local derivatives at the largest policy centre',g,len(u)==20 and len(jets)==40 and 3.6464<g[0]<g[1]<3.6519 and
          g[2]<5.4412e-9 and g[3]<1.0321e-7,'Two sectors per design and 16 interior rebalances')
    begin()
    results=fresh('distance_outcomes')
    views=fresh('distance_information')
    x=[float(one(results,policy=t)['lower_at_policy'])for t in ['pivot','intercept','spring']]
    check('S21.4','Adjustment of stiffness and damping',x,min(x)>900.7673 and pair(2,25)[1]<896.6804,
          'Three constant damping comparisons at 25 ppm with identical information')
    begin()
    views=fresh('distance_information')
    a=[(shared(n,17)[1],pair(n,100),shared(n,18)[0],pair(n,53)[1],pair(n,54)[0],
         shared(n,0)[0],pair(n,25)[1])for n in [2,4]]
    check('6.8','Decision thresholds',a,all(v[0]<v[1][0]<=v[1][1]<v[2] and v[6]<v[3]<1000.<v[4]<v[5]for v in a),
          'Separated bounds on measurement priority and the 1000 ppm target across both grid sets')

    begin()
    import speed_check
    a=fresh('speed_channels')
    links=[fresh('speed_'+tag)for tag in ('vertices','segments')]
    with contextlib.redirect_stdout(io.StringIO()):
        s=speed_check.check()
    check('S21.5','Commands at 63 additional speeds',s,s['speeds']==63 and s['channels']==756 and s['refined']==2
          and max(s['at25'],s['at53'])<896. and s['residual']<1.e-9,'Two design grids with the three-speed references held fixed')

    begin()
    import damping_check
    for f in sorted(damping_check.ROOT.rglob('*.csv')):
        read(f.relative_to(base).with_suffix('').as_posix())
    with contextlib.redirect_stdout(io.StringIO()):
        refresh=damping_check.check()
    check('S21.6','Matched damping and separate calibration',refresh,len(used)==12 and
          refresh['frequency_pairs']==356 and refresh['relative']<1.e-9 and refresh['ceiling']<1. and
          refresh['at17']<pair(4,100)[0]and refresh['at100']<shared(4,18)[0]and
          refresh['at25']<refresh['at53']<1000.<refresh['different_ratio'],
          'Reassemble the response and compare policies using the nominal gain on each grid and calibration')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Keep assertions enabled')
    audit()
    stationary()
    discretization()
    calibration()
    amplitudes()
    tuning()
    device()
    operating()
    information()
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['Section','Check','Computed','Condition','Files'])
    out.writerows(rows)
