from __future__ import annotations
from collections import defaultdict, Counter
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv
import math

U=1_000_000
MAXIMUM=F(1001,1000)
SPEEDS={F(3,4),F(1),F(127,100)}
SECTORS={1,2,3}
CORNERS=tuple(product((-1,1),repeat=2))
CHANNELS=set(product(SPEEDS,SECTORS))
NAMES=('n576_H8_load0','n576_H8_load100','n576_H8_load500')
COMMAND=('k_kNm','d_kNsm')
GROUPS=('error','radius','mesh','reserve','border')
PI=Dec('3.1415926535897932384626433832795028841971693993751058209749445923078')

def check(ok,what):
    if not ok:
        raise ValueError('Continuous-error review / '+str(what))

def read(file):
    with file.open(encoding='utf-8-sig',newline='') as fd:
        rows=list(csv.DictReader(fd))
    check(rows and None not in rows[0] and all(None not in r.values() for r in rows),file.name)
    return rows

def tup(r,*keys):
    return tuple(F(r[k]) for k in keys)

def ordered(pairs,expected,why):
    check(len(pairs)==len(expected) and set(pairs)==set(expected),why)

def close(a,b,why,abs_tol='1e-20',rel='1e-23'):
    check(abs(a-b)<=max(F(abs_tol),max(abs(a),abs(b))*F(rel)),(why,float(a),float(b)))

def angle(r):
    return F(r['Omega']),int(r['sector'])

def evaluate(lo,hi,ref):
    check(0<lo<=hi and 0<ref[0]<=ref[1],'unordered intervals')
    code='pass' if hi<=MAXIMUM*ref[0] else 'exceeds' if lo>MAXIMUM*ref[1] else 'open'
    return (100*(lo/ref[1]-1),100*(hi/ref[0]-1)),code

def ratio(r,bounds,ref,field):
    p,code=evaluate(*bounds,ref)
    close(F(r['lower_pct']),p[0],'signed lower')
    close(F(r['upper_pct']),p[1],'signed upper')
    check(r[field]==code,'interval decision')
    return code

def bound(x,y):
    a,b=max(x[0],y[0]),min(x[1],y[1])
    check(a<=b,'empty intersection')
    return a,b

def check_family(get,tag,policy,i,command,ref,census):
    def data(stem):
        return [r for r in get(tag,stem) if int(r['route'])==i and r.get('policy')==policy]
    slabs=data('slabs')
    pts=data('interior')
    metric=data('metric')
    harmonics=data('fourier')
    ordered([angle(x)for x in pts],CHANNELS,'interior cases')
    ordered([(F(r['Omega']),int(r['retained']))for r in metric],
            set(product(SPEEDS,[24,48])),'metric cases')
    check(len(harmonics)==24 and all(tup(x,*COMMAND)==command for batch in (slabs,pts,metric,harmonics) for x in batch),'parameter association')
    check({angle(x) for x in slabs}==CHANNELS,'frequency support')
    local={}
    for y in pts:
        key=angle(y)
        z=sorted((r for r in slabs if angle(r)==key),key=lambda r:F(r['left']))
        loc=F(5)
        for r in z:
            a,b=tup(r,'left','right')
            check(loc==a and 0<=int(r['depth'])<=24 and b-a==F(1,4*2**int(r['depth'])),'dyadic partition')
            loc=b
            h,q,g,m=tup(r,'h_norm','z_norm','input_norm','increment')
            check(0<h<1 and min(q,g)>0 and 0<=F(r['gamma'])<F('0.95') and F(r['schur'])>0,'positive Schur margin')
            check(min(tup(r,'tail_h','tail_z','high_h','high_z','high_input'))>=0,'negative remainder')
            check(h>=F(r['tail_h'])+F(r['high_h']) and q>=F(r['tail_z'])+F(r['high_z']) and g>=F(r['high_input']),'error contributions')
            close(m,U*h*q*g/(1-h)**3,'feedback bound','1e-22','3e-15')
            check(0<U*m<=F('1.5')*ref[0],'remainder refinement')
            census['slabs']+=1
        check(loc==9,'uncovered carrier')
        where=F(y['omega'])
        check(any(F(r['left'])<=where<=F(r['right']) and r['increment']==y['bound']for r in z),'wrong slab at the interior test')
        check(tup(y,'u','v')==(F('.37'),F('-.19')) and max(tup(y,'residual','symmetry','diagonal'))<F('1e-9'),'interior control')
        check(0<=F(y['actual_remainder'])<=F(y['bound']),'measured remainder')
        check(abs(F(y['projected'])-F(y['iterated_gain']))<=F(y['projected_error'])+F('1e-10')*F(y['iterated_gain']),'independent solve')
        local[key]=max(F(r['increment'])for r in z)
        census['channels']+=1
    by={}
    for r in metric:
        speed,m=F(r['Omega']),int(r['retained'])
        check(int(r['additional'])==3 and int(r['dim'])==6*m+26,'modal dimensions')
        check(tup(r,'u_inside','v_inside')==(F('.37'),F('-.19')),'stability point')
        check(0<=F(r['affine_error'])<F('1e-9') and 0<=max(tup(r,'sylvester_residual','lyapunov_residual'))<F('1e-4'),'equation residuals')
        rows=[q for q in harmonics if F(q['Omega'])==speed and int(q['retained'])==m]
        ordered([tup(x,'u','v')for x in rows],CORNERS,'stability corners')
        decay=[]
        for q in rows:
            constant,a,b=tup(q,'constant','first','second')
            check(min(a,b)>=0,'Fourier modulus')
            decay.append(constant-a-b)
            close(F(q['decay']),decay[-1],'vertex dissipation','6e-16')
            census['fourier']+=1
        h=F(r['harmonic'])
        p=F(r['lam_min'])-h
        M=F(r['lam_max'])+h
        check(0<p<=M and min(decay)>0,'uniform metric')
        close(p,F(r['metric_low']),'lower metric','5e-16')
        close(M,F(r['metric_high']),'upper metric','2e-12')
        close(min(decay),F(r['decay']),'all-corner minimum','6e-16')
        check(F(r['frozen_min'])==min(F(x['frozen_phase_zero'])for x in rows)<0,'constant diagnostic')
        check(max(F(x['phase_error'])for x in rows)==F(r['phase_error'])<F('1e-6'),'harmonic residuals')
        with localcontext() as c:
            c.prec=58
            d=min(decay)/(speed*M)
            cap=F((-PI*Dec(d.numerator)/Dec(d.denominator)).exp())
        close(F(r['rho_ceiling']),cap,'one-turn multiplier','3e-16')
        r1,r2=tup(r,'rho128','rho256')
        check(0<r2<cap<1 and abs(r1-r2)<=F('1e-6'),'step comparison')
        by[speed,m]=r2
        census['periodic_forms']+=1
    check(max(abs(by[s,24]-by[s,48])for s in SPEEDS)<F('1e-6'),'mode comparison')
    return max(local.values())

def command_at(pt,sgn,ppm):
    return tuple(x*(U+s*ppm)/U for x,s in zip(pt,sgn,strict=True))

def at_corner(q,pt,ppm):
    k,d=tup(q,*COMMAND)

    check(k!=pt[0] and d!=pt[1],'zero offset at a vertex')
    which=(1 if k>pt[0]else -1,1 if d>pt[1]else -1)
    for a,b in zip((k,d),command_at(pt,which,ppm),strict=True):
        close(a,b,'actual command','1e-13','6e-16')
    return which

def winner(box,rem,r,ref,key='determination'):
    ordered(list(box),CORNERS,'vertex coverage')
    s=max(box,key=lambda k:box[k][0])
    gap=box[s][0]-max(z[1]for k,z in box.items()if k!=s)
    check(gap>4*rem and s==tup(r,'u','v'),'strict corner separation')
    check(r.get('unique',r.get('strict'))=='1','strict flag')
    close(F(r['gap']),gap,'vertex gap')
    close(F(r['four_remainders']),4*rem,'four remainders')
    if 'factor' in r:
        close(F(r['factor']),gap/(4*rem),'separation ratio')
    check(box[s]==tup(r,'low','high'),'corner enclosure')
    return ratio(r,box[s],ref,key)

def gains(r):
    return tup(r,'gain_low','gain_high')


def scans(get,tag,census):
    channels=defaultdict(list)
    for r in get(tag,'bands'):
        channels[r['run']].append(r)
        check(tup(r,'left','right','gap')==(5,9,0) and 5<=F(r['omega'])<=9,'band coverage')
        check(0<F(r['lo'])<=F(r['hi']),'frequency bounds')
    for items in channels.values():
        ordered([angle(x)for x in items],CHANNELS,'full scan')
        check(len({tup(x,'route',*COMMAND)for x in items})==1,'scan inputs')
    census['band_scans']+=len(channels)
    result=get(tag,'transfer')
    phase=get(tag,'periodic')
    check(len({r['scan']for r in result})==len(result) and len(phase)==6*len(result),'period and scan counts')
    for x in result:
        vals=channels[x['scan']]
        check(tup(x,'receiver',*COMMAND)==tup(vals[0],'route',*COMMAND),'receiver match')
        a,b=(max(F(y[s])for y in vals)for s in ('lo','hi'))
        check(gains(x)==(a,b)and any(tup(r,'omega','Omega','sector')==tup(x,'omega','Omega','sector')and F(r['lo'])==a for r in vals),'controlling carrier')
        check(b-a<=a*F('2.1e-8'if tag=='border'else '8.1e-8'),'frequency resolution')
        state=[r for r in phase if tup(r,'method','receiver',*COMMAND)==tup(x,'method','receiver',*COMMAND)]
        ordered([tup(r,'Omega','retained')for r in state],set(product(SPEEDS,[12,24])),'periodic pairs')
        for s in SPEEDS:
            one,two=sorted([r for r in state if F(r['Omega'])==s],key=lambda r:int(r['retained']))
            check(one['accepted']=='0' and two['accepted']=='1' and 0<F(two['rho'])<1-F(two['mode_change'])-F(two['step_change']),'stable multiplier')
            close(abs(F(one['rho'])-F(two['rho'])),F(two['mode_change']),'mode change','2e-16')
            census['multipliers']+=1
        selected=[q for q in state if q['frequency_checked']==q['accepted']=='1']
        check(len(selected)==1,'point selection')
        q=selected[0]
        check(tup(q,'omega','Omega','sector')==tup(x,'omega','Omega','sector'),'point frequency')
        point,model,rel=tup(q,'point_um_N','mbc_um_N','relative_difference')
        check(a-F('1e-8')<=point<=b+F('1e-8') and rel<F('2e-5'),'point residual')
        close(abs(model/point-1),rel,'same-point agreement','5e-16')
        census['point_checks']+=1
    return result

def reference(get,tag):
    tab=get(tag,'boxes')
    last=tab[-1]
    opt,=get(tag,'optimum')
    check(last['final']=='1' and abs(float(last['area'])-260000)<=math.ulp(260000.) and 2*int(last['leaves'])-1==int(last['boxes']),'reference rectangle')
    check(int(last['anchors'])==len(get(tag,'witness_points')),'reference anchors')
    p=tup(last,'lower','upper')
    check(p==tup(opt,'lower','upper') and F(last['threshold'])<=p[0]<=p[1],'reference comparison')
    tol=F('8e-8'if tag=='border'else '4e-7')
    close(F(last['tolerance']),tol,'reference tolerance','3e-22')
    close(p[1]/(1+tol),F(last['threshold']),'reference target','6e-14')

    def assoc(r):return tuple(float(r[s]).hex()for s in COMMAND)
    spectrum=[F(x['hi'])for x in get(tag,'bands')if x['route']=='0'and assoc(x)==assoc(opt)]
    check(spectrum and abs(max(spectrum)-p[1])<F('1e-10'),'direct upper')
    return p

def exclusion(get,tag,expected,ref,census):
    dom=get(tag,'domain')
    ordered([x['method']for x in dom],['scaled','mapped'],'two coverings')
    for v in dom:
        check(v['complete']=='1'and int(v['ppm'])==expected and F(v['area'])==260000,'covered area')
        check(2*int(v['leaves'])-1==int(v['boxes']) and int(v['evaluations'])>=int(v['boxes']),'subdivision tree')
        check(F(v['minimum'])>=F(v['target'])==F('1.0010000003')>MAXIMUM,'uniform exclusion')
        census['covers']+=1
    records=get(tag,'witnesses')
    ordered([tup(x,'route','u','v')for x in records],[(0,-1,1),(1,1,-1)],'conflicting signs')
    for r in records:
        check(F(r['reference'])>=ref[1]and int(r['ppm'])==expected and int(r['points'])==6,'witness scaling')
        check(max(abs(k)for k in tup(r,'relative','iterative_res','iterative_symmetry','direct_res','direct_symmetry'))<F('1e-10'),'two independent assemblies')
        close(F(r['gain']),F(r['mapped_gain']),'physical/scaled','1e-10')
        census['witness_rows']+=1

def peaks(get,census):
    p,q=get('radius','stationary')
    a,b=tup(p,'slope_k','slope_d')
    c,d=tup(q,'slope_k','slope_d')
    check(a*c+b*d<0 and abs((a*d-b*c)/(a*c+b*d))<F('1e-9'),'opposed control gradients')
    check(tup(p,*COMMAND,'ppm')==tup(q,*COMMAND,'ppm'),'joint solution')
    for r in [p,q]:
        check(abs(F(r['level'])-1)<F('1e-12') and abs(F(r['slope_omega']))<F('1e-11'),'peak equations')
        check(5<F(r['omega'])<9 and F(r['max_equation_residual'])<F('1e-7'),'interior carrier')
    deriv=get('radius','derivatives')
    ordered([(r['route'],r['quantity'])for r in deriv],set(product('01',['k','d','omega'])),'derivatives')
    for r in deriv:
        close(abs(F(r['adjoint'])-F(r['difference'])),F(r['error']),'differentiation','4e-16')
        check(F(r['error'])<F('7.822e-10'),'adjoint vs central difference')
        census['derivatives']+=1
    local=get('radius','local')
    ordered([tup(r,'step','route')for r in local],set(product([1,2,3],[0,1])),'peak paths')
    for r in local:
        for actual,col in [('gain','at_target_ppm'),('gain_local','after_search_ppm')]:
            close(F(r[col]),U*(F(r[actual])/F(r['reference'])-1),'signed residual at carrier','1e-9')
        if r['step']=='3':
            check(abs(F(r['after_search_ppm']))<F('.004'),'peak search precision')
    return p

def geometry(get):
    g=get('radius','geometry')
    for kind in ['mesh','reserve','border']:
        f=get(kind,'geometry')
        check(len(f)==len(g)==16,'guide and anchor count')
        for a,b in zip(g,f,strict=True):
            check(a['div']=='12' and b['div']=='16' and tup(a,'profile','node')==tup(b,'profile','node'),'material coordinates')
            for s in ['x_m','e_m']:
                close(F(a[s]),F(b[s]),'guide transfer','1e-12')

def precision(get,census):
    carrier=get('mesh','carrier')
    ordered([tup(x,'n_el','route','H')for x in carrier],set(product([576,768],[0,1],[8,10,12,14])),'carrier resolution')
    for route in ('0','1'):
        data=[x for x in carrier if x['route']==route]
        check(len({tup(x,'omega','Omega','sector',*COMMAND)for x in data})==1,'fixed frequency and settings')
        g={(int(x['n_el']),int(x['H'])):F(x['gain'])for x in data}
        change=U*(g[768,10]/g[576,10]-1)
        check((F('3.2071')<change<F('3.2177')) if route=='0' else (F('-1.9334')<change<F('-1.9266')),'opposite discretization shifts')
        for n,H in [(576,8),(768,10)]:
            check(all(abs(g[n,h]/g[n,H]-1)<F('1e-12')for h in [8,10,12,14]),'fixed-frequency harmonic check')
            for tag in ('modes','energy'):
                entries=[t for t in get('mesh',tag)if t['route']==route and int(t['n_el'])==n]
                if tag=='modes':
                    ordered([tup(e,'retained','layers')for e in entries],set(product([12,24,48,96],[2,3,4,5])),'modal controls')
                else:
                    ordered([int(e['retained'])for e in entries],[12,24,48],'energy controls')
                for e in entries:
                    check(F(e['rotating'])==g[n,H] and int(e['reference_H'])==H,'matched rotating value')
                    close(U*(F(e['gain'])/g[n,H]-1),F(e['relative_ppm']),'modal ratio','5e-10')
    for tag in ['reserve','border']:
        for r in get(tag,'enriched'):
            for a,b in [('energy','energy_ppm'),('nodal','nodal_ppm'),('damping_gain','damping_ppm')]:
                close(U*(F(r[a])/F(r['energy' if a=='damping_gain' else 'rotating'])-1),F(r[b]),'reduced coordinates '+a,'6e-10')
            check(abs(F(r['energy_ppm']))<F('7.94e-8') and max(tup(r,'residual','static_error'))<F('1e-10'),'energy coordinate solution')
            census['energy']+=1


def assess(base,label,census):
    from functools import lru_cache
    @lru_cache(None)
    def get(g,k):return read(base/(g+'_results')/label/(k+'.csv'))
    geometry(get)
    stat=peaks(get,census)
    precision(get,census)
    denom=get('peak','denominators')
    common=tup(denom[0],'low','high')
    check(F(denom[1]['high'])<common[0],'coarse common denominator')
    fine=reference(get,'mesh')
    check(F(get('mesh','path_Q')[0]['upper'])<fine[0],'fine common denominator')
    better=bound(fine,reference(get,'border'))
    rdata=get('radius','comparison')
    shared=[r for r in rdata if r['policy']=='retuned']
    printed=tup(shared[0],*COMMAND)
    check(all(abs(q-p)<=F('0.00005') and (q*10000).denominator==1 for p,q in zip(tup(stat,*COMMAND),printed,strict=True)),'parameter rounding')
    initial=int(shared[0]['shared_feasible_ppm'])
    outside=int(shared[0]['shared_excluded_ppm'])
    check(0<initial<F(stat['ppm'])<outside<1000,'coarse bracket')
    exclusion(get,'radius',outside,common,census)
    exclusion(get,'mesh',outside,fine,census)
    for a,b in zip(get('radius','witnesses'),get('mesh','witnesses'),strict=True):
        check(tup(a,'route','omega','Omega','sector','u','v')==tup(b,'route','omega','Omega','sector','u','v'),'same carriers across grids')
    records={g:scans(get,g,census)for g in GROUPS[1:]}
    bad={initial}
    fine_decision=[]
    reserve=get('reserve','trials')
    border=get('border','comparison')
    strict_upper=[]
    intersections=0
    check(len({tup(r,'route')for r in border})==2,'refined comparison')
    before=[int(t['ppm'])for t in reserve if t['decision']=='pass']
    check(len(before)==2 and before[0]==before[1],'coarse precision before refinement')
    target=int(border[0]['ppm'])
    for i in (0,1):
        def recv(group):
            return [r for r in records[group]if int(r['receiver'])==i]
        def select(g):return [r for r in get(g,'comparison')if int(r['route'])==i]
        item,=select('error')
        check(tup(item,*COMMAND)==tup(denom[i],*COMMAND),'separate commands')
        known,nominal,retuned=select('radius')
        check([s['policy']for s in (known,nominal,retuned)]==['separate','nominal','retuned'],'commands')
        for source in [known,nominal,retuned]:
            check(int(source['shared_excluded_ppm'])==outside and int(source['shared_feasible_ppm'])==initial,'coarse bracket agreement')
        separate=tup(item,*COMMAND)
        rem=check_family(get,'error',None,i,separate,common,census)
        data=[r for r in get('implementation','transfer')if int(r['receiver'])==i and int(r['method'])in (200,202,206,208)]
        box={at_corner(r,separate,1000):gains(r)for r in data}
        high=max(x[1]for x in box.values())
        check(rem==F(item['increment'])and F(item['ceiling'])==high+rem,'general interpolation bound')
        close(F(item['upper_pct']),100*((high+rem)/common[0]-1),'general cost')
        check(F(item['upper_pct'])<F('.08197') and F(item['shared_lower_pct'])>F('.10503'),'separation before corner test')
        check(winner(box,rem,known,common)=='pass' and tup(known,'u','v')==(1,-1),'separate guarantee')
        strict_upper.append(F(known['upper_pct']))
        check(F(known['upper_pct'])<=F('.08182'),'separate strict upper')
        pt=tup(nominal,*COMMAND)
        rem=check_family(get,'radius','0',i,pt,common,census)
        data=[r for r in get('channel','active')if int(r['route'])==i and tup(r,'u','v')in CORNERS]
        box={tup(r,'u','v'):tup(r,'lower','upper')for r in data}
        sign=(-1,1)if i==0 else (1,-1)
        check(winner(box,rem,nominal,common)=='exceeds' and tup(nominal,'u','v')==sign,'nominal adverse sign')
        rem=check_family(get,'radius','1',i,printed,common,census)
        box={at_corner(r,printed,initial):gains(r)for r in recv('radius')}
        check(winner(box,rem,retuned,common)=='pass' and tup(retuned,'u','v')==sign,'retuning')
        mesh,=select('mesh')
        rem=check_family(get,'mesh',None,i,printed,fine,census)
        box={at_corner(r,printed,initial):gains(r)for r in recv('mesh')}
        status=winner(box,rem,mesh,fine)
        check(status==('pass' if i else 'exceeds')and tup(mesh,'u','v')==sign,'mesh switch')
        check(tup(mesh,'n_el','H','radius_ppm','test_ppm')==(768,10,initial,outside),'mesh resolution')
        grouped=defaultdict(dict)
        oldvals={}
        for row in recv('reserve'):
            addr=tup(row,*COMMAND)
            radius=round(U*abs(addr[0]/printed[0]-1))
            key=at_corner(row,printed,radius)
            check(key not in grouped[radius]and addr not in oldvals,'reserve duplicates')
            grouped[radius][key]=gains(row)
            oldvals[addr]=gains(row)
        tests=[r for r in reserve if int(r['route'])==i]
        ordered([int(t['ppm'])for t in tests],grouped,'measured inward steps')
        for t in tests:
            ppm=int(t['ppm'])
            sub=grouped[ppm]
            if len(sub)==4:
                new=winner(sub,rem,t,fine,'decision')
            else:
                check(len(sub)==1 and sign in sub and t['level']=='point' and t['strict']=='0','single witness')
                check(sub[sign]==tup(t,'low','high'),'single point value')
                new=ratio(t,sub[sign],fine,'decision')
                check(new!='pass','a point cannot prove feasibility')
            if new=='exceeds':bad.add(ppm)
            if new=='open':census['unresolved_before']+=1
        test,=select('border')
        trial,=[r for r in reserve if r['route']=='0'and int(r['ppm'])==target]
        check(test['earlier_P']==trial['decision'] and tup(test,'earlier_P_low_pct','earlier_P_high_pct')==
              tup(trial,'lower_pct','upper_pct'),'unrounded original verdict')
        check(tup(test,'reference_low','reference_high')==better and tup(test,'coarse_reference_low','coarse_reference_high')==fine,'reference intersection')
        box={}
        for row in recv('border'):
            addr=tup(row,*COMMAND)
            u=at_corner(row,printed,target)
            x=gains(row)
            if addr in oldvals:
                x=bound(x,oldvals[addr])
                intersections+=1
            box[u]=x
        fine_decision.append(winner(box,rem,test,better,'decision'))
        check(tup(test,'u','v')==sign and F(test['effective_high_pct'])==F(test['upper_pct']),'refined adverse sign')
        census['corner_order']+=4
    first_bad=min(bad)
    check(fine_decision==['pass','pass'] and target+1==first_bad and target<=initial and
          all(tup(r,'initial_ppm','ppm','pass_ppm','fixed_out_ppm','domain_out_ppm','rechecks')==
              (initial,target,target,first_bad,outside,intersections)for r in border),'fixed and reoptimized limits')
    census['intersections']+=intersections
    lower=F(get('error','comparison')[0]['shared_lower_pct'])
    saved=(lower-max(strict_upper))*10000
    check(saved>=F('236.9731') and saved*common[0]/U>=F('.03255'),'continuous savings')
    return label,initial,target,first_bad,outside,str(float(saved)),str(float(1000-10000*max(F(t['upper_pct'])for t in border)))

def verify(base,verbose=True):
    base=Path(base).resolve(strict=True)
    for tag in GROUPS:
        folder=base/(tag+'_results')
        check(read(folder/'cases.csv')==[r for case in NAMES for r in read(folder/case/'comparison.csv')],tag+' aggregate')
    census=Counter()
    summary=[assess(base,name,census)for name in NAMES]
    expected=dict(slabs=7943,channels=216,fourier=576,periodic_forms=144,
                  covers=12,witness_rows=12,band_scans=129,multipliers=297,point_checks=99,
                  energy=144,derivatives=18,corner_order=24,intersections=10,unresolved_before=2)
    check(dict(census)==expected,census)
    if verbose:
        print('Continuous parameter checks',dict(census))
        print('case, coarse pass, fine pass, fine failure, all-command exclusion, gain floor and margin in ppm')
        for rec in summary:print(*rec)
    return dict(census),summary

if __name__=='__main__':
    verify(Path(__file__).resolve().parents[1]/'numerical')
