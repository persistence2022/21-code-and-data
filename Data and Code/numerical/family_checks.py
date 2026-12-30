from review_checks import *
from itertools import product
import collections

def proof(root):
    tests=require_file(root,'tests/module_checks',12)
    for k,t in [('nodal_error',1e-10),('jacobian_error',1e-10),
                ('derivative_error',1e-10),('gauss24_vs_48',1e-11),('scaled_residual',1e-10)]:
        check(max(abs(val(r,k)) for r in tests)<t,k)
    check(min(val(r,'singular_min')for r in tests)>0,'regular Jacobian at test points')
    for tag,m,n in [('inclusion_pilot',6,26),('inclusion',256,242)]:
        folder=root/tag
        for fun in ['integral','discrete']:
            coeff=require_file(folder,'coefficients_'+fun,293)
            check(len({(r['parameter'],r['row'],r['col'])for r in coeff})==293,'coefficient indices')
            check(all(val(r,'value').hex()==r['binary64'] for r in coeff),'coefficient identity')
            boxes=[r for r in require_file(folder,'inclusion',m) if r['metric']==fun]
            path=[r for r in require_file(folder,'path',n) if r['metric']==fun]
            stats=[r for r in require_file(folder,'summary',2) if r['metric']==fun]
            check(len(stats)==1 and int(stats[0]['connected'])==int(m==256),'path type')
            check(len(boxes)==m//2 and len(path)==n//2,(tag,fun))
            for b in boxes:
                i=int(b['index'])
                check(val(b,'center_2')>val(b,'box_radius')>=.0008,'orientation')
                check(max(val(b,'image_radius_ratio'),val(b,'contraction'))<1 and val(b,'connect_margin')>0,'inclusion')
                check(0<val(b,'inertia_low')<=val(b,'inertia_high'),'inertia')
                check(val(b,'offset_min')>0 and val(b,'chord_max')<.5 and val(b,'angle_max_deg')<15,'geometry')
                check(val(b,'lower_m')<=1.2*i/128+1e-15 and val(b,'upper_m')>=1.2*(i+1)/128-1e-15,'slab')
            if m==256:
                check([int(r['index'])for r in boxes]==list(range(128)),'slab indices')
                check(all(val(a,'upper_m')>=val(b,'lower_m')for a,b in zip(boxes,boxes[1:])),'adjacency')
                check(val(boxes[0],'lower_m')==0 and val(boxes[-1],'upper_m')>=1.2,'amplitude domain')
                for key,raw,fn in [('contraction','contraction',max),('ratio','image_radius_ratio',max),
                        ('min_margin','connect_margin',min),('inertia_low','inertia_low',min),('inertia_high','inertia_high',max),
                        ('min_offset','offset_min',min),('max_chord','chord_max',max),('max_angle','angle_max_deg',max)]:
                    check(close(stats[0][key],fn(val(r,raw)for r in boxes),1e-14),key)
                zz=[r for r in require_file(root,'replay/integer_replay',256)if r['metric']==fun]
                check(len(zz)==128,'replay')
                for i,v in enumerate(zz):
                    check(int(v['slab'])==i and val(v,'overlap_lower')>0,'replay join')
                    check(0<val(v,'moment_slope_lower')<=val(v,'moment_slope_upper'),'replay sign')
                    check(max(val(v,'lipschitz_upper'),val(v,'image_ratio_upper'))<1,'replay image')
            for j,r in enumerate(path):
                a=val(r,'amplitude_m')
                check(close(a,1.2*j/(len(path)-1),1e-14),'station')
                check(abs(val(r,'scaled_residual'))<1e-10 and val(r,'singular_min')>0,'path residual')
                check(close(a*val(r,'moment_per_m_nm_s2_per_N_m'),r['moment_nm_s2_N'],1e-11),'inertia identity')
                if m==256:
                    b=boxes[min(127,int(a*128/1.2))]
                    check(val(b,'inertia_low')<=val(r,'moment_per_m_nm_s2_per_N_m')<=val(b,'inertia_high'),'point inclusion')
                    check(all(abs(val(b,'center_'+str(i))-val(r,k))<=val(b,'box_radius')
                           for i,k in enumerate(['mean_m','u1','u2','u3','u4'])),'box center')
    print('Two calibrations on 128 adjacent slabs each. Integer replay, geometry and sampled path verified.')

def decision(folder,ne,mm,focus):
    def eq(x,y,msg,tol=1.e-10):check(close(x,y,tol),(folder,msg,x,y))
    q=require_file(folder,'decision',1)[0]
    check(int(q['n_el'])==ne and int(q['H'])=={384:6,576:8}[ne],'resolution')
    check(q['metric']=='integral'and int(q['projection'])==(6 if focus else 4)and int(q['tight'])==focus,'configuration')
    eq(q['amplitude_m'],mm/1000.,'amplitude')
    check(val(q,'scaled_residual')<1e-10 and val(q,'moment_nm_s2_N')>0,'static matching')
    gs=require_file(folder,'geometry',16)
    p,t=[[r for r in gs if int(r['profile'])==i]for i in (0,1)]
    check(len(p)==len(t)==8,'nodes')
    for i in range(8):
        eq(p[i]['x_m'],t[i]['x_m'],'station')
        eq(val(p[i],'e_m')+val(t[i],'e_m'),.6 if i==7 else 2*val(q,'mean_m'),'reflection')
        if i in (0,1,6,7):eq(p[i]['e_m'],t[i]['e_m'],'fixed end offsets')
        if i:
            eq(abs(val(p[i],'e_m')-val(p[i-1],'e_m')),abs(val(t[i],'e_m')-val(t[i-1],'e_m')),'span rise')
    eq(math.dist([val(r,'e_m') for r in p],[val(r,'e_m') for r in t]),2*mm/1000.,'separation')
    aa,bb=require_file(folder,'static',2)
    for k in ('exact_aa','exact_ta','path_m','beta'):
        eq(aa[k],bb[k],'static '+k,1e-13 if k.startswith('exact')else 1e-10)
    eq(1e9*val(aa,'exact_aa'),q['self_nm_N'],'self',1e-9)
    eq(1e9*val(aa,'exact_ta'),q['cross_nm_N'],'cross',1e-9)
    for u in (aa,bb):
        check(val(u,'work_error')<1e-10 and val(u,'max_chord_fraction')<.5 and val(u,'max_angle_deg')<15,'work or geometry')
    opt={int(r['owner']):r for r in require_file(folder,'optimum',3)}
    boxes=[r for r in require_file(folder,'boxes') if int(r['final'])]
    check(sorted(int(r['owner'])for r in boxes)==[0,1,2],'three final covers')
    for b in boxes:
        z=opt[int(b['owner'])]
        for k in ('lower','upper','area','leaves','depth'):eq(z[k],b[k],'cover '+k)
        eq(z['area'],2000*(210-80),'parameter area',1e-11)
        check(0<val(z,'lower')<=val(z,'upper') and 0<=val(z,'k_kNm')<=2000 and 80<=val(z,'d_kNsm')<=210,'admissible')
    for k,b in [('lower','low'),('upper','high')]:
        for i,name in enumerate(['p','q']):eq(q[name+'_'+b],opt[i][k],'denominator')
        eq(q[k+'_pct'],100*(val(opt[2],k)-1),'joint interval')
    bands=collections.defaultdict(list)
    for r in require_file(folder,'bands',9*int(q['scans'])):
        check(val(r,'left')==5 and val(r,'right')==9 and val(r,'gap')==0,'carrier coverage')
        check(5<=val(r,'omega')<=9 and 0<=val(r,'lo')<=val(r,'hi'),'band')
        bands[int(r['run'])].append(r)
    for sub in bands.values():
        check(sorted((val(r,'Omega'),int(r['sector']))for r in sub)==list(product([.75,1.,1.27],[1,2,3])),'speed and sector')
    cases=require_file(folder,'transfer',8)
    key=lambda r:tuple(int(r[k])for k in ('method','owner','receiver'))
    lookup={key(r):r for r in cases}
    check(set(lookup)==set(product([0],range(3),range(2)))|set(product([1],[2],range(2))),'cases')
    for (met,o,j),r in lookup.items():
        origin=opt[o]if not met else q
        sub=bands[int(r['scan'])]
        check(all(int(b['route'])==j for b in sub),'receiver')
        for k in ('k_kNm','d_kNsm'):
            eq(r[k],origin[('fixed_'if met else '')+k],'source setting')
            for b in sub:eq(r[k],b[k],'band setting')
        for f1,f2,f3 in [('low','lo','lower'),('high','hi','upper')]:
            eq(r['gain_'+f1],max(val(b,f2) for b in sub),'max over sectors')
            eq(r['best_'+f2],opt[j][f3],'receiver baseline')
        eq(r['loss_low_pct'],100*max(0.,val(r,'gain_low')/val(r,'best_hi')-1.),'transfer low')
        eq(r['loss_high_pct'],100*(val(r,'gain_high')/val(r,'best_lo')-1.),'transfer high')
        if not met and o!=j:
            prefix={0:'P_on_Q',1:'Q_on_P',2:'shared_on_'+('P'if j==0 else 'Q')}[o]
            for k in ('loss_low_pct','loss_high_pct','omega','Omega','sector'):
                eq(r[k],q[prefix+'_'+k],'transfer summary')
    for k,prefix in [('low','lower'),('high','upper')]:
        eq(q['fixed_'+prefix+'_pct'],max(val(lookup[1,2,j],'loss_'+k+'_pct')for j in (0,1)),'fixed')
    rows=[r for r in require_file(folder,'periodic')if int(r['accepted'])]
    check(len(rows)==24 and {(key(r),val(r,'Omega')) for r in rows}==set(product(lookup,[.75,1.,1.27])),'periodic completeness')
    active=[r for r in rows if int(r['frequency_checked'])]
    check(len(active)==8 and set(map(key,active))==set(lookup),'harmonic checks')
    for r in rows:
        s=lookup[key(r)]
        for k in ('k_kNm','d_kNsm'):eq(r[k],s[k],'periodic setting')
        dr,du=val(r,'mode_change'),val(r,'step_change')
        check(0<=dr<=5.e-4 and 0<=du<=5.e-5 and 0<=val(r,'rho')<1-dr-du,'periodic screen')
        if int(r['frequency_checked']):
            for k in ('Omega','omega','sector'):eq(r[k],s[k],'witness')
            check(val(s,'gain_low')-1e-8<=val(r,'point_um_N')<=val(s,'gain_high')+1.e-8,'ordinate')
            eq(abs(val(r,'mbc_um_N')/val(r,'point_um_N')-1),r['relative_difference'],'MBC')
            check(val(r,'relative_difference')<=2e-5,'harmonic check')
    eq(q['rho_max'],max(val(r,'rho')for r in rows),'stability summary')
    eq(q['max_point_error'],max(val(r,'relative_difference')for r in active),'harmonic summary')
    return q

def audit(root):
    proof(root)
    decision(root/'pilot'/'original',384,600,False)
    reg=require_file(root,'amplitude',8)
    local=require_file(root,'focus/focus',12)
    for mm,r in zip(range(150,1201,150),reg):
        f=root/('a%04d'%mm)
        q=decision(f/'original',576,mm,False)
        if val(q,'lower_pct')<=.1<val(q,'upper_pct'):q=decision(f/'tight',576,mm,True)
        check(r==q==require_file(f,'decision',1)[0],'amplitude extraction')
    plan=[(384,v)for v in (750,780,810,900)]+[(576,v)for v in [*range(750,811,10),900]]
    for (ne,mm),r in zip(plan,local,strict=True):
        q=decision(root/'focus'/('n%d_a%04d'%(ne,mm)),ne,mm,True)
        check(r==q,'focus extraction')
        if ne==576 and mm in (750,900):
            s=reg[mm//150-1]
            check(max(val(s,'lower_pct'),val(q,'lower_pct'))<=min(val(s,'upper_pct'),val(q,'upper_pct')),'same-model overlap')
    print('Pilot, eight regular and twelve focused calculations. Receiver, cover and stability extraction verified.')
    for r in local:
        print(r['n_el'],r['amplitude_m'],r['lower_pct'],r['upper_pct'])

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--archive',type=Path,required=True)
    ap.add_argument('--compare',type=Path)
    args=ap.parse_args()
    audit(args.archive)
    if args.compare:
        audit(args.compare)
        compare(args.archive,args.compare)

