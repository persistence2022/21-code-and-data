from pathlib import Path
from collections import Counter
import sys,csv,hashlib,math,argparse,statistics
def check(ok,context):
    if not ok:raise ArithmeticError(context)
def val(r,k):return float(r[k])
def close(x,y,tol=1e-10):return math.isclose(float(x),float(y),rel_tol=tol,abs_tol=tol)
def table(p):
    with p.open('rt',encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def digest(f):
    with f.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def require_file(root,tag,n=None):
    f=root/(tag+'.csv')
    rows=table(f)
    check(rows and (n is None or len(rows)==n),(tag,len(rows),n))
    return rows
def active(root):
    get=lambda k,n=None:require_file(root,k,n)
    for p in root.rglob('*.csv'):
        lines=table(p)
        check(len(lines)>0,p)
        check(all(v is not None and v.lower()not in ('nan','inf','-inf') for q in lines for v in q.values()),p)
    for k in ('pilot/geometry/closure','pilot/readout/8/reference','pilot/verification/witness_check',
          'pilot/coupling/G0T0/decision','pilot/transfer/matrix','pilot/ports/port_witness',
          'pilot/preload/preload','pilot/speed/speed_levels'):get(k)
    check(all(r['passed']=='1'for r in get('tests/identities/identities',4)),'unit controls')
    check(all(r['identical']=='1'for r in get('tests/cache/cache',2)),'reuse')
    for r in get('tests/operators/operator_tests',8):
        check(max(val(r,k)for k in ('relative_matrix','relative_gain'))<1e-9 and
              max(val(r,k)for k in ('residual','symmetry'))<1e-10,r)
    for r in get('tests/factors/factored_vs_direct_coordinates',6):
        check(max(val(r,k)for k in ('relative_matrix','relative_gain'))<1e-9,r)
    for n in (8,12):
        for r in get('tests/length/fd_'+str(n),6):
            check(val(r,'scaled_error')<2.e-7 and val(r,'first_error')<1.e-8,r)
    counts=get('fields/counts',1)[0]
    check([int(counts[k])for k in ('transfer_tables','rows','checks')]==[56,948,2844],counts)
    ids=get('fields/setting_groups',948)
    group=Counter(r['setting_id']for r in ids)
    check(all(group[r['setting_id']]==int(r['multiplicity'])for r in ids),'multiplicities')
    check(len(group)==int(counts['exact_settings']),'setting count')
    for r in get('fields/offsets',24):
        check(close(r['root_abs_m'],abs(val(r,'root_signed_m')))and
            close(r['max_offset_abs_m'],max(abs(val(r,t+'_signed_m'))for t in ('root','guide1','guide2','tip'))),r)
    for r in get('fields/sensor_SI'):
        check(close(val(r,'guided_m_per_N')-val(r,'straight_m_per_N'),val(r,'delta_nm_per_N')*1e-9,1e-16),r)
    pts=get('verification/witness_check',948)
    check(len({(r['branch'],r['owner'],r['receiver'],r['method'])for r in pts})==948,'joins')
    for r in pts:
        gain=val(r,'same_point_um_N')
        check(val(r,'low_um_N')-1.e-8<=gain<=val(r,'high_um_N')+1.e-8,r)
        check(close(abs(val(r,'mbc_um_N')/gain-1.),val(r,'rel_to_point'),1.e-13),r)
        check(val(r,'rel_to_point')<2.e-5 and r['pass_point']=='1'and val(r,'residual')<1.e-10,r)
    for r in get('geometry/closure',3):
        pre='geometry/'+r['calibration']+'/'
        cases=get(pre+'sign_cases',32)
        check(len(set(t['signs']for t in cases))==32 and
            {t['route']for t in cases if t['closed']=='1'}=={'P','Q'} and
            sum(int(t['closed'])for t in cases)==2,'signs')
        check(all(val(t,'geometric_radius_m')+1e-8>=val(t,'closure_radius_m')for t in cases),pre)
        check(0<val(r,'critical_length_m')<=val(r,'geometric_threshold_m')and val(r,'high_precision_difference_m')<1e-9,r)
        check(close(val(r,'reaction_margin'),max(val(t,'signed_half_gap')for t in get(pre+'reaction',8))),r)
    print('Distinct settings',len(group),'of',len(pts),'operator calls',sum(int(r['new_operator'])for r in pts),
          'maximum relative point error',max(val(r,'rel_to_point')for r in pts))
    for n in ('8','12'):
        folder='readout/'+n+'/'
        r=get(folder+'switch',1)[0]
        check(val(r,'balance_left')>0.>val(r,'balance_right')and val(r,'slope_separation_nm_N')>0.,r)
        rows=get(folder+'reference',8)
        for q in rows:
            check(val(q,'abs_change_nm_N')<.001 and val(q,'lp_gap_error_nm_N')<1e-6,q)
            a,b=sorted(val(q,k)for k in ('p_nm_N','q_nm_N'))
            eta=val(q,'eta')
            t=max(0.,b-a*(1.+eta)/(1.-eta))/(2.*(1.+val(q,'relative_force')))
            check(close(t,q['strict_half_nm_N']),q)
        check(close(rows[-1]['strict_half_nm_N'],rows[-2]['strict_half_nm_N']),'independent loading')
        get(folder+'lp')
    names=['G0T0','G0T1','G1T0','G1T1']
    checks=0
    for group_name,keys in [('coupling',names),('preload',['n384_e100','n384_e500','n576_e100','n576_e500'])]:
        for name in keys:
            pre=group_name+'/'+name+'/'
            final=[r for r in get(pre+'boxes')if r['final']=='1']
            check(len(final)==3 and all(abs(val(v,'area')-260000.)<1.e-5 for v in final),pre)
            opt=get(pre+'optimum',3)
            check(all(val(r,'lower')<=val(r,'upper') for r in opt),pre+'bounds')
            check(val(opt[2],'lower')>1.,pre)
            for row in get(pre+'witnesses'):
                check(val(row,'lower')-1e-8<=val(row,'complete')<=val(row,'upper')+1.e-8,row)
            for row in get(pre+'transfer',8):
                check(close(100*(val(row,'gain_high')/val(row,'best_lo')-1),row['loss_high_pct']),row)
            if group_name=='coupling':
                peak=get(pre+'peaks',36)
                for line in peak:
                    others=[val(q,'upper')for q in peak if q!=line and q['setting']==line['setting']and q['route']==line['route']]
                    check(len(others)==8 and (val(line,'lower')>max(others))==bool(int(line['unique'])),line)
            else:
                geo=get(pre+'initial_balance',2)
                check(min(val(r,'stiffness_min_ratio')for r in geo)>0.,pre)
                for a in get(pre+'nodal_svd',6):check(val(a,'sigma_min')>0,pre)
    for g,keys in [('coupling',names),('transfer',names),('preload',['n384_e100','n384_e500','n576_e100','n576_e500'])]:
        for name in keys:
            pre=g+'/'+name+'/'
            rows=[r for r in get(pre+'periodic')if r['accepted']=='1']
            check(len(rows)==24 and sum(int(r['frequency_checked'])for r in rows)==8,pre)
            check(max(val(r,'rho')+val(r,'mode_change')+val(r,'step_change')for r in rows)<1.,pre)
            check(max(val(r,'relative_difference')for r in rows if r['frequency_checked']=='1')<2e-5,pre)
            checks+=len(rows)
    for r in get('transfer/matrix',16):
        check(val(r,'extra_low_pp')<=val(r,'extra_high_pp') and
            close(r['extra_low_pp'],max(0.,val(r,'low_pct')-val(r,'optimum_high_pct'))),r)
    traces=get('ports/port_sweep',324)
    for z in traces:
        check(close(val(z,'P_um_N')-val(z,'Q_um_N'),sum(val(z,k+'_um_N')for k in ['C','A','H']),1e-9),z)
        check(max(val(z,k)for k in ('matrix_residual','vector_residual','gain_residual','resolvent'))<1.e-9,z)
    for z in get('ports/port_witness',2):
        h=[k for k in get('ports/harmonics',34)if k['target']==z['target']]
        for m in 'CAH':check(close(sum(val(t,m+'_signed')for t in h),z[m+'_um_N'],1e-9),m)
    speeds=get('speed/speed_levels',4);check([int(r['speeds'])for r in speeds]==[3,10,34,66],speeds)
    for z in speeds:check(val(z,'inherited_lower_pct')<=val(z,'candidate_upper_pct'),z)
    for z in get('speed/factorization',132):check(val(z,'sigma_min')>0.,z)
    check(len([r for r in get('speed/periodic_steps')if r['accepted']=='1'])==264,'extra stability')
    for z in get('speed/checks',264):
        check(val(z,'rel')<2.e-5 and val(z,'rho')<1.,z)
    for z in get('speed/channels',792):check(val(z,'left')==5 and val(z,'right')==9 and val(z,'low')<=val(z,'high'),z)
    print('Transfer, coupling and preload checks',checks,'speed checks',264)
    print('All additional controls passed',len(list(root.rglob('*.csv'))),'CSV files')

def verify_changes(root):

    for name,ne,omegas in [
        ('pilot',[(384,6)],[1.0425]),
        ('full',[(384,6),(576,8),(576,10),(768,10)],
         [.75,1.02625,1.034375,1.0425,1.050625,1.05875,1.066875,1.27])]:
        home=root/name
        grid={(n,h,w,r) for n,h in ne for w in omegas for r in (0,1)}
        key=lambda z:(int(z['n_el']),int(z['H']),val(z,'speed'),int(z['route']))
        case=lambda z:(key(z),int(z['sector']))
        bounds=require_file(home,'sector_bounds',len(grid)*3)
        order=require_file(home,'ranking',len(grid))
        mbc=require_file(home,'mbc')
        g={case(z):z for z in bounds}
        check(set(g)=={(i,s)for i in grid for s in (1,2,3)},name+' sector completeness')
        check({key(z)for z in order}==grid,name+' speed completeness')
        check(len({(z['k_kNm'],z['d_kNsm']) for z in bounds+order+mbc})==1,name+' frozen setting')
        check(len({(case(z),z['keep']) for z in mbc})==len(mbc),'duplicated modal controls')
        check({case(z)for z in mbc}==set(g),'failed pairing')
        for r in bounds:
            check(r['accepted']=='1' and val(r,'first')==5 and val(r,'last')==9 and
                  5<=val(r,'omega')<=9 and val(r,'residual')<1e-10 and
                  val(r,'lower')-1e-8<=val(r,'full')<=val(r,'upper')+1e-8 and
                  close(abs(val(r,'mbc')/val(r,'full')-1),r['rel'],1e-12)and val(r,'rel')<=2e-5,r)
            picks=[v for v in mbc if case(v)==case(r)]
            check([int(m['keep'])for m in picks]==[24,48,64][:len(picks)] and
                 all(float(m['rel'])>2e-5 for m in picks[:-1]) and
                 all(close(m['point'],r['full'])and close(m['omega'],r['omega'])and
                     close(abs(val(m,'mbc')/val(m,'point')-1),m['rel'],1e-12)for m in picks) and
                 all(close(picks[-1][k],r[k])for k in ('keep','mbc','rel')),case(r))
        margins=[]
        for row in order:
            rows=[g[key(row),j]for j in (1,2,3)]
            a,b,c=rows
            top=max(rows,key=lambda r:val(r,'lower'))
            gap=val(top,'lower')-max(val(q,'upper')for q in rows if q is not top)
            check(close(row['margin'],gap) and
                 int(row['controlling'])==(int(top['sector']) if gap>0 else 0) and
                 close(row['max_gain_low'],val(top,'lower')) and
                 close(row['max_gain_high'],max(val(q,'upper')for q in rows)) and
                 close(row['upper_minus_collective_low'],val(c,'lower')-val(a,'upper')) and
                 close(row['upper_minus_collective_high'],val(c,'upper')-val(a,'lower')),row)
            if val(row,'speed')in [1.0425,1.050625]:
                check(int(row['controlling'])==[3,1][int(row['route'])] and gap>0,'sector change')
                margins.append(gap)
        print(name,'verified channels',len(bounds),'max MBC difference',max(val(r,'rel')for r in bounds),
              'minimum intermediate-speed separation',min(margins))

def compare(a,b):
    files=lambda root:{p.relative_to(root)for p in root.rglob('*.csv')}
    check(files(a)==files(b),'File set')
    differences=0
    for f in files(a):
        if digest(a/f)==digest(b/f):continue
        differences+=1
        u,v=table(a/f),table(b/f)
        check(len(u)==len(v),f)
        for p,q in zip(u,v):
            check(p.keys()==q.keys(),f)
            for k in p:
                if p[k]==q[k]:continue
                if str(f).replace('\\','/') in ['tests/operators/operator_tests.csv','tests/cache/cache.csv']and k.endswith('_s'):continue
                check(close(p[k],q[k],2e-12),(f,k,p[k],q[k]))
    print('Archive comparison',len(files(a)),'files, changed digests',differences)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--archive',type=Path,required=True)
    ap.add_argument('--compare',type=Path)
    ap.add_argument('--channels',action='store_true',help='Check channel refinement only')
    a=ap.parse_args()
    fn=verify_changes if a.channels else active
    fn(a.archive)
    if a.compare:fn(a.compare);compare(a.archive,a.compare)
