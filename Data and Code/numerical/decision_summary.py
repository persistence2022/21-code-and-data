from pathlib import Path
from decimal import Decimal as Q,ROUND_CEILING,ROUND_FLOOR
import argparse,csv,json,collections

HERE=Path(__file__).resolve().parent
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as s:
        return list(csv.DictReader(s))
def write(f,data):
    with f.open('w',encoding='utf-8-sig',newline='')as s:
        w=csv.DictWriter(s,fieldnames=data[0].keys())
        w.writeheader()
        w.writerows(data)
def percent(value,ceil):
    return ((Q(value)-1)*100).quantize(Q('0.0001'),rounding=ROUND_CEILING if ceil else ROUND_FLOOR)
def decision(base,dest):
    groups=['guided_routes','acquisition_results','precision_results','equal_observations','exact_control','length_effect']
    paths=[f.parent for g in groups for f in sorted((base/g).rglob('transfer.csv')) if 'pilot' not in f.relative_to(base).parts]
    assert len(paths)==51
    level=Q(str(json.loads((HERE/'guides'/'protocol.json').read_text(encoding='utf8'))['analysis_loss_pct']))
    out=[]
    for folder in paths:
        key=folder.relative_to(base).as_posix()
        opts={int(q['owner']):q for q in read(folder/'optimum.csv')}
        o=opts[2]
        x,y=Q(o['lower']),Q(o['upper'])
        assert x<=y
        flag='above' if 100*(x-1)>level else ('below' if 100*(y-1)<level else 'unresolved')
        transfers=read(folder/'transfer.csv')
        for n in (0,1,2):
            u=[q for q in transfers if int(q['method'])==0 and int(q['owner'])==n]
            assert len(u)==2 and {r['receiver']for r in u}=={'0','1'}
            assert all(abs(Q(q[k])-Q(opts[n][k]))<Q('1e-9')for q in u for k in ['k_kNm','d_kNsm'])
        out.append(dict(branch=key,case=folder.name,
            loss_lower_pct=percent(x,False),loss_upper_pct=percent(y,True),level_pct=level,status=flag,
            k_guided_kNm=opts[0]['k_kNm'],d_guided_kNsm=opts[0]['d_kNsm'],
            k_straight_kNm=opts[1]['k_kNm'],d_straight_kNsm=opts[1]['d_kNsm'],
            k_shared_kNm=o['k_kNm'],d_shared_kNsm=o['d_kNsm'],
            guided_min_um_N_lo=opts[0]['lower'],guided_min_um_N_hi=opts[0]['upper'],
            straight_min_um_N_lo=opts[1]['lower'],straight_min_um_N_hi=opts[1]['upper'],
            shared_ratio_lo=o['lower'],shared_ratio_hi=o['upper']))
    write(dest/'shared_settings.csv',out)
    lookup={q['branch']:q for q in out}
    links={}
    for branch in lookup:
        if branch.startswith('precision_results/'):
            links['acquisition_results/'+branch.split('/',1)[1]]=branch
        if branch.startswith('length_effect/tight_'):
            links[('exact_control/length'if 'tight_length' in branch else 'length_effect/stiffness')+'/'+branch.split('/')[-1]]=branch
    assert len(links)==5
    chosen=[]
    for branch in lookup:
        if branch in links.values():continue
        best=links.get(branch,branch)
        a,b=lookup[branch],lookup[best]
        assert Q(b['shared_ratio_hi'])>=Q(a['shared_ratio_lo'])and Q(b['shared_ratio_lo'])<=Q(a['shared_ratio_hi'])
        chosen.append(dict(case=a['case'],model=branch.rsplit('/',1)[0],selected=best,
            shared_low_pct=b['loss_lower_pct'],shared_high_pct=b['loss_upper_pct'],level_pct=level,status=b['status'],
            k_kNm=b['k_shared_kNm'],d_kNsm=b['d_shared_kNsm']))
    write(dest/'selected_bounds.csv',chosen)
    assert all(t['status']!='unresolved'for t in chosen)
    print(len(out),'branches',len(chosen),'selected',collections.Counter(r['status']for r in chosen))
    contacts=[]
    for t in chosen:
        if not t['model'].startswith('acquisition_results/'):continue
        c=read(base/t['model']/t['case']/'contact.csv')[0]
        contacts.append(dict(case=t['case'],stage=c['stage'],method=c['kind'],critical_pct=c['critical_pct'],
            crosscheck_pct=c['check_pct'],guided_R_nmN=Q(c['guided_ta'])*10**9,straight_R_nmN=Q(c['alt_ta'])*10**9,
            **{k:v for k,v in t.items() if k not in ['case','model']}))
    assert len(contacts)==12
    write(dest/'contacts.csv',contacts)
    design=[]
    for q in read(base/'displacement'/'exchange'/'critical.csv'):
        r=[t for t in read(base/'displacement'/'formal'/'designs.csv')if t['stage']==q['stage']and t['match']==q['match']]
        lo,hi=min(r,key=lambda r:Q(r['eps_pct'])),max(r,key=lambda r:Q(r['eps_pct']))
        assert Q(lo['eps_pct'])==0 and Q(hi['eps_pct'])==5
        assert abs(Q(lo['position_m'])-Q(q['nominal_m']))<Q('1e-4')
        assert abs(Q(hi['position_m'])-Q(q['robust_m']))<Q('1e-4')
        design.append(dict(stage=q['stage'],match=q['match'],x0_m=q['nominal_m'],limit0_nmN=lo['half_gap_nmN'],
            switch_pct=q['eps_pct'],x_outer_m=q['outer_m'],x_inner_m=q['inner_m'],switch_limit_nmN=q['half_gap_nmN'],
            x5_m=q['robust_m'],limit5_nmN=q['robust_worst_nmN'],x0_collapse_pct=q['nominal_collapse_pct']))
    write(dest/'locations.csv',design)
def diagnostics(base,checks,dest):
    data=read(checks/'checks.csv')
    assert len(data)==2574
    counts=collections.defaultdict(list)
    seen={}
    for t in data:
        f=base/t['geometry']
        i=t['receiver']
        if (f,i)not in seen:
            pair=tuple((r['x_m'],r['e_m'])for r in read(f/'geometry.csv') if r['profile']==i and r.get('calibration','fe')=='fe')
            cfg=next(r for r in read(f/'device.csv') if r['role']==i)
            seen[f,i]=(pair,*(cfg[k]for k in ['kc_Nm','mc_kg','mi_kg']))
        t['id']=(t['div'],*seen[f,i],t['k_kNm'],t['d_kNsm'],t['Omega'])
        counts[t['branch'].split('/')[0]].append(t)
    def row(k,h):
        return dict(branch=k,tables=len({r['branch']for r in h}),settings=sum(int(r['controlling'])for r in h),
            checks=len(h),unique_full_records=len({r['id']for r in h}),
            max_rho=max(float(r['rho'])for r in h),max_modal_change=max(float(r['mode_change'])for r in h),
            max_step_change=max(float(r['step_change'])for r in h),
            max_relative_gain_difference=max(float(r['rel_gain_change'])for r in h if r['rel_gain_change']),
            exceptions=sum(int(r['within_diagnostics'])!=1 for r in h))
    lines=[row(k,h)for k,h in counts.items()]+[row('all',data)]
    write(dest/'stability.csv',lines)
    print(lines[-1])
def main():
    if __import__('sys').flags.optimize:raise RuntimeError('Keep assertions enabled')
    p=argparse.ArgumentParser()
    p.add_argument('base',type=Path)
    p.add_argument('dest',type=Path)
    p.add_argument('--checks',type=Path,help='Full supplementary stability results')
    a=p.parse_args()
    base,dest=a.base.resolve(),a.dest.resolve()
    if dest.is_relative_to(HERE)or dest.is_relative_to(base):raise ValueError('Use a dedicated directory outside the source tree and results')
    dest.mkdir(parents=True,exist_ok=True)
    decision(base,dest)
    if a.checks:diagnostics(base,a.checks,dest)
if __name__=='__main__':
    main()
