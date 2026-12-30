from pathlib import Path
import csv,math,hashlib,sys,json,argparse,collections,itertools,importlib.util
HERE=Path(__file__).resolve().parent;BASE=HERE.parent
ref=importlib.util.spec_from_file_location('guide_checks',BASE/'guides'/'verify.py')
g=importlib.util.module_from_spec(ref);ref.loader.exec_module(g)
sha,table,meta,close=g.sha,g.table,g.meta,g.close
cfg=meta(BASE/'equal'/'equality.json')
tips=cfg['tip_projection_m']
IDs=[str(round(100*h))for h in tips]

def reference(folder,recursive=False):
    import csv,hashlib
    root=Path(__file__).resolve().parents[2]
    with (root/'Files.csv').open(encoding='utf-8-sig',newline='') as stream:
        expected={r['File']:r['SHA256'] for r in csv.DictReader(stream)}
    selected=folder.rglob('*.csv') if recursive else folder.glob('*.csv')
    hashes={}
    for f in selected:
        with f.open('rb') as fp:
            val=hashlib.file_digest(fp,'sha256').hexdigest()
        assert f.resolve().is_relative_to(root) and val==expected[f.relative_to(root.parent).as_posix()]
        hashes[f.relative_to(folder).as_posix()]=val
    assert hashes
    return hashes

def text_table(folder,file):
    with (folder/(file+'.csv')).open(encoding='utf8')as f:return list(csv.DictReader(f))
def geometry(t):
    base=t/'design_primary'
    data=table(base,'single');assert len(data)==72
    single=collections.Counter()
    for r in data:
        code='residual'if not r['matched']else'trivial'if not r['distinct']else'side'if not r['same_side']else'size'if not r['within']else'eligible'
        single[code]+=1
        assert int(code=='eligible')==r['eligible']
    print('One turn',dict(single))
    full=text_table(base,'attempts')
    assert len(full)==153*4*31
    seen=set();best={};total=collections.Counter();counts=collections.Counter()
    for row in full:
        tip=float(row['tip']);i,j,ph=[float(row[k])for k in ['x1','x2','phase']]
        target=tip,i,j,ph
        assert i<j and target not in seen and ph in range(1,32)
        seen.add(target)
        start=float(row['seed_min'])>=0. and float(row['seed_frac'])<=.5
        if start:
            assert row['status']!='start_geometry'
            r={k:float(v)for k,v in row.items()if v and k!='status'}
            assert all(map(math.isfinite,r.values()))
            expected='root'if max(r['residual'],r['phase_error'])>1.e-10 else'trivial'if r['gap']<=1.e-4 else'geometry'if min(r['e0'],r['e1'],r['e2'],r['e3'])<0. or r['max_fraction']>.5 else'angle'if r['max_angle']>15. else'rank'if min(r[k]for k in ['rank_straight','rank_port','port_rank','jac_rank'])<=1.e-10 else'eligible'
            assert expected==row['status']
        else:assert row['status']=='start_geometry'
        counts[row['status']]+=1
        if row['status']=='eligible':
            total[tip,i,j]+=1
            if tip not in best or float(row['gap'])>float(best[tip]['gap']):best[tip]=row
    assert [best[z]for z in tips]==text_table(base,'selected')
    pairs=table(base,'station_pairs');assert len(pairs)==612
    for r in pairs:
        assert r['count']==total[r['tip'],r['x1'],r['x2']]
        assert min(r['rank_straight'],r['rank_port'])>1.e-10
    print('Two turns',len(full),dict(counts),'selected distance',[round(float(best[x]['gap']),8)for x in tips])
def rowcheck(path):
    gdata=table(path,'geometry')
    for tag in set(z.get('calibration','fe')for z in gdata):
        for j in (0.,1.):
            z=[v for v in gdata if v.get('calibration','fe')==tag and v['profile']==j]
            assert len(z)==4 and all(0<=w['e_m']<=.5*w['chord_m']for w in z)
            dirs=[(0.,0.)];length=0.
            for u,v in zip(z,z[1:]):
                dx=v['x_m']-u['x_m'];dy=v['e_m']-u['e_m'];r=math.hypot(dx,dy)
                assert dx>0 and abs(math.degrees(math.atan2(dy,dx)))<=15.
                dirs.append((dx/r,dy/r));length+=r
            dirs.append((0.,0.))
            for k,v in enumerate(z):
                fx=dirs[k+1][0]-dirs[k][0];fy=dirs[k+1][1]-dirs[k][1]


                assert max(abs(v['fx']-fx),abs(v['fy']-fy),abs(v['M_m']+fx*v['e_m']))<1.e-13
            stat=next(v for v in table(path,'static')if v.get('calibration','fe')==tag and v['profile']==j)
            close(stat['path_m'],length)
            assert abs(sum(v['fy']for v in z))<1.e-10
            assert abs(sum(v['M_m']+v['x_m']*v['fy']for v in z))<1.e-10
        r=[v for v in table(path,'static')if v.get('calibration','fe')==tag]
        if tag!='frozen':
            ks=['beta','Caa','Cta']if tag=='fe'and path.parent.name in ['primary','refined']else['beta','exact_aa','exact_ta']
            assert max(abs(r[0][k]/r[1][k]-1)for k in ks)<1.e-10,(path,ks)
def calibrated(path):
    rows=text_table(path,'calibration')
    assert len(rows)==3
    for z in rows:
        if z['calibration']=='frozen':continue
        assert max(abs(float(z[k]))for k in ['defect_self','defect_modal','defect_cross'])<1.e-10
        assert min(float(z[k])for k in ['straight_rank','straight_map','guided_rank','local_rank','phase_rank'])>1.e-10
    d=table(path,'differences')
    assert len(d)==240 and max(r['scaled_error']for r in d if r['h']==1.e-5)<2.e-7
    s=table(path,'sensor');r=next(z for z in s if z['largest_abs'])
    assert abs(r['change_mN'])==max(abs(z['change_mN'])for z in s)
def verify(home,length=True):
    files={};paths=[];stamps={}
    def job(name,folder,log):
        if home==BASE:
            path=home/folder
            cache=reference(path)
        else:
            path=home/folder;meta0=meta(home/'logs'/log/(name+'.json'))
            sig=meta0['signature']
            token=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
            assert token==meta0['key']
            stamps[log,name]=token
            for parent,group in [(BASE,'sources'),(home,'inputs')]:
                for rel,tag in sig[group].items():
                    f=(parent/rel).resolve()
                    assert f.is_relative_to(parent.resolve()) and sha(f)==tag,(f,tag)
            if name=='exchange':assert sig['upstream']==stamps['displacement','formal']
            cache={p.name:sha(p)for p in path.glob('*.csv')}
            assert cache==meta0['outputs']and cache,path
        files.update({(path/f).relative_to(home).as_posix():v for f,v in cache.items()})
        paths.append(path)
        return path
    t=home/'equal_observations'
    for k in ['design_pilot','design_primary']:job(k,'equal_observations/'+k,'equal')
    geometry(t);summaries={};peaks=[]
    for root,logs,tags in [('equal_observations','equal',['pilot','primary','refined']),('exact_control','exact_control',['pilot','integral','length']),('length_effect','length_effect',['pilot','mass','stiffness','area'])]:
        if root=='length_effect' and not length:continue
        for stage in tags:
            for n in (IDs if stage!='pilot'else ['30']):
                p=job(stage+'_'+n,root+'/'+stage+'/'+n,logs)
                if stage=='pilot':continue
                rowcheck(p)
                if root=='equal_observations':calibrated(p)
                stats=table(p,'static');device=table(p,'device')
                nominal=table(t/'primary'/n,'device')[0]
                for i,d in enumerate(device):
                    scale=stats[i]['path_m']/61.5
                    close(d['kc_Nm']/nominal['kc_Nm'],1/scale if stage in ('stiffness','length')else 1.)
                    close(d['mc_kg']/nominal['mc_kg'],scale if stage in ('mass','length')else scale*scale if stage=='area'else 1.)
                    close(d['mi_kg'],nominal['mi_kg'])
                peaks.append(g.formal(p,'primary'))
                v=table(p,'optimum')
                if length and stage in ['mass','stiffness','area','length','integral'] and 100*(v[2]['lower']-1)<=.1<=100*(v[2]['upper']-1):
                    q=job('tight_'+stage+'_'+n,'length_effect/tight_'+stage+'/'+n,'length_effect')
                    peaks.append(g.formal(q,'refined'));assert peaks[-1][2]<=8.e-8+1.e-12
                    fine=table(q,'optimum')
                    for a,b in zip(v,fine):
                        assert max(a['lower'],b['lower'])<=min(a['upper'],b['upper'])
                    v=fine
                    r=table(q,'transfer');assert len(r)==6
                    for u in r:
                        w=v[int(u['receiver'])]
                        close(100*max(0.,u['gain_low']/w['upper']-1),u['loss_low_pct'])
                        close(100*(u['gain_high']/w['lower']-1),u['loss_high_pct'])
                    close(max(a['loss_high_pct']for a in r if a['owner']==2),100*(v[2]['upper']-1))
                summaries[stage,n]=[100*(v[2][j]-1.)for j in ['lower','upper']]
    for step in ['pilot','formal','exchange']:job(step,'displacement/'+step,'displacement')
    for step in ['pilot','primary']:job(step,'equal_dynamics/'+step,'equal_dynamics')
    station=home/'displacement'/'formal'
    for r in table(station,'checks'):
        e=r['eps_pct']/100
        for a in ['','exact_']:
            hi,lo=sorted([r[a+'guide_nmN'],r[a+'straight_nmN']],reverse=True)
            assert abs((hi-lo-e*(hi+lo))/(1.-e**2)-r[a+'gap_nmN'])<1.e-8
    designs=table(station,'designs');assert len(designs)==156
    for row in designs:
        assert row['crosscheck_nmN']<1.e-5
        close(row['min_gap_nmN'],row['adaptive_gap_nmN'],1.e-8)
    assert len(table(station,'jacobian'))==24
    assert min(r['four_rank_fraction']for r in table(station,'jacobian'))>1.e-9
    exchange=home/'displacement'/'exchange'
    for v in table(exchange,'critical'):
        assert v['middle_ceiling_nmN']<v['inner_floor_nmN']
        assert v['max_inner_sum_nmN']<v['min_outer_sum_nmN']
        near=[r for r in table(exchange,'branches')if r['stage']==v['stage']and r['match']==v['match']]
        assert len(near)>=53
        diffs=[]
        for r in near:
            e=r['eps_pct']/100
            gap=(r['outer_signed_nmN']-r['inner_signed_nmN'])*2.*(1.-e**2)
            assert r['adjustable_nmN']+1.e-8>=max(r['fixed_clean_nmN'],r['fixed_robust_nmN'])
            if abs(r['eps_pct']-v['eps_pct'])<1.e-9:assert abs(gap)<1.e-8
            else:assert (v['eps_pct']-r['eps_pct'])*gap>0.
            diffs.append(gap)
        assert all(x>y for x,y in zip(diffs,diffs[1:]))
    q=home/'equal_dynamics'/'primary'
    d=table(q,'direct');assert len(d)==96 and max(t['relative_error']for t in d)<1.e-7
    assert max(t['largest_normalized_defect']for t in table(q,'identities'))<1.e-8
    data=table(q,'response');assert len(data)==12816
    for e in data:
        def v(k):return complex(e[k+'_re_nmN'],e[k+'_im_nmN'])
        assert abs(v('guide')-v('straight')-v('total'))<1.e-6
        assert abs(v('total')-v('cross_effect')-v('self_effect'))<1.e-6
        for k in ['self','cross']:
            assert abs(v(k+'_diff')-v(k+'_inertia')-v(k+'_rotation'))<1.e-6
    for q in ['equal_observations','exact_control','equal_dynamics','displacement']+(['length_effect']if length else[]):
        assert all(p.relative_to(home).as_posix()in files for p in (home/q).rglob('*.csv'))
    for k,v in summaries.items():print('Selected bounds',*k,*v)
    print('Domain pairs',len(peaks),'scans',sum(r[0]for r in peaks),'full point solves',sum(r[1]for r in peaks),'max peak gap',max(r[2]for r in peaks))
    print('Placement controls, complex sums and loss bounds checked, files',len(files))
    return files
if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Audit the exact three-readout construction, loss, measurement and modal tests.')
    parser.add_argument('home',nargs='?',type=Path,default=BASE)
    parser.add_argument('--compare',type=Path)
    parser.add_argument('--without-length',action='store_true',help='Only check the earlier branches')
    args=parser.parse_args()
    if sys.flags.optimize:raise RuntimeError('Do not disable assertions')
    x=verify(args.home.resolve(),not args.without_length)
    if args.compare:
        y=verify(args.compare.resolve(),not args.without_length)
        mismatch=[f for f in set(x)|set(y)if x.get(f)!=y.get(f)]
        if mismatch:raise ValueError(mismatch)
        print('Byte-identical static, dynamic and decision results',len(x))

