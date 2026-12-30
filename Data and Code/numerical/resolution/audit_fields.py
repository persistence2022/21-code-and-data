from model import *
from collections import Counter

def normalize(home,dest):
    fixed=[];data=[]
    for stage in ('primary','refined'):
        for name in ('15','30','45','60'):
            f=home/'equal_observations'/stage/name
            g=records(f/'geometry.csv')
            def offsets(kind):return np.array([float(z['e_m'])for z in g if z['calibration']==kind and z['profile']=='0'])
            seed=offsets('frozen')
            assert len(seed)==4
            for row in records(f/'calibration.csv'):
                z=offsets(row['calibration'])-seed
                legacy=float(row['root_change_m'])
                assert abs(legacy-max(abs(z)))<1e-14
                fixed.append(dict(stage=stage,case=name,fit=row['calibration'],legacy_value_m=legacy,
                        root_signed_m=z[0],guide1_signed_m=z[1],guide2_signed_m=z[2],tip_signed_m=z[3],
                        root_abs_m=abs(z[0]),max_offset_abs_m=max(abs(z)),maximum_at=int(np.argmax(abs(z))),
                        not_root=int(legacy>abs(z[0])+1.e-14)))
            for row in records(f/'sensor.csv'):
                x,y,delta=[float(row[k])for k in ('guided_mN','straight_mN','change_mN')]
                assert abs(x-y-delta)<1.e-18
                data.append(dict(stage=stage,case=name,x_m=row['x_m'],guided_m_per_N=x,straight_m_per_N=y,
                     delta_m_per_N=delta,delta_nm_per_N=delta*1.e9,max_abs=row['largest_abs']))
    save(dest,'offsets',fixed);save(dest,'sensor_SI',data)
    print(len(fixed),'calibrations. Max offset not at root',sum(row['not_root']for row in fixed),flush=True)

def index(home,post,out,dest):
    pts=records(out/'verification'/'witness_check.csv')
    by_setting=[];loads=Counter()
    for r in pts:
        dev=records(home/r['geometry']/'device.csv')[int(r['receiver'])]
        def code(arr):return hashlib.sha256(json.dumps(arr,sort_keys=True).encode('ascii')).hexdigest()
        load=[int(r['div']),int(r['H']),r['load_digest']]
        setting=load+[float(dev[k])for k in ['mi_kg','kc_Nm','mc_kg']]+[float(r[k])for k in ['k_kNm','d_kNsm']]
        sample=setting+[float(r[k])for k in ['Omega','omega','sector']]
        by_setting.append(dict(branch=r['branch'],method=r['method'],owner=r['owner'],receiver=r['receiver'],
                load_id=code(load),setting_id=code(setting),witness_id=code(sample)))
        loads[code(setting)]+=1
    for r in by_setting:r['multiplicity']=loads[r['setting_id']]
    save(dest,'setting_groups',by_setting)
    pre=records(post/'periodic/full/checks.csv')
    check=[row for file in sorted((home/'anchor_results').rglob('checks.csv')) if not {'tests','pilot'}.intersection(file.parts)
          for row in records(file)]
    assert len(pre+check)==3*len(pts)
    for s in (pre,check):assert all(float(row['rho'])<1. and row['within_diagnostics']=='1'for row in s)
    ids=set(row['witness_id']for row in by_setting)
    groups=dict(transfer_tables=len(set(r['branch']for r in pts)),rows=len(pts),checks=len(pre+check),
      exact_loads=len(set(r['load_id']for r in by_setting)),exact_settings=len(loads),
      exact_witnesses=len(ids),repeated_settings=len(pts)-len(loads),
      max_multiplicity=max(loads.values()),max_rho=max(float(row['rho'])for row in pre+check))
    save(dest,'counts',[groups]);print(groups,flush=True)

if __name__=='__main__':
    home,post,out=map(Path,sys.argv[1:4]);dest=out/'fields'
    normalize(home,dest);index(home,post,out,dest)

