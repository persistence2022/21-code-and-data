from pathlib import Path
import argparse, sys, csv, json, hashlib, re
BASE = Path(__file__).resolve().parent
REVIEW = {'modes_5_to_8_path1', 'Ritz_order_8_to_12', 'root_grid_bare'}
TIMED = {'results/enclosure/design_bounds.csv', 'tables/beam_design_bounds.csv',
         'logs/smoke/matlab_tests.csv', 'logs/enclosure/pilot/design_bounds.csv',
         'logs/frequency/pilot/band_test.csv'}
def require(condition, message):
    if not condition:
        raise ValueError(str(message))
def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))
def sha(f):
    with f.open('rb') as fp:
        return hashlib.file_digest(fp, 'sha256').hexdigest()
def inside(root, name):
    f=(root/name).resolve()
    require(f.is_relative_to(root.resolve()),'Non-local entry in manifest')
    return f
def check_manifest(root, manifest, path_label, digest_label):
    data=rows(manifest)
    require(data,manifest)
    for row in data:
        f=inside(root,row[path_label])
        require(f.is_file() and sha(f)==row[digest_label],f)
    return len(data)
def records(home):
    if home==BASE:
        return {f.relative_to(home).as_posix():sha(f) for d in ['results','tables'] for f in sorted((home/d).rglob('*')) if f.is_file()}
    log=home/'logs' 
    results=home/'results'
    seen={}
    for f in sorted((log/'checkpoints').glob('*.json')):
        base=log/'smoke' if f.stem in ('modules','pilot') else results
        record=json.loads(f.read_text('utf-8'))
        for name,h in record['outputs'].items():
            p=inside(base,name)
            require(p.is_file() and sha(p)==h,p)
            seen[p.relative_to(home).as_posix()]=h
    extra=rows(log/'extension_manifest.csv')
    for r in extra:
        p=inside(home,r['file'])
        require(p.is_file() and sha(p)==r['sha256'],p)
        seen[r['file']]=r['sha256']
    for r in rows(log/'table_manifest.csv'):
        p=inside(home/'tables',r['table'])
        require(p.is_file() and sha(p)==r['sha256'],p)
        seen[p.relative_to(home).as_posix()]=r['sha256']
    for root in (results,home/'tables'):
        extra=[x.relative_to(home).as_posix()for x in root.rglob('*')if x.is_file()and x.relative_to(home).as_posix()not in seen]
        require(not extra,extra)
    return {k:v for k,v in seen.items() if k.startswith(('results/','tables/'))}
def snapshots(home):
    v=rows(home/'tables'/'verification.csv')
    nonpass={a['test'] for a in v if a['result']!='pass'}
    require(len(v)==170 and nonpass==REVIEW,(len(v),nonpass))
    require(all(float(a['maximum'])<=float(a['tolerance']) for a in v if a['result']=='pass'),'Tolerance flag')
    if home!=BASE:
        t=rows(home/'logs'/'smoke'/'matlab_tests.csv')
        require(len(t)==23 and all(r['passed']=='1' and r['failed']=='0' and r['incomplete']=='0' for r in t),'MATLAB tests')
    p=rows(home/'tables'/'port_results.csv')
    require(len(p)==216 and len({(u['MW'],u['kind'],u['ratio'],u['model'])for u in p})==216,'Paired settings')
    require(all(float(z['lower_pct'])<=float(z['upper_pct']) for z in p),'Inverted loss interval')
    require(sum(int(u['calls']) for u in p)==90249,'Budget')
    s=rows(home/'tables'/'screen_verdict.csv')
    require(len(s)==18 and all(int(u['guard_keep'])==1 for u in s),'Recheck failure')
    require([sum(int(r[f]) for r in s)for f in ['unique','removed','all_evals','screened_evals']]==[203,123,104130,40801],'Decision totals')
    require([sum(int(r[f+'_keep'])<0 for r in s)for f in ['proxy','fine','off','on','guard']]==[0,4,8,9,0],'Miss counts')
    u=rows(home/'tables'/'port_pairs.csv')
    p=[a for a in u if a['new']=='12' and a['baseline']=='3']
    require(len(p)==18 and all(float(z['saving_min_pct'])>0 for z in p),'Cross flexibility contrast')
    x=rows(home/'tables'/'compliance_shares.csv')
    require(len(x)==16 and max(float(a['relative_delta']) for a in x)<1.e-9,'Compliance')
    print('Numerical checks 167 within tolerance, 3 initial results retained for review.')
    print('216 settings, 18 paired gains improved, 123/203 exclusions, 18/18 best settings retained.')
def compare(home, locations):
    b=records(home);snapshots(home)
    require(set(b)==set(locations),'Different result file set')
    timed=[]
    for name,digest in locations.items():
        if b[name]==digest: continue
        require(name in TIMED,'Different numerical output '+name)
        x,y=rows(BASE/name),rows(home/name)
        require(len(x)==len(y)>0,name)
        for a,q in zip(x,y):
            require(a.keys()==q.keys() and 'seconds' in a,name)
            for k in a:
                if k!='seconds':require(a[k]==q[k],(name,k,a[k],q[k]))
        timed.append(name)
    print('Matching numerical outputs',len(locations),'including files differing only in elapsed seconds',len(timed))
def main():
    ap=argparse.ArgumentParser(description='Read-only audit for the delivered blade study. Standard library.')
    ap.add_argument('--compare',type=Path)
    args=ap.parse_args()
    n=check_manifest(BASE/'input',BASE/'config'/'inputs.csv','file','sha256')
    require(n==10,n)
    files=rows(BASE.parent/'Files.csv')
    members=[r for r in files if r['File'].startswith('Data and Code/numerical/')]
    for item in members:
        f=inside(BASE.parent.parent,item['File'])
        require(f.is_file() and sha(f)==item['SHA256'],f)
    print('Matched inputs',n,'and numerical package digests',len(members))
    b=records(BASE)
    print('Result and table hashes',len(b))
    snapshots(BASE)
    if args.compare:compare(args.compare.resolve(),b)
if __name__=='__main__':
    try:main()
    except Exception as exc:
        print('Audit stopped',type(exc).__name__,str(exc),file=sys.stderr)
        sys.exit(1)

