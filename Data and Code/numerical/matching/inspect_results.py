from pathlib import Path
import argparse,json,math,csv,hashlib
HERE=Path(__file__).resolve().parent
BASE=HERE.parent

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

def sha(f):
    with f.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def rows(f):
    with f.open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
def check(ok,label):
    if not ok:raise ValueError(label)
def audit(home):
    count=0;result={}
    for stage,key in [('pilot','late'),('formal','late'),('formal','chord'),('check','late'),('check','chord')]:
        folder=home/'matched_routes'/stage/key
        if home==BASE:
            dig=reference(folder)
            count+=len(dig)
        else:
            meta=json.loads((home/'logs/matched_routes'/(stage+'_'+key+'.json')).read_text('utf8'))
            check(hashlib.sha256(json.dumps(meta['signature'],sort_keys=True).encode('utf8')).hexdigest()==meta['key'],'job key')
            for root,kind in [(BASE,'sources'),(home,'inputs')]:
                for f,h in meta['signature'][kind].items():
                    file=(root/f).resolve()
                    check(file.is_relative_to(root.resolve()) and sha(file)==h,f)
            dig={p.name:sha(p)for p in folder.glob('*.csv')}
            check(dig==meta['outputs'],folder);count+=len(dig)
        result.update({stage+'/'+key+'/'+q:h for q,h in dig.items()})
    check(count==42,'unexpected output count')
    for key in ['late','chord']:
        a=home/'matched_routes'/'formal'/key
        b=home/'matched_routes'/'check'/key
        A,B=rows(a/'static.csv')
        for item in ['Caa','beta','Ctt']:
            check(abs(float(A[item])/float(B[item])-1)<1e-11,item)
        check(abs(float(A['Cta'])/float(B['Cta'])-1)>.01,'cross difference')
        check(max(float(z['arm_chord'])for z in [A,B])<.34,'geometry')
        r=rows(a/'optimum.csv')
        check([v['owner']for v in r]==['0','1','2'],'matching order')
        for v in r:
            lo,hi=float(v['lower']),float(v['upper'])
            check(0<lo<=hi and hi/lo-1<1.e-4 and abs(float(v['area'])-260000)<1e-6,v)
        check(float(r[2]['lower'])>1.001,'shared decision')
        t=rows(a/'transfer.csv')
        check(len(t)==18,'transfer table')
        for v in t:
            u=r[int(v['receiver'])]
            lo=max(0.,100*(float(v['gain_low'])/float(u['upper'])-1))
            hi=100*(float(v['gain_high'])/float(u['lower'])-1)
            check(abs(lo-float(v['loss_low_pct']))<1.e-10 and abs(hi-float(v['loss_high_pct']))<1.e-10,'loss')
        com=[v for v in t if v['owner']=='2'and v['method']=='0']
        check(abs(max(float(v['loss_high_pct'])for v in com)-100*(float(r[2]['upper'])-1))<1.e-10,'common upper')
        check(all(float(z['gap'])==0 and float(z['left'])==5 and float(z['right'])==9 for z in rows(a/'bands.csv')),'carrier intervals')
        check(all(float(z['complete'])>=float(z['lower'])-1.e-8 and float(z['complete'])<=float(z['upper'])+1.e-8 for z in rows(a/'witnesses.csv')),'full witness')
        checks=rows(b/'refined.csv')
        check(len(checks)==16 and max(float(v['deviation']) for v in checks)<.001,'refined values')
        check(max(float(z['rel_error'])for z in rows(b/'nodal.csv'))<5.e-5,'nodal')
        check(all(float(z['equal_mesh_dk'])<.005 and float(z['equal_mesh_dd'])<.005 and float(z['common_gain_gap'])<1.e-8 for z in rows(b/'prior.csv')),'common mesh and design')
        static=rows(b/'static.csv')
        for condition,column in [('fine_rematch','Caa'),('analytic_match','Caa_exact')]:
            v=[float(z[column]) for z in static if z['case']==condition]
            check(len(v)==2 and abs(v[1]/v[0]-1)<1.e-11,condition)
            boxes=[x for x in rows(b/'domain.csv')if x['case']==condition and x['covered']=='1']
            check(len(boxes)==1 and float(boxes[0]['lower'])>=1.001 and abs(float(boxes[0]['area'])-260000)<1.e-6,condition)
        low,high=(100*(float(r[-1][z])-1)for z in ['lower','upper'])
        print(key,'common loss, bounds (%)',math.floor(low*10000)/10000,math.ceil(high*10000)/10000)
    print('Audited matched-route numerical files',count)
    return result
if __name__=='__main__':
    p=argparse.ArgumentParser(description='Read-only offline tests for the matched-route extension.')
    p.add_argument('home',type=Path,nargs='?',default=BASE)
    p.add_argument('--compare',type=Path)
    args=p.parse_args();data=audit(args.home.resolve())
    if args.compare:
        check(audit(args.compare.resolve())==data,'run differs from reference')
        print('All 42 files reproduced byte for byte')

