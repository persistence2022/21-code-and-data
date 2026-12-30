from pathlib import Path
import argparse,hashlib,math,csv,json,sys
from collections import defaultdict
from itertools import product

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
    with f.open('rb')as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def meta(f):return json.loads(f.read_text('utf8'))
cfg=meta(HERE/'protocol.json')
cases=cfg['cases']
def table(folder,name):
    with (folder/(name+'.csv')).open(encoding='utf-8-sig',newline='')as f:
        rows=list(csv.DictReader(f))
    assert rows and len(rows[0])
    for r in rows:
        for k,v in r.items():
            assert k and v
            try:x=float(v)
            except ValueError:continue
            assert math.isfinite(x),(folder,name,k)
            r[k]=x
    return rows
def close(a,b,tol=1.e-10):
    assert math.isclose(a,b,rel_tol=tol,abs_tol=1.e-18),(a,b)
def group(rows,*keys):
    out=defaultdict(list)
    for row in rows:out[tuple(row[k] for k in keys)].append(row)
    return out
def sources(home):
    if home==BASE:
        data=reference(home/'guided_routes',recursive=True)
        assert len(data)==120
        return data
    log=home/'logs'/'guided_routes'
    d=home/'guided_routes'
    signatures={}
    def check(root,items):
        assert items
        for key,val in items.items():
            file=(root/key).resolve()
            assert file.is_relative_to(root.resolve()) and sha(file)==val,file
    for stage,key in [('module','all'),('pilot','turn'),('inverse','all'),*product(('primary','length','check'),cases)]:
        m=meta(log/(stage+'_'+key+'.json'))
        s=m['signature']
        assert hashlib.sha256(json.dumps(s,sort_keys=True).encode('utf8')).hexdigest()==m['key']
        assert s['case']==key and s['analysis']==stage
        check(BASE,s['sources'])
        if stage!='module':check(home,s['inputs'])
        out=d/stage/key
        check(out,m['outputs'])
        assert set(m['outputs'])=={f.name for f in out.glob('*.csv')}
        signatures.update({stage+'/'+key+'/'+k:v for k,v in m['outputs'].items()})
    for step in ('smoke','full'):
        a=meta(log/('measurement_'+step+'.json'))
        assert a['code']==sha(HERE/'observability.py')
        assert a['mode']==step and a['seed']==cfg['seed']
        check(home,a['inputs'])
        check(d/'identification',a['results'])
        signatures.update({'identification/'+k:v for k,v in a['results'].items()})
    assert len(signatures)==120 and {p.relative_to(d).as_posix()for p in d.rglob('*.csv')}==set(signatures)
    print('Guide provenance:',len(signatures),'tables, 12 signed jobs, 2 readout records')
    return signatures

def shapes(folder):
    g=group(table(folder,'geometry'),'profile')
    assert len(g)==2
    for st in table(folder,'static'):
        z=g[(st['profile'],)]
        ell=0.;f=[[0.,0.]for a in z]
        for i,(a,b)in enumerate(zip(z,z[1:])):
            dx=b['x_m']-a['x_m'];dy=b['e_m']-a['e_m']
            assert dx>0.
            seg=math.hypot(dx,dy);ell+=seg
            for j,v in enumerate((dx/seg,dy/seg)):
                f[i][j]+=v;f[i+1][j]-=v
        close(ell,st['path_m'])
        for i,row in enumerate(z):
            a,b=f[i]
            assert max(abs(row['fx']-a),abs(row['fy']-b),abs(row['M_m']+a*row['e_m']),
                   abs(row['resultant']-math.hypot(a,b)))<2.e-14
        assert abs(sum(row['fy']*row['x_m']+row['M_m'] for row in z))<1.e-11
        if st['profile']==1:assert max(row['resultant']for row in z[1:-1])<1.e-12
        else:assert max(row['resultant']for row in z[1:-1])>0.
def static(folder):
    for (case,),z in group(table(folder,'static'),'variant').items():
        assert len(z)==2
        a,b=z
        if case!='frozen':
            close(a['beta'],b['beta'],cfg['map_tolerance'])
            key='exact_aa'if case=='continuous'else'Caa'
            close(a[key],b[key],cfg['map_tolerance'])
        for r in z:
            assert r['work_error']<cfg['map_tolerance']
            if case!='pilot':
                for k in ('aa','ta'):
                    assert abs(r['C'+k]/r['exact_'+k]-1.)<cfg['static_rel_tolerance']
    for r in table(folder,'readout'):
        A,B=r['larger_nmN'],r['smaller_nmN']
        close((A-B)/(A+B)*100,r['single_pct'])
        close((math.sqrt(A)-math.sqrt(B))/(math.sqrt(A)+math.sqrt(B))*100,r['equal_pct'])
        eps=.01*r['tested_pct']
        delta=A*(1-eps)/(1+eps)-B*(1+eps)/(1-eps)
        close(delta,r['margin_nmN'])
        assert (delta>0)==bool(r['separable'])
def formal(folder,variant):
    def data(x):return [r for r in table(folder,x)if r.get('variant',variant)==variant]
    z=group(data('bands'),'run')
    tol=cfg['full_band_rel_tol'];maxgap=0.
    for rows in z.values():
        assert len(rows)==9 and set((r['Omega'],r['sector'])for r in rows)==set(product(cfg['speeds_rad_s'],[1,2,3]))
        for r in rows:
            assert r['gap']==0 and [r['left'],r['right']]==cfg['carrier_rad_s']
            assert r['left']<=r['omega']<=r['right'] and 0<r['lo']<=r['hi']
        ratio=max(r['hi']for r in rows)/max(r['lo']for r in rows)-1
        assert ratio<=tol+1.e-12
        maxgap=max(maxgap,ratio)
    assert z
    if variant in ('frozen','harmonics'):return len(z),0,maxgap
    opt=data('optimum')
    assert [r['owner']for r in opt]==[0,1,2]
    ok=[r for r in data('boxes')if r['final']]
    assert len(ok)==3
    for x in opt:
        entry=next(v for v in ok if v['owner']==x['owner'])
        assert 0<x['lower']<=x['upper']
        assert abs(x['area']-260000)<1.e-6 and abs(entry['area']-260000)<1.e-6
        assert x['upper']/x['lower']-1<=entry['tolerance']+entry['denominator_gap']+1.e-11
        close(entry['upper'],x['upper']);close(entry['lower'],x['lower'])
        assert 0<=x['k_kNm']<=2000 and 80<=x['d_kNsm']<=210
    records=data('witnesses')
    assert records and all(r['lower']-1.e-9<=r['complete']<=r['upper']+1.e-9 and
                           r['residual']<1.e-10 and r['symmetry']<1.e-10 for r in records)
    if variant in ('primary','length'):
        seeds=data('starts')
        assert len(seeds)==42 and all(r['success']==1 for r in seeds)
        assert set(group(seeds,'method','owner','start'))==set(product([7,11],range(3),range(7)))
        trans=data('transfer')
        assert len(trans)==18 and set(group(trans,'method','owner','receiver'))==set(product([0,7,11],range(3),range(2)))
        for r in trans:
            target=opt[int(r['receiver'])]
            close(target['lower'],r['best_lo']);close(target['upper'],r['best_hi'])
            scan=z[(r['scan'],)]
            assert all(s['route']==r['receiver'] for s in scan)
            close(max(s['lo'] for s in scan),r['gain_low']);close(max(s['hi'] for s in scan),r['gain_high'])
            close(100*max(0.,r['gain_low']/target['upper']-1),r['loss_low_pct'])
            close(100*(r['gain_high']/target['lower']-1),r['loss_high_pct'])
        v=max(r['loss_high_pct'] for r in trans if r['method']==0 and r['owner']==2)
        close(v,100*(opt[2]['upper']-1))
    print(folder.name,variant,'floor and ceiling of shared loss (%)',
          math.floor((opt[2]['lower']-1)*1.e6)/1.e4,math.ceil((opt[2]['upper']-1)*1.e6)/1.e4)
    return len(z),len(records),maxgap

def inverse(d):
    folder=d/'inverse'/'all'
    slopes=group(table(folder,'slope'),'MW','div','model')
    tests=table(folder,'inversion')
    assert len(tests)==816 and len(slopes)==16
    for k,z in group(tests,'MW','div','model').items():
        assert len(z)==51 and all(a['Caa']<b['Caa'] for a,b in zip(z,z[1:]))
        v=slopes[k][0]
        assert v['tz']>0 and v['tt']*v['zz']>v['tz']**2 and v['rho']*v['span']>1
    err=max(max(r['normalized_error'],r['map_error'])for r in tests)
    assert err<cfg['map_tolerance']
    ctrl=table(folder,'collinear')
    assert len(ctrl)==56 and max(max(z['change'],z['support'])for z in ctrl)<cfg['map_tolerance']
    print('Inverse tests',len(tests),'max map or normalized error',err,'subdivisions',len(ctrl))
    folder=d/'identification'
    z=table(folder,'contact')
    assert len(z)==36 and len(table(folder,'pilot'))==4
    assert set(group(z,'case','variant','noisy'))==set(product(cases,['primary','refined','continuous'],['cross','self','modal','joint']))
    for r in z:
        v=slopes[5,r['div'],'integral' if r['variant']=='continuous'else'FE'][0]
        L,rho=v['span'],v['rho']
        xi,u=r['root_offset_m'],r['tip_offset_m']
        assert min(xi,u)>=-1.e-12
        length=math.hypot(L,xi-u)
        h=u*L/length
        b=(xi-u)/length+rho*h
        a=b*b*v['tt']+2*b*h*v['tz']+h*h*v['zz']
        t=b*v['tt']+h*v['tz']
        close(h,r['tip_projected'])
        e=r['relative_pct']/100.
        assert e>0 and abs(e-r['ref_pct']/100.)<1e-8
        for key,name,value in [('beta','modal',b),('aa','self',a),('ta','cross',t)]:
            close(value,r['alternative_'+key])
            obs=r['common_'+key]
            tol=e if r['noisy']in (name,'joint') else 0.
            assert max(abs(obs/value-1),abs(obs/r['blade_'+key]-1))<=tol+1.e-12
    gaps=table(folder,'intervals')
    assert len(gaps)==486
    for (case,),rows in group(gaps,'case').items():
        hits=[r for r in z if r['case']==case and r['noisy']=='joint'and r['variant']=='primary']
        y=hits[0]
        for r in rows:
            e=r['pct']*.01
            delta=y['blade_ta']*(1-e)-r['high_cross']*(1+e)
            assert abs(delta-r['gap_nmN']*1.e-9*(1+e))<1.e-20
            if abs(delta)>1.e-18:assert (delta>0)==(r['pct']<y['relative_pct'])
        assert min(abs(q['gap_nmN'])for q in rows)<1.e-8
    print('Contact witnesses',len(z),'largest discrepancy in relative error',max(q['error']for q in z))

def audit(home):
    signs=sources(home)
    d=home/'guided_routes'
    inverse(d)
    fd=table(d/'module'/'all','module_difference')
    totals=[];checking=[];points=[]
    for name in cases:
        p=d/'primary'/name;u=d/'length'/name
        for which in ('primary','length','check'):
            path=d/which/name
            static(path)
            if which=='check':
                for v in ['harmonics','frozen','refined','continuous']:totals.append(formal(path,v))
                ft=table(path,'refinement')
                for y in ft:
                    dev=max(abs(y['high']/y['original_low']-1),abs(y['low']/y['original_high']-1))
                    close(dev,y['max_deviation'])
                checking.extend(ft)
                points.extend(table(path,'nodal'))
            else:
                shapes(path)
                fd.extend(table(path,'length_difference'))
                totals.append(formal(path,which))
        for a,b,s in zip(table(p,'device'),table(u,'device'),table(u,'static')):
            factor=1.+s['length_excess']
            close(a['kc_Nm']/factor,b['kc_Nm'])
            close(a['mc_kg']*factor,b['mc_kg'])
            close(a['mi_kg'],b['mi_kg'])
    assert len(checking)==48 and max(v['max_deviation'] for v in checking)<cfg['mesh_peak_fraction']
    assert len(points)==18 and max(v['rel_error'] for v in points)<5.e-5
    assert len(fd)==1824
    err=max(v['scaled_error']for v in fd if v['h']==1.e-5)
    assert err<cfg['derivative_tolerance']
    print('Maximum scaled direct difference at 1e-5',err)
    print('Nodal versus curvature response checks',len(points),'max',max(r['rel_error']for r in points))
    print('Peak comparisons',len(checking),'max',max(v['max_deviation']for v in checking))
    print('Full-band scans',sum(r[0]for r in totals),'witnesses',sum(r[1]for r in totals),
          'largest relative peak enclosure',max(r[2]for r in totals))
    return signs

if __name__=='__main__':
    ap=argparse.ArgumentParser(description='Audit a guide archive using only the Python standard library.')
    ap.add_argument('home',type=Path,nargs='?',default=BASE)
    ap.add_argument('--compare',type=Path)
    args=ap.parse_args()
    if sys.flags.optimize:raise RuntimeError('Assertions must be enabled')
    summary=audit(args.home.resolve())
    if args.compare:
        other=audit(args.compare.resolve())
        diff=[k for k in set(summary)|set(other)if summary.get(k)!=other.get(k)]
        if diff:raise ValueError(diff)
        print('Identical numerical tables in both runs',len(summary))
    print('Guide checks passed.')

