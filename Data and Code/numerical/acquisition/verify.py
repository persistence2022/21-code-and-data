from pathlib import Path
import argparse,json,sys,hashlib,math,csv,itertools
import importlib.util
HERE=Path(__file__).resolve().parent;BASE=HERE.parent
spec=importlib.util.spec_from_file_location('route_checks',BASE/'guides'/'verify.py')
g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
table=g.table;close=g.close;sha=g.sha
cfg=g.meta(HERE/'acquisition.json')
powers={'common':(0,2),'separate':(2,2),'reported':(1,1)}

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

def verify(home):
    files={}; counts=[];tight_counts=[]; summary=[]; worst=0.
    guide=table(home/'guided_routes'/'identification','contact')
    def stamp(path,extra=False):
        stage,method,name=path.parts[-3:]
        code=('precision_'if extra else '')+'_'.join([stage,method,name])
        if home==BASE:
            hashes=reference(path)
            assert len(hashes)==(6 if extra else 12 if stage=='pilot'else 11)
            files.update({path.relative_to(home).as_posix()+'/'+k:v for k,v in hashes.items()})
            if extra:
                return {'rule':json.loads((BASE/'acquisition/precision.json').read_text('utf-8'))[code]}
            return {}
        meta=g.meta(home/'logs'/'acquisition'/(code+'.json'))
        sig=meta['signature']
        assert sig['case']==name and sig['protocol']==method and sig['stage']==stage
        assert hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()==meta['key']
        if extra:
            assert sha(BASE/'precision'/'resolve.py')==sig['resolver']
            assert sig['job']==g.meta(home/'logs'/'acquisition'/(code.removeprefix('precision_')+'.json'))['key']
        for root,kind in [(BASE,'sources'),(home,'inputs'),(home,'parents')]:
            for f,d in sig.get(kind,{}).items():
                pp=(root/f).resolve()
                assert pp.is_relative_to(root.resolve()) and sha(pp)==d,pp
        hashes={p.name:sha(p)for p in path.glob('*.csv')}
        assert meta['outputs']==hashes and len(hashes)==(6 if extra else 12 if stage=='pilot'else 11)
        files.update({path.relative_to(home).as_posix()+'/'+k:v for k,v in hashes.items()})
        return sig
    def validate_observations(folder):
        r=table(folder,'contact')[0]
        stage,method,name=folder.parts[-3:]
        assert (r['stage'],r['kind'],r['case'])==(stage,method,name)
        e=r['critical_pct']*.01
        m,n=powers[method];f=(1+e)/(1-e)
        assert abs(r['check_pct']*.01-e)<cfg['crosscheck_tolerance']
        assert min(r['alt_root_m'],r['alt_tip_m'])>0
        assert abs(r['discrepancy']-abs(r['check_pct']*.01-e))<1.e-14
        assert r['register_error']<cfg['analytic_tolerance']
        for key,k in [('beta',1),('aa',m),('ta',-n)]:close(r['alt_'+key]/r['guided_'+key],f**k)
        if method=='reported':
            old=next(q for q in guide if q['case']==name and q['variant']==stage and q['noisy']=='joint')
            close(r['critical_pct'],old['relative_pct'])
            close(r['alt_root_m'],old['root_offset_m']);close(r['alt_tip_m'],old['tip_offset_m'])
        group=table(folder,'static')
        for role,sign,x in [('guided',1,group[0]),('alt',-1,group[1])]:
            assert x['max_chord_fraction']<.5 and x['work_error']<1.e-10
            if stage!='pilot':assert max(x['rel_aa'],x['rel_ta'])<g.cfg['static_rel_tolerance']
            close(x['beta'],r[role+'_beta']);close(x['Caa'],r[role+'_aa']);close(x['Cta'],r[role+'_ta'])
            close(x['beta']*(1+sign*e),r['reading_beta'])
            for suffix,field,key,direction in [('A','Caa','aa',1),('R','Cta','ta',-1)]:
                err=r[role+'_force_error_'+suffix]
                assert abs(err)<=e+1.e-14
                close(x[field]*(1+direction*sign*e)/(1+err),r['reading_'+key])
            if method=='common':close(r[role+'_force_error_A'],r[role+'_force_error_R'])
        for k in ('mi_kg','kc_Nm','mc_kg'):
            dev=table(folder,'device')
            close(dev[0][k],dev[1][k])
            close(dev[0][k],table(home/'guided_routes'/'primary'/name,'device')[0][k])
        g.shapes(folder)
        return r
    src=home/'acquisition_results';fine=home/'precision_results'
    cases=cfg['cases']
    groups=[('pilot','common','turn'),*itertools.product(['primary'],cfg['models'],cases),
            *[('refined','common',x)for x in cases]]
    for stage,kind,name in groups:
        folder=src/stage/kind/name
        stamp(folder)
        c=validate_observations(folder)
        if stage=='pilot':continue
        worst=max(worst,c['discrepancy'])

        counts.append(g.formal(folder,'primary'))
        first=table(folder,'optimum');last=first
        z=first[2]
        margin=.01;cut=cfg['peak_loss_pct']
        touched=(100*(z['lower']-1)<=cut+margin and 100*(z['upper']-1)>=cut-margin)or(
                stage=='refined'and kind=='common'and name=='stations')
        if touched:
            dst=fine/stage/kind/name
            signature=stamp(dst,True)
            runs,full,gap=g.formal(dst,'refined')
            assert gap<=signature['rule']['band']+1.e-12
            tight_counts.append((runs,full,gap))
            last=table(dst,'optimum')
            for a,b in zip(first,last):
                assert max(a['lower'],b['lower'])<=min(a['upper'],b['upper'])
            tr=table(dst,'transfer')
            assert len(tr)==6
            for r in tr:
                w=last[int(r['receiver'])]
                close(100*max(0.,r['gain_low']/w['upper']-1),r['loss_low_pct'])
                close(100*(r['gain_high']/w['lower']-1),r['loss_high_pct'])
            close(max(r['loss_high_pct']for r in tr if r['owner']==2),100*(last[2]['upper']-1))
        low,high=[100*(last[2][k]-1.) for k in ['lower','upper']]
        verdict='above'if low>cut else'within'if high<=cut else'unresolved'
        summary.append((stage,kind,name,c['critical_pct'],low,high,verdict,touched))
    for name in cases:
        seq=[next(t[3]for t in summary if t[:3]==('primary',mode,name))for mode in ['separate','common','reported']]
        assert seq[0]<=seq[1]<=seq[2]
    assert len(summary)==12
    assert set(files)=={f.relative_to(home).as_posix()for base in (src,fine)for f in base.rglob('*.csv')}
    print('Case, relative contact threshold and selected loss bounds (%)')
    for r in summary:print(*r)
    print('Largest contact cross-check error',worst)
    for label,group in [('Initial',counts),('Tight',tight_counts)]:
        print(label,'paired optimizations',len(group),'peak scans',sum(z[0]for z in group),'full point solutions',
              sum(z[1]for z in group),'max peak enclosure',max(z[2]for z in group))
    print('Acquisition records OK',len(files))
    return files

if __name__=='__main__':
    parser=argparse.ArgumentParser(description='Inspect the acquisition witnesses and the numerical enclosures.')
    parser.add_argument('home',nargs='?',type=Path,default=BASE)
    parser.add_argument('--compare',type=Path)
    opts=parser.parse_args()
    if sys.flags.optimize:raise RuntimeError('Enable assertions')
    a=verify(opts.home.resolve())
    if opts.compare:
        b=verify(opts.compare.resolve())
        diff=[f for f in set(a)|set(b)if a.get(f)!=b.get(f)]
        if diff:raise ValueError(diff)
        print('Identical acquisition outputs',len(a))

