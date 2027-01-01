
from base import *
from decimal import Decimal as Dec, ROUND_CEILING, ROUND_FLOOR
from importlib.util import spec_from_file_location, module_from_spec
def existing(pyfile):
    spec=spec_from_file_location(pyfile.stem,pyfile)
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
def material():
    archive=existing(A/'evidence.py')
    o=archive.read_inputs()
    G=N/'anchor_results/locked/refined'
    P0=N/'peak_results/n576_H8_load0'
    st=rows(G/'static.csv')
    station=rows(G/'station.csv')
    def same(a,b,atol=1e-09):
        assert abs(a-b)<atol,(a,b)
    geom=rows(G/'geometry.csv')
    assert [i['node'] for i in geom]==[str(j) for j in range(8)]*2
    for i in geom[:8]:
        j=int(i['node'])
        k=geom[j+8]
        assert k['profile']=='1'
        if j<7:same(float(i['e_m'])+float(k['e_m']),2*float(geom[0]['e_m']),1e-13)
        if j in [0,1,6,7]:assert i['e_m']==k['e_m']
    o['meta']={'span':o['paths'][0][-1][0],'length':float(st[0]['path_m']),
      'beta':float(st[0]['beta']),'self_nmN':float(st[0]['exact_aa'])*1e9,
      'cross_nmN':float(st[0]['exact_ta'])*1e9}
    for name,el in zip(('P','Q'),st):
        p=o['paths'][int(el['profile'])]
        same(sum(math.dist(a,b) for a,b in zip(p,p[1:])),float(el['path_m']),1e-12)
        same(float(el['exact_aa'])*1e9,42.7380,5e-5)
        same(float(el['exact_ta'])*1e9,558.6610,5e-5)
    branch=rows(N/'continuum_results/refined/branch.csv')
    assert all(float(k['moment_low'])>0 for k in branch)
    o['positive_segments']=len(branch)
    o['curve_count']=len(o['curve'])
    o['peak']=max(o['curve'],key=lambda t:t[1])
    o['trough']=min(o['curve'],key=lambda t:t[1])

    ekey='n576_H8_load0'
    impl=[r for r in rows(N/'implementation_results/cases.csv') if r['case']==ekey]
    assert all(i['cover_complete']=='1' and Dec(i['robust_lower_pct'])>Dec('.1') for i in impl)
    lims={(r['robust_lower_pct'],r['robust_upper_pct']) for r in impl}
    ((rlo,rhi),)=lims
    assert Dec('.10560')<Dec(rlo)<Dec(rhi)<Dec('.11196')
    fixed=[r for r in rows(N/'radius_results/cases.csv') if r['case']==ekey and r['policy']=='separate' and r['radius_ppm']=='1000']
    assert set(r['route'] for r in fixed)=={'0','1'} and len(fixed)==2
    denom=rows(P0/'denominators.csv')
    assert Dec(denom[0]['low'])>Dec(denom[1]['high'])
    for r in fixed:
        assert r['unique']=='1' and r['determination']=='pass' and Dec(r['factor'])>18
        ref=next(k for k in rows(N/'error_results/cases.csv') if k['case']==ekey and k['route']==r['route'])
        assert ref['shared_lower_pct']==rlo and ref['reference_low']==denom[0]['low']
        for c in ['k_kNm','d_kNsm']:assert r[c]==ref[c]
        for col,den,key in [('high','low','upper_pct'),('low','high','lower_pct')]:
            same(float(100*(Dec(r[col])/Dec(denom[0][den])-1)),float(r[key]),1e-11)
    cap=max(Dec(r['upper_pct']) for r in fixed)
    assert Dec('.08181') < cap < Dec('.08182')
    o['robust']={'shared_lower':rlo,'shared_upper':rhi,'separate_upper':str(cap),'radius_ppm':1000}
    o['plot_pct']=[v['value'] for v in o['comparison']]+[float(rlo),float(cap)]
    assert [v['text'] for v in o['comparison']]==['≥0.1541%','≤0.0301%']
    assert [v<0.1 for v in o['plot_pct']]==[False,True,False,True]
    step=Dec('0.0001')
    o['decision_bounds']=['≥'+str(Dec(rlo).quantize(step,rounding=ROUND_FLOOR))+'%',
                          '≤'+str(cap.quantize(step,rounding=ROUND_CEILING))+'%']
    assert o['decision_bounds']==['≥0.1056%','≤0.0819%']
    return o
