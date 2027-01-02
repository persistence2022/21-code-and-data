from pathlib import Path
import csv
import sys
import math

BASE=Path(__file__).resolve().parents[1]
PARTS=['fine_grid/results','loaded_tuning','loaded_demand/results','sector_check']

def read(path):
    with path.open(encoding='utf-8-sig',newline='')as fp:
        return list(csv.DictReader(fp,strict=True))

def check(root):
    def table(i,name):return read(root/PARTS[i]/(name+'.csv'))
    def pick(records,**keys):
        row,=(r for r in records if all(r[k]==str(v) for k,v in keys.items()))
        return row
    def largest(t,c):return max(float(r[c])for r in t)
    def close(a,b):return math.isclose(float(a),float(b),rel_tol=1.e-10,abs_tol=2.e-12)
    def lower(r):return float(r['lower_ppm'])
    def upper(r):return float(r['upper_ppm'])
    fine=table(0,'summary')
    assert len(fine)==64
    for b,lo,hi in [(53,999.5303,999.6231),(54,1003.1813,1003.3190)]:
        configs=[r for r in fine if r['policy']=='joint' and int(r['b'])==b]
        assert len(configs)==16 and {int(r['n'])for r in configs}=={576,768,960,1152,1440,1728,2016,2304}
        proof=pick(table(0,'lower'),b=b)
        assert float(proof['area'])==260000 and int(proof['reading'])==100-b
        assert lo<=lower(proof)<=max(map(upper,configs))<=hi
        q=[r for r in table(0,'cuts') if int(r['b'])==b]
        assert {int(r['dm'])for r in q}=={100,100-2*b}
        assert all(abs(int(r['dm'])-int(r['reading']))==b for r in q)
        print(b,'ppm, interval',lower(proof),max(map(upper,configs)))
    assert all(float(r['lower_at_policy'])>1000 for r in fine if r['policy']=='fixed' and int(r['n'])==2304)
    assert max(upper(r)for r in fine if int(r['b'])==25)<897.9584
    assert largest(table(0,'direct'),'residual')<1.e-11
    assert largest(table(0,'storage'),'ceiling')<1
    assert len(table(1,'loaded_vertices'))==288 and len(table(1,'bounds'))==18
    a=table(1,'observation')
    assert float(pick(a,path='P')['reaction_kN'])< -33.9590<33.9590<float(pick(a,path='Q')['reaction_kN'])
    target=upper(table(1,'policy')[0])
    assert 891.1933<=lower(pick(table(1,'exclusions'),data='both'))<=target<891.2950
    for r in table(1,'gain_error'):
        assert (r['data']=='both')==(float(r['excess_ppm'])<1000.)
    assert largest(table(1,'responses'),'rel48')<1.e-5
    assert largest(table(3,'transfer'),'spectral_error')<1.e-12
    assert largest(table(3,'mixtures'),'energy_error')<1.e-12
    assert largest(table(2,'joint_response'),'energy_relative')<1.e-12
    cap=table(2,'limits')
    for fam,force in [('sector',624.4),('combined',374.6)]:
        r=pick(cap,family=fam,path='both')
        assert r['elastic_path']==r['stroke_path']=='P'
        assert force<float(r['input_N_lower'])<=float(r['input_N_upper'])<force+.2
        assert close(min(18000/float(r['elastic_upper']),5000/float(r['stroke_upper'])),r['input_N_lower'])
        assert float(r['tension_floor_N'])>0 and float(r['travel_ceiling_mm'])<5.
        assert any(float(v['test_elastic_N'])>18000. for v in table(2,'joint_response') if v['family']==fam)
        print(fam,'input in N',r['input_N_lower'],r['input_N_upper'])
        for rule in ('common_centre_P','stiffness_only_P','damping_only_P','split_centre'):
            z=pick(table(2,'nominal_comparison'),family=fam,rule=rule)
            assert float(z['stroke_margin_hi'])<0 if rule=='common_centre_P' else float(z['stroke_margin_lo'])>0
    for profile in ['P','Q']:
        c=[r for r in table(1,'commands')if r['path']==profile]
        d=pick(table(2,'nominal_comparison'),family='combined',rule='split_centre')
        for key,unit in [('k','kNm'),('d','kNsm')]:
            assert close(sum(float(r[key])for r in c)/2,d[profile+'_'+key+'_'+unit])
    tr=read(BASE/'numerical/balance_results/n576_H8_T500/transfer.csv')
    ref=pick(table(1,'references'),path='P')
    for rule,method,owner in [('P',0,0),('retain',1,2)]:
        pair=[pick(tr,method=method,owner=owner,receiver=i) for i in (0,1)]
        pct=[100*(largest(pair,'gain_'+g)/float(ref[r])-1) for g,r in [('low','upper'),('high','lower')]]
        expected=.0650 if rule=='P' else .3541
        assert all(round(y,4)==expected for y in pct)
        print(rule,'nominal excess in percent',*pct)
        for family in ['sector','equal','local','combined']:
            t=pick(read(BASE/('operating/results/'+family+'_limits.csv')),case='n576_H8_T500',external=0,command=rule)
            assert all(close(q[v],t[v]) for q in pair for v in ['k_kNm','d_kNsm'])
            band=[min(18000/float(t['elastic_'+g]),5000/float(t['stroke_'+g])) for g in ['hi','lo']]
            assert all(close(y,5000*float(t['input_'+j]))for y,j in zip(band,['lo','hi']))
            print(family,'input midpoint in N',sum(band)/2,'switch interval in MN/m',t['switch_lo'],t['switch_hi'])
    w=max((r for r in table(2,'witnesses') if r['family']=='combined' and r['quantity']=='elastic'),key=lambda r:float(r['amplitude']))
    weights=[abs(complex(float(w[f'blade{i}_re']),float(w[f'blade{i}_im'])))**2 for i in range(1,4)]
    assert close(sum(weights),1.) and w['path']=='P' and close(w['Omega'],1.27)
    single=math.sqrt(weights[0])*float(w['amplitude'])
    c=pick(cap,family='sector',path='both')
    drop=100*(1-18000/single/float(c['input_N_lower']))
    assert 18000/single<376.1494 and drop>39.7588
    print('First blade squared fraction, gain, maximum input bound, reduction in percent',weights[0],single,18000/single,drop)
    for r in table(1,'cuts'):
        if r['data']=='both':
            assert int(r['c'])==75 and int(r['dm']) in (50,100) and r['path']=='P'
    assert sum(int(r['segments'])for r in table(1,'loaded_vertices'))==10647

    if root!=BASE:
        count=0
        for part in PARTS:
            for path in (BASE/part).glob('*.csv'):
                src=read(path)
                other=read(root/part/path.name)
                assert src and src[0].keys()==other[0].keys()
                for left,right in zip(src,other,strict=True):
                    for k in left:
                        if left[k]!=right[k]:
                            assert close(left[k],right[k]),(path.name,k,left[k],right[k])
                count+=1
        print('Compared',count,'result tables')
    print('Joint design checks passed')
if __name__=='__main__':
    if not __debug__:raise ValueError('Enable assertions')
    check(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else BASE)
