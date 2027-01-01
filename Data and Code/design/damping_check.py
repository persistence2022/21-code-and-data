from pathlib import Path
from itertools import product
from collections import Counter
import sys
from policy_check import BASE,N,ORDER,read,lookup,close,ppm,require,cover,data,rectangle,index
from distance_check import check as distance
from compare import check as equal

K=('shared',17),('identified',25),('identified',53),('identified',100)
ROOT=BASE.parent/'independent'
def assembly(folder):
    records=list(read(folder/'reassembly','peak_reassembly'))
    require(len(records)==356 and Counter(r['group']for r in records)=={'nominal':8,'cut':76,'policy':272},'Assembly samples')
    selected={'policy':[], 'cut':[], 'nominal':[]}
    for r in records:
        selected[r['group']].append(r)
        require(r['H']==ORDER[r['n']] and r['residual']<1.e-9 and r['relative']<1.e-8,'Assembly controls')
        require(r['lo']-2.e-7<=r['direct']<=r['hi']+2.e-7,'Witness envelope')
        require(abs(r['matched_48']/r['direct']-1.)<1.e-9,'Curvature solution')
        close(abs(r['matched_96']/r['direct']-1.),r['relative'],5.e-15)
        close(ppm(r['recalibrated'],r['matched_96']),r['gain_shift_ppm'],5.e-9)
    for n in ORDER:
        den=[t for t in selected['nominal']if t['n']==n]
        require(len(den)==2 and {v['sector']for v in den}=={'C','U'},'Reference carriers')
        for v in (q for q in records if q['n']==n):
            for col in ('matched_96','recalibrated'):
                close(v[col]/max(a[col]for a in den),v['ratio_'+col])
            close(v['ratio_shift_ppm'],1.e6*(v['ratio_recalibrated']-v['ratio_matched_96']),1.e-9)
    ab=lookup(selected['policy'],'policy b path n Omega sector')
    t0={k:v for k,v in lookup(read(BASE,'distance_channels'),'policy b path n Omega sector family').items()
          if v['family']in ('policy','transfer')and (v['Omega'],v['sector'])in ((.75,'C'),(1.27,'U'))}
    require(len(t0)==len(ab),'Leading carriers')
    for k,x in t0.items():
        y=ab[k[:-1]]
        for i,j in [('lower','lo'),('omega','omega'),('dk','ek'),('dd','ed'),('c','centre')]:close(x[i],y[j])
    cuts=lookup(read(BASE,'policy_cuts'),'policy b c H')
    require(len(cuts)==len(selected['cut']),'All supporting peaks')
    for v in selected['cut']:
        a=cuts[v['policy'],v['b'],v['centre'],v['H']]
        close(v['lo'],a['gain'])
        close(v['omega'],a['omega'])
        require(v['path']==a['path'] and v['Omega']==a['Omega']and v['sector']==a['sector'],'Supporting conditions')
    return records

def check(folder=ROOT):
    rows=assembly(folder)
    stage=folder/'calibrated'
    ref,mass=data()
    refs=lookup(read(stage,'calibrated_references'),'n')
    ref.update({t['n']:(t['lower'],t['upper'])for t in read(BASE,'transfer_references')})
    new={n:(refs[n,]['lower'],refs[n,]['upper']) for n in ORDER}
    witnesses=index(read(stage,'calibrated_witness'),['n'])
    standard=index(read(stage,'calibrated_nominal'),['n'])
    for n in ORDER:
        x=refs[n,]
        rectangle(x)
        require(x['H']==ORDER[n] and 0<x['width_ppm']<.1 and len(witnesses[n,])==2,'Nominal grid')
        close(ppm(x['upper'],x['lower']),x['width_ppm'],1.e-8)
        require(all(v['residual']<1.e-9 and v['relative']<1.e-9 and v['path']=='P' for v in witnesses[n,]),'Reference points')
        grp=standard[n,]
        require(len(grp)==18 and new[n][0]>x['upper_Q'],'Reference ordering')
        for v in grp:
            require(0<v['lower']<=v['upper']and 5<=v['midpoint']<=9,'Nominal band')
            close(v['actual_k'],x['k_'+v['path']]);close(v['actual_d'],x['d_'+v['path']])
            close(v['actual_m'],mass)
        for p,z in (('P','upper'),('Q','upper_Q')):close(x[z],max(r['upper']for r in grp if r['path']==p))
        for r in (q for q in rows if q['n']==n):
            close(r['alpha'],x['alpha_before'],1.e-14)
            close(r['alpha_curvature'],x['alpha'],1.e-14)
    stability=lookup(read(stage,'calibrated_stability'),'n path Omega modes')
    require(set(stability)==set(product(ORDER,'PQ',(.75,1.,1.27),(24,48))),'Stability set')
    for k,t in stability.items():
        close(t['alpha'],refs[k[0],]['alpha'],1.e-14)
        require(0<t['ceiling']<1 and 0<t['storage'] and t['decay']>0 and t['rho256']<t['ceiling'] and
                abs(t['rho128']-t['rho256'])<1.e-8,'Stability margin')
    ends=lookup(read(BASE,'policy_ends'),'policy b path c')
    boxes=cover(stage,'calibrated',ends,new,mass,small=True)
    require(set(boxes)=={(p,b,i,n)for p,b in K for i in 'PQ'for n in ORDER},'Fixed policies')
    stats=distance(stage,groups=('calibrated',))
    pairs=lookup(read(stage,'distance_outcomes'),'policy b')
    prior={(t['policy'],t['b']):t for t in read(BASE,'distance_information')if t['grids']==4}
    upper={k:max(prior[k]['upper_ppm'],pairs[k]['upper_ppm'])for k in K}
    changed=max(ppm(v['gain_lower'],ref[n][1])for (p,b,i,n),v in boxes.items()if b==53)
    require(all(v['retained_channels']==72 for v in pairs.values()),'Case count')
    report=dict(frequency_pairs=len(rows),residual=max(t['residual']for t in rows),relative=max(t['relative']for t in rows),
        alpha_ppm=max(abs(t['gain_shift_ppm'])for t in rows),shift_ppm=max(abs(t['ratio_shift_ppm'])for t in rows),
        ceiling=max(v['ceiling']for v in stability.values()),different_ratio=changed,channels=stats['channels'],
        at17=upper['shared',17],at100=upper['identified',100],at25=upper['identified',25],at53=upper['identified',53])
    report['relative_48']=max(abs(t['matched_48']/t['direct']-1.)for t in rows)
    for b in (25,53):
        u=upper['identified',b]
        eps=1.e6*(1000.-u)/(2.e6+1000.+u)
        close((1.e6+u)*(1.e6+eps)/(1.e6-eps),1001000.,1.e-8)
        report['tolerance_'+str(b)]=eps
    for b,p,q in [(17,'identified',100),(100,'shared',18)]:
        u=report['at'+str(b)]
        low=prior[p,q]['lower_ppm']
        ratio=((1.e6+low)/(1.e6+u))**.5
        eps=1.e6*(ratio-1.)/(ratio+1.)
        close((1.e6+u)*((1.e6+eps)/(1.e6-eps))**2,1.e6+low,1.e-8)
        report['ordering_'+str(b)]=eps
    print('Peak reassembly and damping transfer',report)
    return report
if __name__=='__main__':
    folder=Path(sys.argv[1]).resolve(strict=True)if len(sys.argv)>1 else ROOT
    check(folder)
    if ROOT.is_dir()and folder!=ROOT:
        src={q.relative_to(ROOT)for q in ROOT.rglob('*.csv')}
        require(len(src)==12 and src=={q.relative_to(folder)for q in folder.rglob('*.csv')},'Calibration tables')
        for f in sorted(src):print(f.name,equal(ROOT/f,folder/f))
