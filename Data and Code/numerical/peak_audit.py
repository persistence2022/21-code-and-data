from pathlib import Path
from decimal import localcontext
from fractions import Fraction as F
from itertools import product
import sys,tempfile,os
from collections import defaultdict
from peak_budget import mm,ROOT,records,build,mix,save,FULL,PILOT,name,TARGET,LEVELS,np
from balance_checks import eq,check,require_file,val,label,digest
from balance_jobs import PLAN as MATCHED,name as matched
from tangent_controls import PLAN as TANGENT,name as held
from tangent_audit import output
from decision_window import triples
from operator_check import iterative
from model import ports_at

def classify(a,b):
    if a>TARGET:return 'excluded'
    return 'feasible' if b<=TARGET else 'open'

def listed(root):

    for a in range(150,1201,150):
        d=root/'family_results'/('a%04d'%a)
        v=records(d/'decision.csv')[0]
        assert v['tight']=='0'
        yield 'amplitude',a,v['n_el'],v['H'],0,d/'original'
    for n,H,t in [(384,6,'fixed'),(576,8,'fixed'),(576,10,'fixed'),(768,10,'fixed'),(768,10,'refit')]:
        for a in (760,770):
            yield 'boundary_'+t,a,n,H,0,root/'threshold_results'/('n%d_H%d_%s_%04d'%(n,H,t,a))
    for s in MATCHED:
        yield 'positive_matched',1200,s[0]*48,s[1],s[2],root/'balance_results'/matched(s)
    for s in TANGENT:
        if s[0]==16:
            yield 'positive_held',1200,768,s[1],s[3],root/'tangent_results'/held(s)

def calculate(root):
    rows=[]
    for group,amplitude,n,H,micro,d in listed(root):
        a,b,_=triples(d)
        tr={label(v)[1:]:v for v in require_file(d,'transfer',8)if int(v['method'])==0}
        check(set(tr)==set(product((0,1,2),(0,1))),'settings')
        bounds=[tuple(F(tr[i,i][k])for k in ('best_lo','best_hi'))for i in (0,1)]
        check(bounds[0][0]>bounds[1][1],d)


        row=dict(group=group,amplitude_mm=amplitude,n_el=n,H=H,micro=micro,source=d.relative_to(root).as_posix(),
             individual_low_pct=100*(a-1),individual_high_pct=100*(b-1),individual=classify(a,b),
             P_low=bounds[0][0],P_high=bounds[0][1],Q_low=bounds[1][0],Q_high=bounds[1][1])
        for i,key in enumerate(('P','Q','joint')):
            q=[tr[i,j] for j in (0,1)]
            for j in (0,1):
                check(tuple(F(q[j][k])for k in ('best_lo','best_hi'))==bounds[j],d)
                for s in ('k_kNm','d_kNsm'):eq(q[j][s],q[0][s])
            low=max(F(r['gain_low']) for r in q)/bounds[0][1]
            high=max(F(r['gain_high']) for r in q)/bounds[0][0]
            check(low<=high and high>=1 and a<=max(F(r['gain_high'])/F(r['best_lo'])for r in q),key)
            row[key+'_raw_low_pct']=100*(max(1,low)-1)
            row[key+'_raw_high_pct']=100*(high-1)
        row['P_admits']=int(row['P_raw_high_pct']<=100*(TARGET-1))
        row['reversal']=int(row['individual']=='excluded'and row['P_admits'])
        rows.append(row)
    check(len(rows)==25 and len({r['source']for r in rows})==25,'scope')
    return rows

def replay(home,w,folder,spec,order="share"):


    cover=records(folder/'exclusions.csv')
    accepted=[p for p in cover if p['complete']=='1']
    check(accepted,'no complete lower bound')
    z0=max(accepted,key=lambda r:float(r[order]))
    links=[r for r in records(folder/'supports.csv') if r['attempt']==z0['attempt']]
    cuts=[];actual={}
    y=[]
    with tempfile.TemporaryDirectory(prefix='tangent_replay_')as tmp:
        z=build(home,w,Path(tmp),spec).rotor
        pt=np.array([float(records(folder/'switch.csv')[0][v])for v in ('k_kNm','d_kNsm')])
        for v in links:
            i=int(v['route']);j=int(v['sector'])-1
            om,omega=[float(v[k])for k in ('Omega','omega')]
            key=(i,om,omega)
            system=z.system[i][om]
            if key not in actual:actual[key]=iterative(system,omega,8)
            U,res,skew,its=actual[key]
            gain=ports_at(system,omega,j,z.sets[i],U,*pt).gain
            g=z.anchor(i,omega,om,j,pt,gain,gain)
            err=abs(g.gain(pt[None,:])[0]/gain-1.)
            check(max(err,res,skew)<1.e-10,'direct column')
            cuts.append(mm.Anchor(g,float(v['upper_denominator'])))
            y.append(dict(**v,selected_gain=gain,residual=res,symmetry=skew,iterations=its,relative=err))
        ok,_,stats=mm.eb.cover(cuts,val(z0,'required'))
        check(ok and stats[0]>float(TARGET),'replayed exclusion')
        for col,value in zip(('minimum','area','leaves','depth','boxes','trials'),stats,strict=True):eq(value,z0[col],col,1.e-11,1.e-12)
    return y

def audit_one(home,w,d,spec,make):
    main=require_file(d,'switch',1)[0]
    eq(main['n_el'],48*spec[0]);eq(main['H'],spec[1]);eq(main['micro'],spec[2])
    den=require_file(d,'denominators',2)
    P,Q=[tuple(F(r[k])for k in ('low','high'))for r in den]
    check(P[0]>Q[1]>0,'reference order')
    if spec!=PILOT:
        baseline=(w/'balance_results'/('n576_H8_T%d'%spec[2])) if spec[2] else home/'anchor_results/locked/refined'
        for a,b in zip(require_file(d,'geometry',16),require_file(baseline,'geometry',16),strict=True):
            for k in ('x_m','e_m','profile'):eq(a[k],b[k],k,1.e-12,0.)
        if spec[2]:
            for i,r in enumerate(require_file(baseline,'optimum',3)[:2]):
                for k,j in [('lower','low'),('upper','high'),('k_kNm','k_kNm'),('d_kNsm','d_kNsm')]:
                    eq(r[k],den[i][j],k)
    trials=require_file(d,'transfer',10)
    tr={(int(r['method']),int(r['receiver'])):r for r in trials}
    check(set(tr)==set(product(range(20,25),[0,1])),'all receiver witnesses')
    for r in trials:
        check(int(r['owner'])==(0 if r['method']=='24'else 2),'owner')
    bands=defaultdict(list)
    for r in require_file(d,'bands',9*int(main['scans'])):
        check(val(r,'left')==5 and val(r,'right')==9 and val(r,'gap')==0. and val(r,'hi')>=val(r,'lo'),'band')
        bands[r['run']].append(r)
    check(len(bands)==int(main['scans']),'scan count')
    for b in bands.values():
        check({(float(r['Omega']),int(r['sector']))for r in b}==set(product([.75,1.,1.27],[1,2,3])),'channels')
    for (method,i),r in tr.items():
        b=bands[r['scan']]
        for t in b:
            eq(t['route'],i);eq(t['k_kNm'],r['k_kNm']);eq(t['d_kNsm'],r['d_kNsm'])
        for k,ky in [('lo','low'),('hi','high')]:
            eq(r['gain_'+ky],max(float(t[k])for t in b))
        for k,ky in [('best_lo','low'),('best_hi','high')]:eq(r[k],den[i][ky])
    weights=require_file(d,'weights',3)
    opt=[r for r in require_file(d,'optimum')if r['owner']=='2']
    cover=[r for r in require_file(d,'boxes')if r['owner']=='2'and r['final']=='1']
    for j,(q,v,b)in enumerate(zip(weights,opt,cover,strict=True)):
        s=F(q['share'])
        eq(s,LEVELS[j])
        ratios=[]
        for i,(tag,ref)in enumerate([('P',P),('Q',Q)]):
            r=tr[20+j,i]
            for idx,k in enumerate(('low','high')):
                eq(q[tag+'_'+k],mix(ref[idx],P[idx],s))
                eq(q[tag+'_gain_'+k],r['gain_'+k])
            for k in ('k_kNm','d_kNsm'):eq(q[k],r[k])
            eq(q[tag+'_scan'],r['scan'])
            ratios.append(F(r['gain_high'])/mix(ref[0],P[0],s))
        for k in ('lower','upper','area','leaves','depth'):
            eq(q[k],v[k]);eq(q[k],b[k])
        eq(q['area'],260000)
        check(1<=F(q['lower'])<=F(q['upper']),'optimum')
        eq(q['upper'],max(ratios),'achieved',1.e-12,1.e-12)
        check(q['classification']==classify(F(q['lower']),F(q['upper'])),'decision')
        key=['individual','half','absolute'][j]
        for a,t in [('lower','low'),('upper','high')]:eq(main[key+'_'+t+'_pct'],100*(F(q[a])-1),key,1.e-10)
        if j:check(F(q['lower'])<=F(weights[j-1]['upper']),'monotone')
    if spec!=PILOT:
        ref=require_file(baseline,'optimum',3)[2]
        check(max(F(ref['lower']),F(weights[0]['lower']))<=min(F(ref['upper']),F(weights[0]['upper'])),'baseline interval')
    lo,hi=map(F,(main['share_low'],main['share_high']))
    eq(main['width'],hi-lo)
    check(0<=lo<hi<=1 and int(main['met_width'])==int(hi-lo<=F(5,1000)),'bracket')
    cuts=require_file(d,'exclusions',int(main['attempts']))
    proof=[r for r in cuts if int(r['complete']) and F(r['share'])==lo]
    check(len(proof)==1 and 1<=len(cuts)<=12,'lower endpoint')
    pts=require_file(d,'supports')
    for u in cuts:
        part=[v for v in pts if v['attempt']==u['attempt']]
        check(len(part)==int(u['cuts'])and set(v['route']for v in part)=={'0','1'},'cut order')
        s=F(u['share'])
        for v in part:
            check(5<=F(v['omega'])<=9 and float(v['Omega'])in (.75,1.,1.27)and int(v['sector'])in (1,2,3),'support')
            eq(v['upper_denominator'],mix((P,Q)[int(v['route'])][1],P[1],s),atol=1e-12,rtol=1e-14)
        if u['complete']=='1':
            check(F(u['minimum'])>=F(u['required'])>TARGET and s<=lo,'exclusion')
            eq(u['area'],260000)
    for i in (0,1):
        good=tr[23,i]
        for k in ('k_kNm','d_kNsm'):eq(good[k],main[k])
        check(F(good['gain_high'])<=TARGET*mix((P,Q)[i][0],P[0],hi),'feasible endpoint')
    accepted=[r for r in require_file(d,'periodic') if int(r['accepted'])]
    check(len(accepted)==30 and {(int(v['method']),int(v['receiver']),float(v['Omega']))for v in accepted}
                ==set(product(range(20,25),range(2),(.75,1.,1.27))),'periods')
    points=[]
    for r in accepted:
        a,b=val(r,'mode_change'),val(r,'step_change')
        check(a<=.0005 and b<=.00005 and val(r,'rho')+a+b<1.,'stability')
        if r['frequency_checked']=='1':
            x=tr[int(r['method']),int(r['receiver'])]
            for k in ('omega','Omega','sector'):eq(r[k],x[k])
            err=abs(val(r,'mbc_um_N')/val(r,'point_um_N')-1.)
            eq(r['relative_difference'],err)
            check(err<2e-5,'harmonic')
            points.append(err)
    check(len(points)==10,'points')
    eq(max(points),main['max_error']);eq(max(val(z,'rho')for z in accepted),main['rho_max'])
    replaypath=w/'peak_replay'/d.name
    if make:save(replaypath,'points',replay(home,w,d,spec))
    used=[r for r in pts if r['attempt']==proof[0]['attempt']]
    for r,p in zip(used,require_file(replaypath,'points',len(used)),strict=True):
        check(all(p[k]==r[k]for k in r)and max(val(p,k)for k in ('residual','symmetry','relative'))<1e-10,'replay')
    print('Verified',spec,'switch',float(lo),float(hi),flush=True)
    return main

def audit(w,make=False,only=False):
    d=w/'peak_results'
    home=w/'run' if (w/'run/anchor_results/locked/refined/transfer.csv').exists()else ROOT
    check(len(require_file(d/'unit','exact',1))==1,'analytic')
    for p in require_file(d/'unit','anchors',6):eq(p['actual'],p['expected'])
    audit_one(home,w,d/'pilot',PILOT,make)
    if only:return
    summary=[audit_one(home,w,d/name(spec),spec,make)for spec in FULL]
    output(d,'summary',summary,make)
    with localcontext()as ctx:
        ctx.prec=65
        scope=calculate(w)
        output(d,'comparison',scope,make)
    print('Paired objectives. Cases',len(scope),'feasible via P',sum(r['P_admits']for r in scope),'reversals',sum(r['reversal']for r in scope))
    return {p.relative_to(w).as_posix():digest(p)for v in [d,w/'peak_replay']for p in v.rglob('*.csv')}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    a=sys.argv[1];paths=[Path(s).resolve()for s in sys.argv[2:]]
    if a not in ('test','make','audit','compare'):raise ValueError(a)
    if a in ('test','make')and(len(paths)!=1 or paths[0].is_relative_to(ROOT)):
        raise ValueError('Use a separate workspace')
    if a=='compare'and not paths:raise ValueError('Expected comparison data')
    if a=='compare'or not paths:paths.insert(0,ROOT)
    results=[audit(f,a in ('test','make'),a=='test')for f in paths]
    for v in results[1:]:
        check(v==results[0],sorted(k for k in set(v)|set(results[0])if v.get(k)!=results[0].get(k)))
    if a!='test':print('Verified comparison and replay',len(results[0]),'tables per archive')
