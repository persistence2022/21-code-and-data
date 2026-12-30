from pathlib import Path
from itertools import product
import sys
from scale_window import limits, pair_feasible, LEVELS, TARGET, PILOT, FULL, name, F, localcontext
from peak_audit import replay,listed,triples,ROOT
from balance_static import save
from balance_checks import eq,check,require_file,val,label,digest
from tangent_audit import output

def envelope(w):
    out=[]
    for group,a,n,H,t,d in listed(w):
        l,u,_=triples(d)
        tr={label(v)[1:]:v for v in require_file(d,'transfer',8)if int(v['method'])==0}
        p,P=[F(tr[0,0][k])for k in ('best_lo','best_hi')]
        q,Q=[F(tr[1,1][k])for k in ('best_lo','best_hi')]
        check(p>Q>0 and l<=u,'ideals')
        s=(p/Q,P/q)
        check(F(tr[0,0]['gain_high'])<=TARGET*p and F(tr[1,1]['gain_high'])<=TARGET*q,'own settings')
        left=TARGET*p/F(tr[0,1]['gain_high'])
        right=F(tr[1,0]['gain_high'])/(TARGET*q)
        if u<=TARGET:
            check(max(F(tr[2,i]['gain_high'])/F(tr[2,i]['best_lo']) for i in (0,1))<=TARGET,'universal')
            start=end=None
            state='all'
        elif l>TARGET:
            start=s[1]*TARGET/l;end=s[0]*l/TARGET

            check(1<=left<=start and end<=right and left<=s[0]<=s[1]<=right,('order',a,n,H))
            if start>=end:start=end=None
            state='two rays'
        else:
            state='unresolved';start=end=None
        out.append(dict(group=group,amplitude_mm=a,n_el=n,H=H,micro=t,source=d.relative_to(w).as_posix(),
                individual_low=l,individual_high=u,feasible_left=left,excluded_after=start,
                ideal_low=s[0],ideal_high=s[1],excluded_before=end,feasible_right=right,region=state))
    check(len(out)==25 and len({r['source']for r in out})==25,'contexts')
    return out

def analyze(home,w,spec,make):
    tag='pilot'if spec==PILOT else name(spec)
    base=w/'peak_results'/tag
    d=w/'scale_results'/tag
    first=require_file(base,'switch',1)[0];second=require_file(d,'switch',1)[0]
    for v in [first,second]:
        for k,a in zip(('n_el','H','micro'),(48*spec[0],*spec[1:])):eq(v[k],a)
    for a,b in zip(require_file(d,'geometry',16),require_file(base,'geometry',16),strict=True):
        for k in ('profile','x_m','e_m'):eq(a[k],b[k],k)
    (p,P),(q,Q)=[tuple(F(v[k])for k in ('low','high'))for v in require_file(base,'denominators',2)]
    a,b=map(F,(first['share_low'],first['share_high']))
    l,L=limits((p,P),(q,Q),a,b)
    R,r=map(F,(second['scale_low'],second['scale_high']))
    check(1<l<L<p/Q<=P/q<R<r,'two disjoint switches')
    check(F(second['met_width'])==int(r-R<=F(2,100000)),'target')
    eq(second['width'],r-R)
    points=require_file(base,'transfer',10)
    def peak(j,i):
        row,=[g for g in points if int(g['method'])==20+j and int(g['receiver'])==i]
        return F(row['gain_high'])
    check(pair_feasible(peak(3,0),peak(3,1),p,q,TARGET,l),'left witness')
    check(P/L==q+a*(P-q) and p/l==Q+b*(p-Q),'change of variable')
    check(any(int(v['complete'])and F(v['share'])==a for v in require_file(base,'exclusions')),'left cover')
    tr={int(v['receiver']):v for v in require_file(d,'transfer',2)}
    check(set(tr)=={0,1},'both receivers')
    check(pair_feasible(F(tr[0]['gain_high']),F(tr[1]['gain_high']),p,q,TARGET,r),'right witness')
    parts=require_file(d,'bands',9*int(second['scans']))
    for i,x in tr.items():
        check(x['method']=='25'and x['owner']=='2','transfer')
        for k in ('k_kNm','d_kNsm'):eq(x[k],second[k])
        for k,y in zip(('best_lo','best_hi'),[(p,P),(q,Q)][i]):eq(x[k],y)
        z=[s for s in parts if s['run']==x['scan']]
        check(len(z)==9 and {(float(v['Omega']),int(v['sector']))for v in z}
              ==set(product((.75,1.,1.27),(1,2,3))),'channels')
        for v in z:
            check(int(v['route'])==i and F(v['left'])==5 and F(v['right'])==9 and
                  F(v['gap'])==0 and F(v['hi'])>=F(v['lo']),'range')
            for k in ('k_kNm','d_kNsm'):eq(v[k],x[k])
        for k,j in [('low','lo'),('high','hi')]:eq(x['gain_'+k],max(float(v[j])for v in z))
    cuts=require_file(d,'exclusions',int(second['attempts']))
    check(max(F(v['scale'])for v in cuts if int(v['complete']))==R,'right cover')
    supports=require_file(d,'supports')
    for t in cuts:
        used=[v for v in supports if v['attempt']==t['attempt']]
        check(len(used)==int(t['cuts']) and set(v['route']for v in used)=={'0','1'},'cuts')
        if int(t['complete']):
            eq(t['area'],260000)
            check(F(t['minimum'])>=F(t['required'])>TARGET,'strict exclusion')
        for v in used:
            cap=Q*(F(t['scale'])if int(v['route'])==0 else 1)
            check(0<=F(v['upper_denominator'])-cap<F(1,10**9),'outward endpoints')
            check(5<=F(v['omega'])<=9 and float(v['Omega'])in (.75,1.,1.27)and int(v['sector'])in (1,2,3),'cut')
    used=[v for h in cuts if F(h['scale'])==R and int(h['complete']) for v in supports if v['attempt']==h['attempt']]
    out=w/'scale_replay'/tag
    if make:save(out,'points',replay(home,w,d,spec,order='scale'))
    for v,y in zip(used,require_file(out,'points',len(used)),strict=True):
        check(all(v[k]==y[k]for k in v)and max(val(y,k)for k in ('residual','symmetry','relative'))<1.e-10,'cut replay')
    accepted=[v for v in require_file(d,'periodic') if int(v['accepted'])]
    check(len(accepted)==6 and {(int(x['receiver']),float(x['Omega']))for x in accepted}==
        set(product((0,1),(.75,1.,1.27))),'periods')
    errors=[]
    for v in accepted:
        change,step=val(v,'mode_change'),val(v,'step_change')
        check(change<=.0005 and step<=.00005 and val(v,'rho')+change+step<1.,'stability')
        y=tr[int(v['receiver'])]
        for k in ('method','owner','k_kNm','d_kNsm'):eq(v[k],y[k])
        if v['frequency_checked']=='1':
            for k in ('omega','Omega','sector'):eq(v[k],y[k])
            err=abs(val(v,'mbc_um_N')/val(v,'point_um_N')-1)
            eq(v['relative_difference'],err)
            errors.append(err)
    check(len(errors)==2 and max(errors)<2.e-5,'independent')
    eq(max(errors),second['max_error'])
    eq(max(val(z,'rho')for z in accepted),second['rho_max'])
    print('Lower transition from',float(l),'to',float(L),'and upper from',float(R),'to',float(r),flush=True)


    orig=1+F(first['individual_low_pct'])/100
    raw=1+F(first['absolute_high_pct'])/100

    y=require_file(base,'weights',3)
    orig=min(orig,F(y[0]['lower']));raw=max(raw,F(y[2]['upper']),max(peak(2,0),peak(2,1))/p)
    own=(orig-TARGET)/(orig+TARGET)
    common=(TARGET-raw)/(TARGET+raw)
    check(own>0 and common>0 and orig*(1-own)==TARGET*(1+own)
        and raw*(1+common)==TARGET*(1-common),'uniform errors')
    qlo=TARGET*a*(p-Q);qhi=TARGET*b*(P-q)
    summary=dict(n_el=spec[0]*48,H=spec[1],micro=spec[2],P_low=p,P_high=P,Q_low=q,Q_high=Q,
          switch_left_feasible=l,switch_left_excluded=L,ideal_low=p/Q,ideal_high=P/q,
          switch_right_excluded=R,switch_right_feasible=r,delta_Q_low=qlo,delta_Q_high=qhi,
          switched_raw_upper=raw,exclusion_error_strict=own,common_error_closed=common,
          left_width=L-l,right_width=r-R,met_both=int(max(L-l,r-R)<=F(1,50000)),
          cut_count=len(used),max_rho=second['rho_max'],max_error=second['max_error'])
    report=[]
    for j,t0 in enumerate([*LEVELS,b,None,None]):
        ref=F(t0)if t0 is not None else None
        xx=tr if j==5 else {int(v['receiver']):v for v in points if int(v['method'])==j+20}
        lo,hi=([F(xx[i][k]) for i in (0,1)]for k in ('gain_low','gain_high'))
        cases=dict(n_el=spec[0]*48,H=spec[1],micro=spec[2],method=j+20,share=ref,
          k_kNm=xx[0]['k_kNm'],d_kNsm=xx[0]['d_kNsm'],P_low=lo[0],P_high=hi[0],Q_low=lo[1],Q_high=hi[1],
          own_low=max(F(1),lo[0]/P,lo[1]/Q),own_high=max(hi[0]/p,hi[1]/q),
          raw_low=max(F(1),max(lo)/P),raw_high=max(hi)/p,
          P_loss_upper=hi[0]/p-1,Q_loss_upper=hi[1]/q-1)
        if j==2:check(cases['raw_high']<=raw,'achieved')
        if ref is not None:
            limit=max(hi[0]/p,hi[1]/(q+ref*(p-q)))
            if j==3:check(limit<=TARGET,'threshold')
            else:eq(limit,y[j]['upper'],'mixed optimum')
        report.append(cases)
    return summary,report

def audit(w,make=False,pilot=False):
    d=w/'scale_results';home=w/'run' if (w/'run/anchor_results/locked/refined/geometry.csv').exists() else ROOT
    require_file(d/'unit','equality',24)
    check([int(v['ok'])for v in require_file(d/'unit','scalar',5)]==[1,0,0,0,1],'scalar')
    with localcontext()as ctx:
        ctx.prec=70
        analyze(home,w,PILOT,make)
        v=envelope(w)
        print('Algebraic controls',len(v),'two rays',sum(z['region']=='two rays'for z in v),
              'nonempty uniform exclusions',sum(z['excluded_after'] is not None for z in v),flush=True)
        if pilot:return
        output(d,'envelope',v,make)
        summ,report=zip(*(analyze(home,w,spec,make)for spec in FULL))
        output(d,'summary',summ,make)
        output(d,'applied',[x for part in report for x in part],make)
    return {p.relative_to(w).as_posix():digest(p)for folder in [d,w/'scale_replay']for p in folder.rglob('*.csv')}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable checks')
    action=sys.argv[1];paths=[Path(x).resolve() for x in sys.argv[2:]]
    if action not in ('test','make','audit','compare'):raise ValueError(action)
    if action in ('make','test') and (len(paths)!=1 or paths[0].is_relative_to(ROOT)):
        raise ValueError('Use a distinct work directory')
    if action=='compare'and not paths:raise ValueError('Expected comparison data')
    if action=='compare'or not paths:paths.insert(0,ROOT)
    hashes=[audit(p,action in ('test','make'),action=='test')for p in paths]
    for v in hashes[1:]:check(v==hashes[0],sorted(k for k in set(v)|set(hashes[0]) if v.get(k)!=hashes[0].get(k)))
    if action!='test':print('Verified scale intervals and replays',len(hashes[0]),'tables per archive')

