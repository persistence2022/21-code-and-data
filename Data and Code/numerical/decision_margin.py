from pathlib import Path
from fractions import Fraction as Q
from decimal import Decimal as D, localcontext
from itertools import product
import csv,sys,json,hashlib,argparse,io

ROOT=Path(__file__).resolve().parent
CONF=json.loads((ROOT/'decision_settings.json').read_text('utf-8'))
NUM=Q(1)
def check(ok,detail):
    if not ok:raise ValueError(detail)
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dec(q):
    q=Q(q)
    return D(q.numerator)/D(q.denominator)
def display(q):
    with localcontext() as c:
        c.prec=32
        return format(dec(q),'.24g')
def scale(values):

    return [[Q(y,min(row))for y in row]for row in values]
def scores(r):
    return [max(t)for t in zip(*r)]
def factor(e):
    check(0<=e<1,'Invalid uniform relative error')
    return (1+e)/(NUM-e)
def bounds(lo,up,own,e):
    k=factor(e)
    return max(NUM,lo/k),up*k,own*k
def decide(L,U,B,t):
    common='excluded' if L>t else ('feasible' if U<=t else 'open')
    separate='feasible' if B<=t else 'open'
    return common,separate
def margin(L,U,B,t):
    common,separate=decide(L,U,B,t)
    if common=='excluded':
        crit=(L-t)/(L+t)
        ratio=L/t
        sign='strict'
    elif common=='feasible':
        crit=(t-U)/(t+U)
        ratio=t/U
        sign='inclusive'
    else:
        crit=ratio=None
        sign='open'
    return common,separate,crit,ratio,sign,(t-B)/(t+B) if B<=t else None

def tests():


    e=Q(1,5);n=0
    for a in product((1,2,4),repeat=6):
        m=[a[:3],a[3:]]
        r=scale(m)
        check(r==scale([[v*z for v in row] for z,row in zip((17,31),m)]),'Calibration')
        s=scores(r);j=s.index(min(s));z=[row.index(min(row))for row in r]
        L,U,B=bounds(s[j],s[j],NUM,e)
        for v in product((4,6),repeat=6):
            w=[b*y for b,y in zip(a,v)]
            r2=scale([w[:3],w[3:]])
            s2=scores(r2)
            p=max(r2[i][v0] for i,v0 in enumerate(z))
            check(L<=min(s2)<=s2[j]<=U and p<=B,'Finite minimax')
            check(min(s2)-p>=L-B,'Signed information bound')
            n+=1
    t=Q(1001,1000)
    for x,y in [(t+Q(1,500),t+Q(1,400)),(NUM,t),(NUM,(t+1)/2),(NUM,t+Q(1,1000))]:
        status,_,e0,k,sign,_=margin(x,y,NUM,t)
        if e0 is not None:
            low,high,_=bounds(x,y,NUM,e0)
            check((low==t if sign=='strict' else high==t)and k==factor(e0),'Threshold identity')
            check(decide(low,high,NUM,t)[0]!='excluded','Equality convention')
        else:check(status=='open','Straddling interval')
    check(n==46656,'Vertex test count')
    print('Passed',n,'finite vertex cases, independent scaling and boundary controls.')

def problem(base,post,smoke):

    rows=read(post/'tables'/'selected_bounds.csv')
    branches=[t['selected'] for t in rows]
    ref={r['selected']:r for r in rows}
    a5=['anchor_results/'+s for s in CONF['required_control']]
    allpaths=branches+a5
    check(len(branches)==46 and len(set(allpaths))==len(allpaths)==51,'Unambiguous sources')
    for source in (CONF['smoke'] if smoke else allpaths):
        folder=(base/source).resolve()
        check(source in allpaths and folder.is_relative_to(base.resolve()),source)
        items={r['owner']:r for r in read(folder/'optimum.csv')}
        check(set(items)=={'0','1','2'},source)
        raw=[q for q in read(folder/'transfer.csv') if int(q['method'])==0]
        tr={(r['owner'],r['receiver']):r for r in raw}
        check(len(tr)==len(raw)==6,source)
        for (j,i),r in tr.items():
            check(all(Q(r[f])==Q(items[j][f])for f in ('k_kNm','d_kNsm')),source)
            check(Q(r['best_lo'])==Q(items[i]['lower']) and Q(r['best_hi'])==Q(items[i]['upper']),source)
            check(0<Q(r['gain_low'])<=Q(r['gain_high']) and 0<Q(r['best_lo'])<=Q(r['best_hi']),source)
        top=items['2']
        low=Q(top['lower'])
        up=Q(top['upper'])
        def ratio(j,i):
            r=tr[j,i]
            return Q(r['gain_high'])/Q(r['best_lo'])
        saved=max(ratio('2',i)for i in '01')
        separate=max(ratio(i,i)for i in '01')
        check(abs(saved-up)<Q(1,10**12)and 1<=low<=up and separate>=1,source)

        up=max(saved,up)
        if source in ref:
            q=ref[source]
            check(Q(q['shared_low_pct'])<=100*(low-1)<=100*(up-1)<=Q(q['shared_high_pct']),source)
            check(('above'if low>Q(1001,1000)else 'below')==q['status'],source)
        yield source,low,up,separate,dict(branch=source,low_ratio=display(low),upper_stored_ratio=display(up),
            own_stored_ratio=display(separate),upper_fraction=str(up),own_fraction=str(separate),
            optimum_sha256=sha(folder/'optimum.csv'),transfer_sha256=sha(folder/'transfer.csv'))

def crosscheck(x,t,cut,sign):


    with localcontext()as c:
        c.prec=60
        X,T=dec(x),dec(t)
        a,b=D('0'),D('0.999999999')
        for _ in range(CONF['bisection_iterations']):
            mid=(a+b)/2
            if sign=='strict':
                safe=X*(1-mid)/(1+mid)>T
            else:
                safe=X*(1+mid)/(1-mid)<=T
            if safe:a=mid
            else:b=mid
        error=abs((a+b)/2-dec(cut))
        check(error<D('1e-34'),'Independent bisection')
        return format(error,'.12e')

def solve(base,post,smoke=False):
    sources=[];limits=[];scenarios=[]
    for name,L,U,B,meta in problem(base,post,smoke):
        sources.append(meta)
        for lim in CONF['loss_limits_pct']:
            t=1+Q(lim)/100
            c,s,cut,ratio,sign,own=margin(L,U,B,t)
            if cut is not None:
                err=crosscheck(L if sign=='strict' else U,t,cut,sign)
                a,b,_=bounds(L,U,B,cut)
                check(factor(cut)==ratio and (a==t if sign=='strict' else b==t),name)
            else:err=''
            if own is not None:
                own_error=crosscheck(B,t,own,'inclusive')
                check(bounds(L,U,B,own)[2]==t,name)
            else:own_error=''
            limits.append(dict(branch=name,target_pct=lim,common_at_zero=c,own_at_zero=s,comparison=sign,
                max_distortion_pct=display(100*(ratio-1)) if ratio is not None else '',
                common_cut_pct=display(100*cut)if cut is not None else '',own_cut_pct=display(100*own)if own is not None else '',
                cut_fraction=str(cut)if cut is not None else '',own_cut_fraction=str(own)if own is not None else '',
                common_abs_check=err,own_abs_check=own_error))
            last=None
            for ep in CONF['setting_errors_pct']:
                e=Q(ep)/100
                a,b,h=bounds(L,U,B,e)
                status,sep=decide(a,b,h,t)
                if last:check(a<=last[0]and b>=last[1]and h>=last[2],name)
                last=(a,b,h)
                if cut is not None:
                    ok=(e<cut if sign=='strict' else e<=cut)
                    check((status==c)==ok,name)
                check((sep=='feasible')==(own is not None and e<=own),name)
                scenarios.append(dict(branch=name,target_pct=lim,setting_error_pct=ep,
                     common_min_lower_pct=display(100*(a-1)),retained_common_upper_pct=display(100*(b-1)),
                     retained_own_upper_pct=display(100*(h-1)),signed_gain_floor_pp=display(100*(a-h)),
                     common=status,own=sep))
    n=3 if smoke else 51
    check([len(i)for i in (sources,limits,scenarios)]==[n,4*n,36*n],'Output dimensions')
    print('Evaluated',len(sources),'raw source pairs,',len(limits),'levels,',len(scenarios),'sensitivity cases.')
    return {'sources.csv':sources,'limits.csv':limits,'scenarios.csv':scenarios}

def csvbytes(rows):
    a=io.StringIO(newline='')
    writer=csv.DictWriter(a,fieldnames=rows[0].keys(),lineterminator='\n')
    writer.writeheader();writer.writerows(rows)
    return a.getvalue().encode('utf-8-sig')
def main():
    p=argparse.ArgumentParser(description='Conditional decision sensitivity to a setting-dependent model discrepancy.')
    p.add_argument('--mode',choices=['tests','smoke','full','audit','compare'],default='audit')
    p.add_argument('--run',type=Path,default=ROOT)
    p.add_argument('--post',type=Path,default=ROOT/'postanalysis')
    p.add_argument('--out',type=Path)
    args=p.parse_args()
    if args.mode in ('tests','audit','compare'):tests()
    if args.mode=='tests':return
    if args.mode=='smoke':solve(args.run,args.post,True);return
    bundle=solve(args.run,args.post)
    if args.mode=='full':
        if args.out is None:p.error('Supply --out outside this package')
        where=args.out.resolve()
        check(not where.is_relative_to(ROOT)and not ROOT.is_relative_to(where),'Use a separate job folder.')
        where.mkdir(exist_ok=True,parents=True)
        for filename,rows in bundle.items():
            q=where/filename
            check(q.resolve().is_relative_to(where),'Unexpected destination')
            q.write_bytes(csvbytes(rows))
        return
    for filename,rows in bundle.items():
        expected=(ROOT/'decision_checks'/filename).read_bytes()
        check(csvbytes(rows)==expected,filename)
        if args.mode=='compare':
            if args.out is None:p.error('Supply --out for comparison')
            check((args.out/filename).read_bytes()==expected,filename)
    print('Verified three conditional decision tables.')
if __name__=='__main__':main()
