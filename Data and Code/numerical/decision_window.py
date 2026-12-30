from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
import argparse,io,csv,hashlib
def check(x,s):
    if not x:raise ArithmeticError(s)
def dec(v):
    return D(v.numerator)/D(v.denominator)
def fmt(v):
    return '' if v is None else format(dec(v) if isinstance(v,F) else v,'.21g')
def rows(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def scale(e):
    check(F(0)<=e<1,'relative error out of range')
    return (1+e)/(1-e)
def window(L,U,B,T):
    check(1<=L<=U and B>=1 and T>=1,(L,U,B,T))
    if L>T:
        common='excluded';op='<';cut=(L-T)/(L+T)
        check(L/scale(cut)==T,'strict limit')
    elif U<=T:
        common='feasible';op='<=';cut=(T-U)/(T+U)
        check(U*scale(cut)==T,'inclusive limit')
    else:
        common='open';op='';cut=None


    saving=sl=su=None
    if L>B:
        q=dec(L/B).sqrt()
        saving=(q-1)/(q+1)
        sl=F(0);su=F(1)
        for _ in range(128):
            mid=(sl+su)/2
            if L>B*scale(mid)**2:sl=mid
            else:su=mid
        check(dec(sl)-D('1e-50')<=saving<=dec(su)+D('1e-50'),'savings threshold')
        check(L>B*scale(sl)**2 and L<=B*scale(su)**2,'endpoint direction')
    display=lambda v:fmt(None if v is None else 100*v)
    return dict(rule=common,inequality=op,common_error_limit_pct=display(cut),
                positive_saving_strict_limit_pct=display(saving),positive_saving_at_zero=int(L>B),
                saving_lower_pp=fmt(100*(L-B)),limit_down_fraction=str(sl)if sl is not None else '',
                limit_up_fraction=str(su) if su is not None else '')
def triples(folder):
    o={int(r['owner']):r for r in rows(folder/'optimum.csv')}
    u={(int(r['owner']),int(r['receiver'])):r for r in rows(folder/'transfer.csv') if r['method']=='0'}
    check(len(o)==3 and len(u)==6,folder)
    def ratio(i,j):
        row=u[i,j]
        check(F(row['best_lo'])==F(o[j]['lower']),folder)
        return F(row['gain_high'])/F(row['best_lo'])
    H=max(ratio(2,0),ratio(2,1))
    check(abs(H-F(o[2]['upper']))<F(1,10**11),'retained setting')
    return F(o[2]['lower']),max(H,F(o[2]['upper'])),max(ratio(0,0),ratio(1,1))
def cases(home,margin,family):
    for r in rows(margin/'sources.csv'):
        f=home/r['branch']
        t=triples(f)
        check(t==tuple(F(r[k]) for k in ['low_ratio','upper_fraction','own_fraction']),r['branch'])
        yield 'baseline',r['branch'],t
    for r in rows(family/'amplitude.csv'):
        f='a%04d/%s'%(round(float(r['amplitude_m'])*1000),'tight'if int(r['tight'])else'original')
        yield 'regular',f,triples(family/f)
    for r in rows(family/'focus/focus.csv'):
        f='focus/n%s_a%04d'%(r['n_el'],round(float(r['amplitude_m'])*1000))
        yield 'refined',f,triples(family/f)
def evaluate(home,margin,family,mode):
    T=F(1001,1000)
    p=window(F(6,5),F(5,4),F(1),F(11,10))
    check(p['rule']=='excluded' and p['positive_saving_at_zero']==1,'outside')
    check(window(F(1),F(1),F(1),F(1))['common_error_limit_pct']=='0','equality')
    check(window(F(1),F(2),F(1),T)['rule']=='open','open')
    if mode=='test':return
    orig={r['branch']:r for r in rows(margin/'limits.csv')if F(r['target_pct'])==F(1,10)}
    z=[]
    for kind,folder,(L,U,B)in cases(home,margin,family):
        if mode=='pilot' and folder not in ('anchor_results/locked/refined','a0750/original','focus/n576_a0770'):continue
        res=window(L,U,B,T)
        if kind=='baseline':
            ref=orig[folder]
            check(res['rule']==ref['common_at_zero'],folder)
            if res['inequality']:
                check(abs(F(res['common_error_limit_pct'])-F(ref['common_cut_pct']))<F(1,10**17),folder)
        z.append(dict(group=kind,source=folder,criterion_pct='0.1',lower=fmt(L),retained_common=fmt(U),retained_own=fmt(B),**res))
    check(len(z)==(3 if mode=='pilot'else 71),'cases')
    stream=io.StringIO()
    wr=csv.DictWriter(stream,fieldnames=list(z[0]),lineterminator='\n');wr.writeheader();wr.writerows(z)
    return stream.getvalue().encode('utf8')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=['test','pilot','run','audit'])
    parser.add_argument('home',type=Path)
    parser.add_argument('work',type=Path)
    args=parser.parse_args()
    with localcontext() as ctx:
        ctx.prec=65
        w=args.work.resolve()
        z=evaluate(args.home,w/'decision_checks',w/'family_results',args.mode)
        if args.mode!='test':
            f=w/'decision_windows'/('pilot.csv' if args.mode=='pilot'else'windows.csv')
            if args.mode=='audit':
                check(f.read_bytes()==z,'window audit')
                check((f.parent/'pilot.csv').read_bytes()==evaluate(args.home,w/'decision_checks',w/'family_results','pilot'),'pilot audit')
            else:
                if w.is_relative_to(Path(__file__).resolve().parent):raise ValueError('Use separate work')
                f.parent.mkdir(parents=True,exist_ok=True)
                f.write_bytes(z)
            print('Cases',z.count(b'\n')-1,'SHA-256',hashlib.sha256(z).hexdigest())
        print(args.mode,'OK')
