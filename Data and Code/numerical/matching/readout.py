from __future__ import annotations
import csv, io, json, hashlib, argparse, itertools, sys
from pathlib import Path
from decimal import Decimal as Dec, localcontext
from fractions import Fraction as R
from math import sqrt

BASE=Path(__file__).resolve().parents[1]
ONE=R(1)
ZERO=R(0)
def need(ok,tag):
    if not ok: raise ValueError(str(tag))
def read(p):
    with p.open('r',encoding='utf-8-sig',newline='') as fp:
        return list(csv.DictReader(fp))
def digest(path):
    with path.open('rb') as fp:return hashlib.file_digest(fp,'sha256').hexdigest()
def decimal(x):
    if isinstance(x,R):return Dec(x.numerator)/Dec(x.denominator)
    return Dec(x)
def text(x):
    if isinstance(x,(Dec,R)):
        return format(decimal(x),'.29g')
    return str(x)

def observe(x,p=ZERO,q=ZERO,a=ZERO):

    need(0<=p<1 and 0<=q<1 and x>0 and 0<=a<x*(1-p),'Invalid readout range')
    return ((x*(1-p)-a)/(1+q),(x*(1+p)+a)/(1-q))
def margin(H,L,p=ZERO,q=ZERO,a=ZERO):
    need(H>=L>0 and 0<=p<1 and 0<=q<1 and 0<=a<L*(1-p),'Invalid margin range')
    return (H-L)*(1+p*q)-(H+L)*(p+q)-2*a
def boundary(H,L):
    need(H>=L>0,'Order of nominal compliances')
    r=(H-L)/(H+L)

    rd=decimal(r)
    together=rd/(1+(1-rd**2).sqrt())
    return r,together,(H-L)/2

def corners(c,p,q,a):

    values=[(c*(1+u*p)+w*a)/(1+v*q)for u,v,w in itertools.product((-1,1),repeat=3)]
    return min(values),max(values)
def first_overlap(h,l):

    lo=0.;hi=.999999
    for _ in range(70):
        s=(lo+hi)/2
        if corners(h,s,s,0.)[0]>corners(l,s,s,0.)[1]:lo=s
        else:hi=s
    return (lo+hi)/2
def tests():

    p,e,a=boundary(R(9),R(4))
    need(abs(e-Dec('0.2'))<Dec('1e-40') and p==R(5,13) and a==R(5,2),'Analytic pair')
    need(abs(first_overlap(9.,4.)-.2)<1e-11,'Known crossing')
    need(boundary(R(4),R(4))==(0,0,0),'No information with identical readings')
    need(boundary(R(9,1000),R(4,1000))==(p,e,a/1000),'Units')
    need(margin(R(9),R(4),R(1,5),R(1,5))==0,'Closed at contact')
    need(observe(R(9),R(1,5),R(1,5))[0]==observe(R(4),R(1,5),R(1,5))[1]==6,'Touch')
    for k in (R(1,2),R(1),R(3,2)):
        u=R(1,5)*k
        need((margin(R(9),R(4),u,u)>0)==(k<1),'Contact sides')
    n=0
    for H,L in ((R(9),R(4)),(R(17),R(16)),(R(41),R(31)),(R(1),R(1))):
        for p,q,a in itertools.product([ZERO,R(1,100),R(1,5),R(2,5)],[ZERO,R(1,50),R(1,5),R(9,10)],[ZERO,L/10,L/2]):
            x=corners(H,p,q,a);y=corners(L,p,q,a)
            need(x==observe(H,p,q,a) and y==observe(L,p,q,a),'Independent corners')
            need(margin(H,L,p,q,a)==(1-q*q)*(x[0]-y[1]),'Margin identity')
            n+=1
    for bad in [(1,0,1,0),(1,1,0,0),(0,0,0,0),(1,R(1,2),0,R(1,2)),(1,0,0,-1)]:
        try: observe(*bad)
        except ValueError:continue
        raise AssertionError(bad)
    print('Closed-form, scale, invalid inputs and corner checks passed',n)

def encode(rows):
    buf=io.StringIO(newline='')
    w=csv.writer(buf,lineterminator='\n')
    head=list(rows[0]);w.writerow(head)
    for row in rows:
        need(list(row)==head,'Columns')
        w.writerow([text(v) for v in row.values()])
    return buf.getvalue().encode('utf8')

def build(home,pilot=False):
    source={}
    def table(p):
        source[p.relative_to(home).as_posix()]=digest(p)
        return read(p)
    nominal=[];resolution=[];curves=[];trade=[];examples=[];analysis=[]
    cases=['late'] if pilot else ['late','chord']
    for idx,case in enumerate(cases):
        root=home/'matched_routes'
        main=root/('pilot' if pilot else 'formal')/case
        s=table(main/'static.csv')
        H,L=[R(v['Cta'])*10**9 for v in s]
        need([v['route']for v in s]==['0','1']and H>L>0,'Reference path order')
        variants=[('primary',H,L)]
        if not pilot:
            a=table(root/'check'/case/'static.csv')
            for label,key in [('harmonic','Cta'),('fixed_path','Cta'),('fine_rematch','Cta'),('analytic_match','Cta_exact')]:
                vv=sorted([z for z in a if z['case']==label],key=lambda v:v['route'])
                need([v['route']for v in vv]==['0','1'],'Refined order')
                variants.append((label,*[R(v[key])*10**9 for v in vv]))
        for label,h,l in variants:
            r,e,a=boundary(h,l)
            err=abs(float(e)-first_overlap(float(h),float(l)))
            need(err<1e-11,'Bisection check')
            need(margin(h,l,r)==margin(h,l,ZERO,r)==margin(h,l,ZERO,ZERO,a)==0,'Axis thresholds')
            for sign in (-1,1):
                x=R(e)+sign*R(1,10**10)
                need((margin(h,l,x,x)>0)==(sign==-1),'Contact direction')
            resolution.append(dict(pair=case,variant=label,H_nmN=h,L_nmN=l,absolute_nmN=a,
                single_pct=100*r,equal_pct=100*e,bisection_delta=err,one_pct_disjoint=int(margin(h,l,R(1,100),R(1,100))>0)))
        opt=table(main/'optimum.csv')
        tr=table(main/'transfer.csv')
        ratio=next(x for x in opt if x['owner']=='2')
        lo,hi=[100*(R(ratio[k])-1)for k in ('lower','upper')]
        w=[v for v in tr if v['owner']==v['receiver'] and v['method']=='7']
        need(len(w)==2 and lo>0 and hi>=lo,'Matched losses')
        proposed=max(R(v['loss_high_pct'])for v in w)
        r,e,a=boundary(H,L)
        tau=(decimal(H*L)).sqrt()
        diff=abs(tau-decimal(H)*(1-e)/(1+e))
        need(diff<Dec('1e-38'),'Contact reading')
        nominal.append(dict(pair=case,H_nmN=H,L_nmN=L,absolute_nmN=a,single_pct=100*r,equal_pct=e*100,
            touch_nmN=tau,common_lo_pct=lo,common_hi_pct=hi,known_M7_hi_pct=proposed))
        for name,p,q,a in [('perfect',ZERO,ZERO,ZERO),('both_0p5',R(1,200),R(1,200),ZERO),
                           ('both_1',R(1,100),R(1,100),ZERO),('disp_1',R(1,100),ZERO,ZERO),
                           ('both_2',R(1,50),R(1,50),ZERO),('both_4',R(1,25),R(1,25),ZERO),
                           ('disp_touch',r,ZERO,ZERO),('abs_touch',ZERO,ZERO,(H-L)/2)]:
            x=observe(H,p,q,a);y=observe(L,p,q,a)
            g=x[0]-y[1];ok=int(g>0)
            need(ok==int(margin(H,L,p,q,a)>0) and x==corners(H,p,q,a) and y==corners(L,p,q,a),'Interval order')
            examples.append(dict(pair=case,scenario=name,p_pct=p*100,q_pct=q*100,absolute_nmN=a,
                    high_min=x[0],high_max=x[1],low_min=y[0],low_max=y[1],gap_nmN=g,
                    disjoint=ok,ideal_loss_lo_pct=ZERO if ok else lo,ideal_loss_hi_pct=ZERO if ok else hi,
                    policy_hi_pct=proposed if ok else hi))

        stop=[R(1,25),R(3,200)][idx]
        for j in range(81):
            v=stop*j/80
            left=observe(H,v,v)[0];right=observe(L,v,v)[1]
            curves.append(dict(pair=case,j=j,s_pct=v*100,lower_of_high_nmN=left,upper_of_low_nmN=right,
                    gap_nmN=left-right,disjoint=int(left>right)))
            q=r*j/80;p=(r-q)/(1-r*q)
            need(margin(H,L,p,q)==0,'Two-axis contact')
            trade.append(dict(pair=case,j=j,q_pct=q*100,p_pct=p*100))

        for phase,x,y,bottom,top,left_closed,right_closed in [
                        ('resolved',0,100*e,ZERO,ZERO,1,0),('ambiguous',100*e,4,lo,hi,1,1)]:
            analysis.append(dict(pair=case,interval=phase,begin_pct=x,end_pct=y,
                left_closed=left_closed,right_closed=right_closed,lower_pct=bottom,upper_pct=top))
        print(case,'contact in nm/N',float((H-L)/2),'single (%)',float(r*100),'both (%)',float(e*100))
    groups=dict(thresholds=nominal,refinement=resolution,curves=curves,tradeoff=trade,examples=examples,minimax=analysis)
    blobs={k+'.csv':encode(v)for k,v in groups.items()}
    stamps=dict(stage='pilot'if pilot else 'full',precision=50,source=digest(Path(__file__)),inputs=source,
                outputs={k:hashlib.sha256(data).hexdigest() for k,data in blobs.items()})
    return blobs,(json.dumps(stamps,indent=2,sort_keys=True)+'\n').encode()

def execute(home,pilot=False,write=False,verify_provenance=True):
    files,stamp=build(home,pilot)
    target=(home/'logs'/'readout_pilot')if pilot else (home/'readout')
    if write:
        target.mkdir(parents=True,exist_ok=True)
        for k,data in files.items():(target/k).write_bytes(data)
        (target/'audit.json').write_bytes(stamp)
    if verify_provenance:
        need(set(target.glob('*.csv'))=={target/k for k in files},'Readout file list')
        for k,data in files.items():
            need((target/k).read_bytes()==data,k)
        if home!=BASE:need((target/'audit.json').read_bytes()==stamp,'Readout provenance')
    print('Pilot' if pilot else 'Analysis','readout files',len(files),'checked')
    return files
def main():
    ap=argparse.ArgumentParser(description='Single-observation minimax decision for two known cable maps.')
    ap.add_argument('home',nargs='?',type=Path,default=BASE)
    ap.add_argument('--mode',choices=['tests','smoke','full','check'],default='check')
    ap.add_argument('--compare',type=Path)
    args=ap.parse_args()
    with localcontext() as ctx:
        ctx.prec=50
        tests()
        if args.mode=='tests':return
        home=args.home.resolve()
        if args.mode in ['smoke','full']:execute(home,pilot=True,write=True)
        if args.mode=='smoke':return
        data=execute(home,write=args.mode=='full')
        if args.compare:
            need(execute(args.compare.resolve())==data,'Readout comparison')
            print('Six readout outputs agree byte for byte')
if __name__=='__main__':main()

