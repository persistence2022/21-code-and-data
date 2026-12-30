from __future__ import annotations
import argparse,csv,io
from fractions import Fraction as Q
from pathlib import Path
from continuation import integer_replay as iv
from continuation.integer_replay import N,R,one,zero,fixed,scaled,dot,ceiling
ROOT=Path(__file__).resolve().parent

def need(ok,s):
    if not ok:raise ArithmeticError(s)
def intersect(x,y):
    a=max(x.lo,y.lo);b=min(x.hi,y.hi)
    need(a<=b,'Empty intersection')
    return R(a,b)
def middle(x):
    p=(x.lo+x.hi)//2
    return R(p,p)
def half_width(x):return max(middle(x).lo-x.lo,x.hi-middle(x).hi)
def sym(r):return R(-r,r)
def scalar(x):
    p=x.v.sqrt().inv()
    return Dual(p,[-p*p*p*fixed(Q(1,2))*d for d in x.d])

class Dual:
    __slots__=('v','d')
    def __init__(self,v,d=None):
        self.v=v;self.d=d if d is not None else [zero]*6
    def __add__(self,y):
        return Dual(self.v+y.v,[p+q for p,q in zip(self.d,y.d,strict=True)])
    def __sub__(self,y):
        return Dual(self.v-y.v,[p-q for p,q in zip(self.d,y.d,strict=True)])
    def __mul__(self,y):
        return Dual(self.v*y.v,[self.v*q+p*y.v for p,q in zip(self.d,y.d,strict=True)])
    def scale(self,w):
        return Dual(self.v*w,[p*w for p in self.d])
def vec(i):return [one if j==i else zero for j in range(6)]
def form(w,v):
    return sum((a.scale(b) for b,a in zip(w,v,strict=True)),Dual(zero))

def equations(z,y,t):
    h,*u=[Dual(q,vec(i))for i,q in enumerate(y)]
    parameter=Dual(t,vec(5))
    c=[h]*7+[Dual(z['Tip'][0])]
    g=[Dual(zero),Dual(zero),*u,Dual(zero),Dual(zero)]
    w=[];r=[]
    for i in range(7):
        delta=(g[i+1]-g[i]) if i<6 else (c[i+1]-c[i])
        d=delta.scale((z['X'][i+1]-z['X'][i]).inv())
        square=d*d
        cs=scalar(Dual(one)+(square*parameter if i<6 else square))
        for j in [i,i+1]:
            w.append(c[j]*cs)
            r.append(g[j]*cs)
    def fk(i):
        return w[i]*form(z['K'+str(i)],r)
    rows=[form(z['B'],w)-Dual(z['Target'][0]),form(z['B'],r),form(z['R'],r),
          sum((fk(j)for j in range(14)),Dual(zero)),
          sum((x*x for x in u),Dual(-one))]
    return [p.scale(q)for p,q in zip(rows,z['Scale'],strict=True)],form(z['J'],r).scale(fixed(2*10**9))

def remainder(rows,pre):
    jac=list(zip(*(r.d[:5]for r in rows)))
    return [[(one if i==j else zero)-dot(m,c) for j,c in enumerate(jac)]for i,m in enumerate(pre)]

def linear(E,q):
    norm=max(sum(x.bound()for x in row) for row in E)
    need(norm<N,'No contraction for derivative')
    rad=ceiling(max(x.bound()for x in q)*N,N-norm)
    block=[sym(rad)]*len(E)
    for k in range(9):
        block=[intersect(v,b+dot(r,block)) for b,r,v in zip(q,E,block,strict=True)]
    return block,norm

def unit():
    i=fixed


    eq=[[i(Q(1,4)),i(Q(1,8))],[i(Q(-1,8)),zero]]
    z,n=linear(eq,[one,i(2)])
    for a,q in zip(z,[Q(80,49),Q(88,49)]):
        need(a.lo<=q*N<=a.hi,'Direct solve')
    need(n*8==3*N,'Row norm')
    for j in range(6):
        x=scalar(Dual(i(4),vec(j)))
        need(x.v.lo*2<=N<=x.v.hi*2 and x.d[j].lo*16<=-N<=x.d[j].hi*16,'Reciprocal square root')
    try:linear([[one]],[one])
    except ArithmeticError:pass
    else:raise ArithmeticError('Noncontracting solve')
    print('Derivative basis, analytic system and failed contraction tested')

def load(home,kind):
    family=home/'family_results'/'inclusion'
    system=kind if kind in ('integral','discrete')else 'integral'
    data=[r for r in iv.get(family/'inclusion.csv')if r['metric']==system]
    z=iv.coeff(family,system)
    if kind in ('main','refined'):
        path=home/'continuum_results'/kind
        raw=iv.get(path/'coefficients.csv')
        need(len(raw)==238 and len({(p['parameter'],p['row'],p['col'])for p in raw})==238,'Continuum matrices')
        for r in raw:
            k=r['parameter']
            if k=='K':k+=r['row']
            z[k][int(r['col'])]=R(fixed(r['value_low']).lo,fixed(r['value_high']).hi)
        evidence=iv.get(path/'branch.csv')
        need(len(evidence)==len(data)==128 and all(Q(r['image_ratio'])<1 for r in evidence),'Prior inclusion')
    return data,z

def slopes(z,y,P,t,loops):


    for j in range(loops):
        m=[middle(v)for v in y];h=middle(t)
        center,_=equations(z,m,h)
        full,_=equations(z,y,t)
        E=remainder(full,P)
        dt=t-h;dy=[v-c for v,c in zip(y,m)]
        param=[q.d[5] for q in full]
        new=[]
        for i,row in enumerate(P):

            delta=dot(row,[u.v for u in center])+dot(row,param)*dt
            new.append(intersect(y[i],m[i]-delta+dot(E[i],dy)))
        y=new
    f,g=equations(z,y,t)
    q=[-dot(k,[r.d[5]for r in f]) for k in P]
    yp,norm=linear(remainder(f,P),q)
    d=g.d[5]+dot(g.d[:5],yp)

    u=[zero,zero,*y[1:],zero,zero]
    terms=[]
    for i in range(1,6):
        slope=(u[i+1]-u[i])*(z['X'][i+1]-z['X'][i]).inv()
        length=slope*slope
        cos=(one+t*length).sqrt().inv()
        weighted=dot(z['J'][2*i:2*i+2],u[i:i+2])
        terms.append(-weighted*length*cos*cos*cos*fixed(10**9))
    direct=intersect(g.d[5],sum(terms,zero))
    matched=dot(g.d[:5],yp)
    change=intersect(d,direct+matched)
    need(direct.lo>0 and matched.hi<0,'Opposed terms')
    share=direct*(-matched).inv()
    fields={'compensation':share,'held':direct,'fit':matched}
    fields.update({'span'+str(i+1):e for i,e in enumerate(terms)})
    extra={k+'_'+p:scaled(b)for k,v in fields.items()for p,b in [('low',v.lo),('high',v.hi)]}
    return g.v,change,g.v+fixed(2)*t*change,norm,max(half_width(x)for x in y),extra

def branch(home,kind,pilot=False,splits=1,loops=3):
    data,z=load(home,kind)
    need(len(data)==128 and splits>0,'Amplitude intervals')
    result=[]
    for k,line in enumerate(data):
        if pilot and k not in (0,63,127):continue
        ctr=[fixed(float(line['center_'+str(j)]))for j in range(5)]
        mat=[[fixed(float(line[f'B{i}{j}']))for j in range(5)]for i in range(5)]
        y=[x+sym(N//1250)for x in ctr]
        for l in range(splits):
            idx=k*splits+l
            lo=Q(6*idx,5*128*splits);hi=Q(6*(idx+1),5*128*splits)
            t=R(fixed(lo**2).lo,fixed(hi**2).hi)
            val,dg,dm,q,width,extra=slopes(z,y,mat,t,loops)
            need(val.lo>0,'Positive slope comparison')
            result.append(dict(metric=kind,slab=k,sub=l,a_left=str(float(lo)),a_right=str(float(hi)),
                value_low=scaled(val.lo),value_high=scaled(val.hi),slope_t_low=scaled(dg.lo),slope_t_high=scaled(dg.hi),
                rate_a_low=scaled(dm.lo),rate_a_high=scaled(dm.hi),**extra,q=scaled(q),width=scaled(width)))
    b=lambda k:max(Q(z[k])for z in result)
    a=lambda k:min(Q(z[k])for z in result)
    print(kind,'boxes',len(result),'Gamma t',float(a('slope_t_low')),float(b('slope_t_high')),
           'M a',float(a('rate_a_low')),float(b('rate_a_high')),'q',float(b('q')),'max radius',float(b('width')),flush=True)
    return result

def secants(home,tab,kind):
    pts=iv.get(home/'continuum_results'/kind/'points.csv')
    out=[]
    for x,y in zip(pts,pts[1:]):
        a=Q(x['amplitude_m']);b=Q(y['amplitude_m'])
        q=[r for r in tab if a<=Q(r['a_left']) and Q(r['a_right'])<=b]
        need(len(q) in (16,128) and Q(q[0]['a_left'])==a and Q(q[-1]['a_right'])==b,'Secant range')
        for name in ('slope_t','rate_a'):
            t=name=='slope_t'
            u,v=(1,1) if t else (a,b)
            h=b*b-a*a if t else b-a
            lo=(v*Q(y['moment_low'])-u*Q(x['moment_high']))/h
            hi=(v*Q(y['moment_high'])-u*Q(x['moment_low']))/h
            lower=min(Q(r[name+'_low'])for r in q)
            upper=max(Q(r[name+'_high'])for r in q)
            need(lower<=lo<=hi<=upper,'Cross-check with point enclosures')
            out.append(dict(metric=kind,field=name,a0=str(float(a)),a1=str(float(b)),slope_low=scaled(fixed(lo).lo),
                slope_high=scaled(fixed(hi).hi),bound_low=scaled(fixed(lower).lo),bound_high=scaled(fixed(upper).hi)))
    need(len(out)==14,'Two derivatives and seven secants')
    return out

def fmt(tab):
    out=io.StringIO()
    w=csv.DictWriter(out,list(tab[0]),lineterminator='\n')
    w.writeheader();w.writerows(tab)
    return out.getvalue().encode('utf8')

def collect(home,pilot=False):
    rows=[];limits=[];checks=[]
    for kind in ('integral','discrete','main','refined'):
        z=branch(home,kind,pilot)
        rows.extend(z)
        if not pilot and kind in ('main','refined'):
            checks.extend(secants(home,z,kind))
        summary=dict(metric=kind,intervals=len(z))
        for tag in ('value','slope_t','rate_a'):
            for col,f in [('_low',min),('_high',max)]:
                key=tag+col
                summary[key]=f((x[key]for x in z),key=Q)
        summary['max_q']=max((r['q']for r in z),key=Q)
        summary['negative_normalized']=sum(Q(r['slope_t_high'])<0 for r in z)
        summary['positive_absolute']=sum(Q(r['rate_a_low'])>0 for r in z)
        limits.append(summary)
    result={'slopes':rows,'limits':limits}
    fine=branch(home,'refined',pilot,splits=8)
    result['fine']=fine
    if checks:
        result['secants']=checks
        result['fine_secants']=secants(home,fine,'refined')
    return result

def validate(home):
    for mode,n in [('pilot',3),('full',128)]:
        p=home/'order_results'/mode
        a=iv.get(p/'slopes.csv')
        z=iv.get(p/'limits.csv')
        need(len(z)==4 and len(a)==4*n,'Counts')
        for t in z:
            v=[r for r in a if r['metric']==t['metric']]
            need(len(v)==n and max(Q(r['q'])for r in v)<1,'Derivative enclosure')
            need(int(t['negative_normalized'])==sum(Q(r['slope_t_high'])<0 for r in v),'Normalized derivative')
            need(int(t['positive_absolute'])==sum(Q(r['rate_a_low'])>0 for r in v),'Absolute derivative')
            if mode=='full':
                need([int(row['slab'])for row in v]==list(range(128)),'Full parameter coverage')
                for j,r in enumerate(v):
                    need(Q(r['a_left'])==Q(6*j,5*128)and Q(r['a_right'])==Q(6*(j+1),5*128),'Interval edges')
        if mode=='full':
            comp=[]
            for k in ['main','refined']:
                comp.extend(secants(home,[x for x in a if x['metric']==k],k))
            need(fmt(comp)==(p/'secants.csv').read_bytes(),'Point check')
        fine=iv.get(p/'fine.csv')
        need(len(fine)==n*8,'Number of fine subintervals')
        old={int(x['slab']):x for x in a if x['metric']=='refined'}
        for j,r in enumerate(fine):
            k=int(r['slab']);l=int(r['sub'])
            if mode=='full':need(j==8*k+l and l<8 and k<128,'Subinterval order')
            need(Q(r['a_left'])==Q(6*(8*k+l),5*1024)and
                 Q(r['a_right'])==Q(6*(8*k+l+1),5*1024),'Fine subinterval')
            x=old[k]
            for name in ['slope_t','rate_a','held','fit','compensation']+['span'+str(k)for k in range(1,6)]:
                al=name+'_low';ar=name+'_high'
                need(max(Q(x[al]),Q(r[al]))<=min(Q(x[ar]),Q(r[ar])),'Fine and coarse overlap')
            need(Q(r['fit_high'])<0<Q(r['held_low']) and
                 0<Q(r['compensation_low'])<=Q(r['compensation_high'])<1,'Partial offset')
            need(Q(r['slope_t_high'])<0<Q(r['rate_a_low']),'Derivative signs')
            for i in [1,4]:need(Q(r[f'span{i}_low'])>0,'Positive direct contribution')
            for i in [2,3,5]:need(Q(r[f'span{i}_high'])<0,'Negative direct contribution')
            need(Q(r['span1_low'])>-Q(r['span3_low']) and
                 -Q(r['span3_high'])>max(Q(r['span4_high']),-Q(r['span2_low']),-Q(r['span5_low'])),'Dominant span pair')
        if mode=='full':
            need(fmt(secants(home,fine,'refined'))==(p/'fine_secants.csv').read_bytes(),'Fine secant test')
        print(mode,len(a),'slopes and',len(fine),'fine subintervals checked')

def main():
    need(__debug__,'Use Python without -O')
    ap=argparse.ArgumentParser(description='Implicit derivatives of the stationary inertial cross moment.')
    ap.add_argument('mode',choices=['unit','pilot','run','audit','replay'])
    ap.add_argument('--work',type=Path,default=ROOT)
    args=ap.parse_args()
    home=args.work.resolve()
    if args.mode=='unit':return unit()
    if args.mode=='audit':return validate(home)
    for mode in (['pilot','full'] if args.mode=='replay' else ['pilot'if args.mode=='pilot'else 'full']):
        data=collect(home,mode=='pilot')
        dest=home/'order_results'/mode
        if args.mode!='replay':
            need(not home.is_relative_to(ROOT),'A separate work directory is required')
            dest.mkdir(parents=True,exist_ok=True)
        for key,rows in data.items():
            f=dest/(key+'.csv')
            if args.mode=='replay':need(f.read_bytes()==fmt(rows),('Different',key))
            else:f.write_bytes(fmt(rows))
    if args.mode!='pilot':validate(home)

if __name__=='__main__':main()

