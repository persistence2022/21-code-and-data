from __future__ import annotations
import argparse, bisect, csv, io, itertools, json, math
from fractions import Fraction as Q
from pathlib import Path
from continuation import integer_replay as ir

ROOT=Path(__file__).resolve().parent
S=10**60

def need(ok,msg):
    if not ok: raise ArithmeticError(msg)
def ceil(x,y):return -((-x)//y)
def number(v,places=60):
    a,b=divmod(abs(v),10**places)
    return ('-' if v<0 else '')+str(a)+'.'+str(b).zfill(places)

class Bound:
    __slots__=('l','h')
    def __init__(self,l,h):
        need(type(l)is int and type(h)is int and l<=h,'Invalid endpoints')
        self.l,self.h=l,h
    def __add__(self,b):return Bound(self.l+b.l,self.h+b.h)
    def __sub__(self,b):return Bound(self.l-b.h,self.h-b.l)
    def __neg__(self):return Bound(-self.h,-self.l)
    def __mul__(self,b):
        a=self.l*b.l,self.l*b.h,self.h*b.l,self.h*b.h
        return Bound(min(a)//S,ceil(max(a),S))
    def div(self,k):
        need(k>0,'Divisor')
        return Bound(self.l//k,ceil(self.h,k))
    def inv(self):
        need(self.l>0,'Positive denominator required')
        return Bound(S*S//self.h,ceil(S*S,self.l))
    def root(self):
        need(self.l>=0,'Square root')
        return Bound(math.isqrt(self.l*S),math.isqrt(self.h*S)+1)
    def mid(self):
        v=(self.l+self.h)//2
        return Bound(v,v)
    def expand(self,d):
        return Bound(self.l-d,self.h+d)
    def mag(self):return max(self.h,-self.l)
    def contains(self,x):
        return self.l<=S*x<=self.h
    def fields(self,key):
        return {key+'_low':number(self.l),key+'_high':number(self.h)}
    def convert(self):
        return ir.R(self.l*ir.N//S,ceil(self.h*ir.N,S))

def I(q):
    q=Q(q)
    return Bound((q.numerator*S)//q.denominator,ceil(q.numerator*S,q.denominator))
zero,one,two=I(0),I(1),I(2)

def mul(a,b):

    m=len(a)+len(b)-1
    lo=[0]*m;hi=[0]*m
    for j,c in enumerate(a):
        if c.l==c.h==0:continue
        for k,d in enumerate(b):
            h=j+k
            p=c.l*d.l,c.l*d.h,c.h*d.l,c.h*d.h
            lo[h]+=min(p);hi[h]+=max(p)
    return [Bound(x//S,ceil(y,S))for x,y in zip(lo,hi)]
def scale(a,t):return [v*t for v in a]
def subtract(a,b):return [x-y for x,y in itertools.zip_longest(a,b,fillvalue=zero)]
def total(a):return Bound(sum(v.l for v in a),sum(v.h for v in a))
def unit_area(a):return total([u.div(j+1)for j,u in enumerate(a)])
def multiply(a,b):return [mul(x,y) for x,y in zip(a,b,strict=True)]
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def at(data,x):
    i=max(0,bisect.bisect_right(list(data),x)-1)
    x0=list(data)[i]
    if i+1==len(data)or x<=x0:return data[x0]
    x1=list(data)[i+1]
    return data[x0]+(x-x0)*(data[x1]-data[x0])/(x1-x0)
def reciprocal(a,b,degree):


    q=(a-b)/a
    need(a>0 and b>0 and abs(q)<1,'Invalid stiffness')
    z=1/a
    values=[I(z)]
    for k in range(degree):
        z*=q
        values.append(I(z))
    err=I(abs(z*q)/(1-abs(q))).h
    values[0]=values[0].expand(err)
    return values,err

class Beam:
    def __init__(self,stiffness,density,guide,ratio,degree):
        self.x=guide
        self.limit=ratio;self.degree=degree
        need(sorted(stiffness)==list(stiffness)==list(density),'Station order')
        need(guide[0]==min(stiffness)==0 and guide[-1]==max(stiffness),'Beam extent')
        need(min(stiffness.values())>0 and min(density.values())>0,'Positive inputs')
        knots=sorted(set(stiffness)|set(guide))
        self.edges=[knots[0]]
        for x,y in itertools.pairwise(knots):
            a,b=at(stiffness,x),at(stiffness,y)
            n=max(1,math.ceil(abs(a-b)/(min(a,b)*ratio)))
            self.edges.extend(x+(y-x)*j/n for j in range(1,n+1))
        self.dx=[];self.mu=[];self.inv=[];self.tip=[];self.spans=[]
        self.rem=0;self.ratio=Q(0)
        self.arms=[[ ]for j in range(2*len(guide)-2)]
        for x,y in itertools.pairwise(self.edges):
            d=y-x
            a,b=at(stiffness,x),at(stiffness,y)
            q=abs(b-a)/a
            self.ratio=max(q,self.ratio)
            need(q<=ratio and d>0,'Cell ratio')
            p,err=reciprocal(a,b,degree)
            self.inv.append(p)
            self.rem=max(self.rem,err)
            m1,m2=at(density,x),at(density,y)
            self.mu.append([I(m1),I(m2-m1)])
            self.dx.append(I(d))
            self.tip.append([I(guide[-1]-x),I(-d)])
            i=bisect.bisect_right(guide,x)-1
            a,b=guide[i],guide[i+1]
            self.spans.append(i)
            need(a<=x<y<=b,'Guide knot')
            for j,col in enumerate(self.arms):
                col.append(([I((b-x)/(b-a)),I(-d/(b-a))]if j==2*i else
                    [I((x-a)/(b-a)),I(d/(b-a))]if j==2*i+1 else [zero]))
    def area(self,p):
        return total([h*unit_area(a)for h,a in zip(self.dx,p,strict=True)])
    def primitive(self,p,reverse=False):



        out=[None]*len(p)
        carry=zero
        for i in (reversed(range(len(p))) if reverse else range(len(p))):
            h=self.dx[i]
            terms=[(h*x).div(j+1)for j,x in enumerate(p[i])]
            fresh=carry+total(terms)
            out[i]=[fresh]+[-u for u in terms] if reverse else [carry]+terms
            carry=fresh
        return out
    def integrate_twice(self,p,reverse=False):
        return self.primitive(self.primitive(p,reverse),reverse)
    def inner(self,v,w):
        return self.area(multiply(self.mu,multiply(v,w)))
    def bend(self,moment):
        return self.integrate_twice(multiply(moment,self.inv))
    def T(self,v):
        load=multiply(self.mu,v)
        return self.bend(self.integrate_twice(load,True))
    def trace(self):

        diag=self.primitive(self.integrate_twice(self.inv))
        return two*self.area(multiply(self.mu,diag))
    def trial(self):
        L=self.edges[-1]
        return [[I((a/L)**2),I(2*a*(b-a)/L**2),I(((b-a)/L)**2)]
                for a,b in itertools.pairwise(self.edges)]
    def normalize(self,v,k=22):


        factor=total(v[-1]).mid().inv()
        return [[(s*factor).mid() for s in row[:k+1]]for row in v]
    def modes(self,it):
        v=self.trial()
        trace=self.trace()
        log=[]
        for k in range(it+1):
            Tv=self.T(v)
            inner=self.inner(v,v)
            norm=inner.root()
            rq=self.inner(v,Tv)*inner.inv()
            r=rq.mid()
            dev=[subtract(f,scale(w,r))for f,w in zip(Tv,v,strict=True)]
            dsq=self.inner(dev,dev)
            need(dsq.h>=0,'Residual norm')
            res=Bound(0,dsq.h).root().h
            upper=trace.h-rq.l
            lower=r.l-upper
            need(lower>0 and rq.l>0 and upper>0,'Gap')
            distance=ceil(S*res,lower)
            relative=ceil(S*res,norm.l)


            iso=lower>relative
            log.append(dict(iteration=k,**trace.fields('trace_s2'),**rq.fields('rayleigh_s2'),
                remainder_s2=number(upper),gap_s2=number(lower),residual_s2=number(relative),
                projection_error=number(distance),trial_norm=number(norm.l),isolated=int(iso)))
            if k<it:v=self.normalize(Tv)
        need(iso and distance<norm.l,'First mode has not been isolated')
        self.eig=Bound(rq.l,r.h+relative)
        self.omega=self.eig.inv().root()
        self.log=log
        return v,distance
    def col(self,x,v,e):
        inner=self.inner(v,x)
        radius=ceil(e*self.inner(x,x).root().h,S)
        return inner.expand(radius)
    def coefficients(self,it):
        v,e=self.modes(it)
        tx=self.bend(self.tip)
        den=self.col(tx,v,e)
        need(den.l>0,'Orient first mode by its value at the tip')
        self.tip_x=tx
        d=len(self.arms)
        self.A=[[zero for k in range(d)]for i in range(d)]
        self.B=[];self.R=[];self.J=[]
        for j,n in enumerate(self.arms):
            c=multiply(self.inv,n)
            disp=self.integrate_twice(c)
            self.B.append(self.col(disp,v,e)*den.inv())
            self.R.append(self.area(multiply(c,self.tip)))
            self.J.append(self.inner(tx,disp))
            for l in [j//2*2,j//2*2+1]:
                self.A[j][l]=self.area(multiply(c,self.arms[l]))
        self.J_tip=self.inner(tx,tx)
        self.mass=self.area(self.mu)
        return self


def unit():
    b=Beam({Q(0):Q(1),Q(1):Q(1)},{Q(0):Q(1),Q(1):Q(1)},
           [Q(0),Q(1)],Q(1,5),32).coefficients(14)
    test={'mass':(b.mass,1),'trace':(b.trace(),Q(1,12)),
          'tip displacement':(total(b.tip_x[-1]),Q(1,3)),
          'tip moment':(b.J_tip,Q(11,420)),
          'unit couple moment':(total(b.J),Q(13,360)),
          'unit couple cross':(total(b.R),Q(1,2)),
          'unit couple self':(total([total(z)for z in b.A]),1),
          'linear arm self':(b.A[0][0],Q(1,3)),
          'mixed arm':(b.A[0][1],Q(1,6))}
    for name,(x,q)in test.items():
        need(x.contains(q) and x.h-x.l<10**16,name)


    def sign(y):
        z=y.root()
        need(z.l>S*17//10 and z.h<2*S,'Prismatic beam spectral range')
        v=two;u=one
        for i in range(1,25):
            u=(u*(-I(4))*y*y).div(math.prod(range(4*i-3,4*i+1)))
            v=v+u
        return Bound((v-u).l,v.h)
    lo=sign(Bound(b.omega.l,b.omega.l))
    hi=sign(Bound(b.omega.h,b.omega.h))
    need(lo.l>0>hi.h,'Uniform beam characteristic equation')


    need(total(b.B).l>0,'Orientation')
    for a,c in [(Q(1),Q(4,5)),(Q(11,10),Q(13,10)),(Q(7),Q(7))]:
        inv,_=reciprocal(a,c,18)
        for j in range(21):
            t=Q(j,20)
            z=total([coef*I(t**k)for k,coef in enumerate(inv)])
            need(z.contains(1/(a+(c-a)*t)),'Reciprocal')
    print('Unit beam, 9 exact integrals, 63 reciprocal probes and first spectral bracket passed')
    print('Unit beam frequency',number(b.omega.l),number(b.omega.h))

def distributed(root,fam,mode):
    config=json.loads((root/'config/study.json').read_text('utf-8'),parse_float=Q)
    scale5=config['model']['scale5']
    stations=read(root/'input/blade5.csv')
    base=Q(stations[0]['radius_m'])
    st={Q(x['radius_m'])-base:Q(x['edge_Nm2'])for x in stations}
    mu={Q(x['radius_m'])-base:scale5*Q(x['mass_kgpm'])for x in stations}
    chord={Q(x['radius_m'])-base:Q(x['chord_m'])for x in read(root/'input/chord5.csv')}
    need(len(st)==len(mu)==49 and len(chord)==17,'Blade tables')


    path=fam/'inclusion'/'coefficients_integral.csv'
    raw=read(path)
    def from_hex(name):
        return [Q(float.fromhex(p['binary64']))for p in raw if p['parameter']==name]
    xx=from_hex('X')
    need(len(xx)==8 and len(from_hex('Target'))==len(from_hex('Tip'))==1,'Prescribed inputs')
    need(max(abs(a-Q(b))for a,b in zip(xx,('0','1.3667','6.8333','30.75','47.15','55.35','57.4','61.5')))<Q(1,10**12),'Guide stations')
    beta=from_hex('Target')[0]
    tip=from_hex('Tip')[0]
    ratio,degree,it={'pilot':(Q(1,5),24,8),'main':(Q(1,5),32,14),'refined':(Q(1,8),46,16)}[mode]
    b=Beam(st,mu,xx,ratio,degree).coefficients(it)
    print(mode,len(b.dx),'cells, order',degree,'iterations',it,flush=True)
    print('Angular frequency bound',number(b.omega.l),number(b.omega.h),flush=True)
    print('Mass',float(b.mass.l/S),'kg. Rayleigh residual bound',b.log[-1]['residual_s2'])
    return b,beta,tip,chord


def coefficient_boxes(beam,beta,tip,chord):
    grid=sorted(set(beam.x)|set(chord))
    z={'Tip':[ir.fixed(tip)],'Target':[ir.fixed(beta)],
       'Scale':list(map(ir.fixed,[50,64,3000000,64000000,1])),
       'X':list(map(ir.fixed,beam.x)), 'Cut':list(map(ir.fixed,grid)),
       'Chord':[ir.fixed(at(chord,x))for x in grid]}
    for name in ('B','R','J'):z[name]=[q.convert()for q in getattr(beam,name)]
    for j,row in enumerate(beam.A):z['K'+str(j)]=[q.convert()for q in row]
    return z

def report_coefficients(b,fam):
    raw=[];diffs=[]
    for key,values in [('B',b.B),('R',b.R),('J',b.J),('K',list(itertools.chain.from_iterable(b.A)))]:
        for j,a in enumerate(values):
            raw.append(dict(parameter=key,row=(j//14 if key=='K'else 0),col=j%14,
                             **a.fields('value')))
    for scheme in ['integral','discrete']:
        for folder,n_el in [('inclusion_pilot',384),('inclusion',576)]:
            old=read(fam/folder/('coefficients_'+scheme+'.csv'))
            old={(p['parameter'],int(p['row']),int(p['col'])):Q(float.fromhex(p['binary64']))for p in old}
            for p in raw:
                name=p['parameter']
                x=old[name,p['row'],p['col']]
                a=Q(p['value_low'])-x;c=Q(p['value_high'])-x
                need(a<=c,'Endpoint difference')
                diffs.append(dict(metric=scheme,n_el=n_el,parameter=name,row=p['row'],col=p['col'],
                     signed_low=number(I(a).l),signed_high=number(I(c).h),
                     abs_low=number(I(max(0,a,-c)).l),abs_high=number(I(max(-a,c)).h)))
    return raw,diffs

def box_image(z,x,center,pre,a):

    value=[q.v for q in ir.calc(z,center,a)[0]]
    full,moment=ir.calc(z,x,a)
    grad=list(zip(*(q.d for q in full)))
    correction=[t-c for t,c in zip(x,center)]
    mapped=[];lip=0
    for i,row in enumerate(pre):
        linear=[(ir.one if i==j else ir.zero)-ir.dot(row,g)for j,g in enumerate(grad)]
        lip=max(lip,sum(e.bound()for e in linear))
        mapped.append(center[i]-ir.dot(row,value)+ir.dot(linear,correction))
    return mapped,lip,moment

def boxes(z,fam,pilot):
    data=[r for r in read(fam/'inclusion/inclusion.csv')if r['metric']=='integral']
    need(len(data)==128,'Family boxes')
    branch=[];probes=[];last=None
    N=ir.N
    radius=N//1250
    for k,file in enumerate(data):
        if pilot and k not in [0,127]:continue
        need(k==int(file['index']) and int(file['divisions'])==128,'Input order')
        lo=Q(6*k,5*128);hi=Q(6*(k+1),5*128)
        a=ir.R(ir.fixed(lo).lo,ir.fixed(hi).hi)
        ctr=[ir.fixed(float(file['center_'+str(j)]))for j in range(5)]
        mat=[[ir.fixed(float(file[f'B{i}{j}']))for j in range(5)]for i in range(5)]
        box=[q+ir.R(-radius,radius) for q in ctr]
        need(box[2].lo>0,'Orientation')
        ans,lip,interval=box_image(z,box,ctr,mat,a)
        ratio=ceil(N*max((q-c).bound()for q,c in zip(ans,ctr)),radius)
        join=radius if (last is None or pilot) else min(min(q.lo-r.lo,r.hi-q.hi)for q,r in zip(last,box))
        need(lip<N and ratio<N and join>0,('Inclusion',k,lip,ratio,join))
        need(interval.lo>0,('Inertial cross term',k))
        last=ans
        branch.append(dict(index=k,lower_m=str(float(lo)),upper_m=str(float(hi)),
              contraction=ir.scaled(lip),image_ratio=ir.scaled(ratio),join_mixed=ir.scaled(join)if k and not pilot else '',
              moment_low=ir.scaled(interval.lo),moment_high=ir.scaled(interval.hi)))
        if (k+1)%16:continue


        ap=ir.fixed(hi)
        x=box
        for _ in range(10):
            mid=[ir.R((q.lo+q.hi)//2,(q.lo+q.hi)//2) for q in x]
            ans,_,_=box_image(z,x,mid,mat,ap)
            x=[ir.R(max(r.lo,q.lo),min(r.hi,q.hi))for r,q in zip(x,ans)]
        point=ir.calc(z,x,ap)[1]
        folder=fam/('a%04d'%int(1000*hi))/'original'
        actual=read(folder/'geometry.csv')
        dif=[]
        need(len(actual)==16,'Paired geometry')
        for row in actual:
            node=int(row['node'])
            sign=1-2*int(row['profile'])
            ht=z['Tip'][0] if node==7 else x[0]
            if node in range(2,6):
                ht=ht+x[node-1]*(ap if sign==1 else -ap)
            dif.append(ht-ir.fixed(float(row['e_m'])))
        lb=max(max(0,q.lo,-q.hi)for q in dif);ub=max(q.bound()for q in dif)
        need(0<=lb<=ub and interval.lo<=point.lo<=point.hi<=interval.hi,'Point enclosure')
        probes.append(dict(amplitude_m=str(float(hi)),max_offset_error_low_m=ir.scaled(lb),
              max_offset_error_high_m=ir.scaled(ub),max_box_width=ir.scaled(max(q.hi-q.lo for q in x)),
              moment_low=ir.scaled(point.lo),moment_high=ir.scaled(point.hi),
              **{f'y_{j}_{k}':ir.scaled(getattr(v,k))for j,v in enumerate(x)for k in ('lo','hi')}))
    need(len(branch)==(2 if pilot else 128)and len(probes)==(1 if pilot else 8),'Coverage')
    return branch,probes

def compute(root,fam,mode):
    b,beta,tip,chord=distributed(root,fam,mode)
    z=coefficient_boxes(b,beta,tip,chord)
    raw,diffs=report_coefficients(b,fam)
    branch,pts=boxes(z,fam,mode=='pilot')
    take=lambda k:max(t[k]for t in branch)
    info=dict(mode=mode,cells=len(b.dx),order=b.degree,power_steps=len(b.log)-1,
         max_slope_ratio=number(I(b.ratio).h),inverse_remainder=number(b.rem),
         **b.mass.fields('mass_kg'),**b.trace().fields('trace_s2'),
         **b.eig.fields('lambda_s2'),**b.omega.fields('omega_rad_s'),
         max_q=take('contraction'),max_ratio=take('image_ratio'),
         min_join=min((t['join_mixed']for t in branch if t['join_mixed']),default=''),
         min_moment=min(t['moment_low']for t in branch),max_moment=take('moment_high'),
         max_offset_error_m=max(t['max_offset_error_high_m']for t in pts))
    print('Boxes',len(branch),'Image ratio',info['max_ratio'],'normalized moment',info['min_moment'],info['max_moment'])
    print('Maximum offset difference, upper endpoint in m',info['max_offset_error_m'])
    return dict(summary=[info],modes=b.log,coefficients=raw,comparison=diffs,branch=branch,points=pts)

def overlap(a,b):
    done=0
    for table in ['coefficients','points','summary']:
        need(len(a[table])==len(b[table]),'Refinement dimensions')
        for x,y in zip(a[table],b[table]):
            for k in x:
                if not k.endswith('_low'):continue
                end=k[:-3]+'high'
                if end not in x:continue
                need(max(Q(x[k]),Q(y[k]))<=min(Q(x[end]),Q(y[end])),(table,k,x,y))
                done+=1
            if table=='points':
                need(x['amplitude_m']==y['amplitude_m'],'Amplitude')
                for name in ['max_offset_error_low_m']+[f'y_{j}_lo'for j in range(5)]:
                    end=(name.replace('_low_m','_high_m') if '_low_m'in name else name[:-2]+'hi')
                    need(max(Q(x[name]),Q(y[name]))<=min(Q(x[end]),Q(y[end])),(table,name,x,y))
                    done+=1
    need(done==238+8*7+4,('Interval comparison count',done))
    print('Overlapping intervals in independent orders',done)


def csvbytes(data):
    f=io.StringIO()
    wr=csv.DictWriter(f,list(data[0]),lineterminator='\n')
    wr.writeheader();wr.writerows(data)
    return f.getvalue().encode('utf8')

def run(home,stage):
    fam=home/'family_results'
    out=home/'continuum_results'
    if stage in ['pilot','run','replay']:
        need(not home.is_relative_to(ROOT),'A separate work directory is required')
    def save(mode,data):
        d=out/mode
        d.mkdir(parents=True,exist_ok=True)
        for f,a in data.items():(d/(f+'.csv')).write_bytes(csvbytes(a))
    def fetch(mode):
        return {f:read(out/mode/(f+'.csv'))for f in
                ('summary','modes','coefficients','comparison','branch','points')}
    if stage=='unit':
        unit()
        return
    if stage=='pilot':
        save(stage,compute(ROOT,fam,stage))
        return
    if stage=='run':
        past=fetch('pilot')
        need(len(past['branch'])==2,'A pilot run is required')
        main=compute(ROOT,fam,'main')
        finer=compute(ROOT,fam,'refined')
        overlap(main,finer)
        for tag,d in [('main',main),('refined',finer)]:save(tag,d)
        return
    if stage=='replay':
        for tag in ['pilot','main','refined']:
            actual=compute(ROOT,fam,tag)
            for key,data in actual.items():
                need(csvbytes(data)==(out/tag/(key+'.csv')).read_bytes(),('Replay',tag,key))
    if stage in ('audit','replay'):
        unit()
        primary=fetch('main')
        secondary=fetch('refined')
        overlap(primary,secondary)
        for kind,result in [('pilot',fetch('pilot')),('main',primary),('refined',secondary)]:
            head=result['summary'][0]
            need(head['mode']==kind and Q(head['min_moment'])>0,'Positive coefficient')
            rows=result['branch']
            need(len(result['comparison'])==952 and len(result['coefficients'])==238,'Beam coefficients')
            need(len(rows)==(2 if kind=='pilot'else 128),'Branch coverage')
            need(len(result['points'])==(1 if kind=='pilot'else 8),'Point coverage')
            need(all(0<Q(z['contraction'])<1 and 0<Q(z['image_ratio'])<1 and
                  0<Q(z['moment_low'])<Q(z['moment_high'])for z in rows),'Branch inequalities')
            if kind!='pilot':
                need([int(z['index'])for z in rows]==list(range(128)),'Box order')
                need(min(Q(z['join_mixed'])for z in rows[1:])>0,'Adjacent slabs')
            need(result['modes'][-1]['isolated']=='1','First eigenpair')
            print(kind,len(rows),'boxes',len(result['points']),'fixed amplitudes audited')

if __name__=='__main__':
    need(__debug__,'Use Python without -O')
    parser=argparse.ArgumentParser(description='Stationary Euler Bernoulli beam without a finite element partition.')
    parser.add_argument('stage',choices=('unit','pilot','run','audit','replay'))
    parser.add_argument('--work',type=Path,default=ROOT)
    args=parser.parse_args()
    run(args.work.resolve(),args.stage)


