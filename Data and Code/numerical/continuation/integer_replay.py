import sys,math,csv,bisect
from pathlib import Path
from fractions import Fraction
N=10**30
def ceiling(a,b):return -((-a)//b)
class R:
    __slots__=('lo','hi')
    def __init__(self,l,h):
        assert type(l)is int and type(h)is int and l<=h
        self.lo=l;self.hi=h
    def __neg__(self):return R(-self.hi,-self.lo)
    def __add__(self,o):return R(self.lo+o.lo,self.hi+o.hi)
    def __sub__(self,o):return R(self.lo-o.hi,self.hi-o.lo)
    def __mul__(self,o):
        w=(self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi)
        return R(min(w)//N,ceiling(max(w),N))
    def inv(self):
        assert self.lo>0
        return R(N*N//self.hi,ceiling(N*N,self.lo))
    def sqrt(self):
        assert self.lo>0
        return R(math.isqrt(N*self.lo),math.isqrt(N*self.hi)+1)
    def bound(self):return max(-self.lo,self.hi)
def fixed(x):
    f=Fraction(x)
    return R(f.numerator*N//f.denominator,ceiling(f.numerator*N,f.denominator))
def get(f):
    with f.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def scaled(i):

    return ('-'if i<0 else'')+str(abs(i)//N)+'.'+('%030d'%(abs(i)%N))
zero=fixed(0);one=fixed(1)
class Jet:
    __slots__=('v','d')
    def __init__(self,v,d=None):
        self.v=v;self.d=d if d is not None else [zero]*5
    def __add__(self,o):return Jet(self.v+o.v,[a+b for a,b in zip(self.d,o.d)])
    def __sub__(self,o):return Jet(self.v-o.v,[a-b for a,b in zip(self.d,o.d)])
    def __mul__(self,o):return Jet(self.v*o.v,[a*o.v+self.v*b for a,b in zip(self.d,o.d)])
    def factor(self,o):return Jet(self.v*o,[v*o for v in self.d])
    def rootinv(self):
        r=self.v.sqrt().inv()
        k=-r*r*r*fixed(.5)
        return Jet(r,[z*k for z in self.d])
def lin(v,w):
    ans=Jet(zero)
    for a,b in zip(v,w,strict=True):ans=ans+b.factor(a)
    return ans
def coeff(root,kind):
    d={}
    for e in get(root/('coefficients_'+kind+'.csv')):
        v=float.fromhex(e['binary64'])
        assert v==float(e['value'])
        k=e['parameter'];i=int(e['row'])
        if k=='K':k+=str(i)
        r=d.setdefault(k,[])
        assert len(r)==int(e['col'])
        r.append(fixed(v))
    return d
def calc(z,y,a):
    pars=[Jet(q,[one if i==j else zero for j in range(5)])for i,q in enumerate(y)]
    h=pars[0];v=[Jet(zero),Jet(zero),*pars[1:],Jet(zero),Jet(zero)]
    main=[h]*7+[Jet(z['Tip'][0])]
    base=[];change=[];tilt=[]
    for j in range(7):
        inc=((v[j+1]-v[j]).factor(a) if j<6 else main[7]-main[6])
        q=inc.factor((z['X'][j+1]-z['X'][j]).inv())
        tilt.append(q.v.bound())
        c=(q*q+Jet(one)).rootinv()
        for m in [j,j+1]:
            base.append(c*main[m]);change.append(c*v[m])
    F=[lin(z['B'],base)-Jet(z['Target'][0]),lin(z['B'],change),lin(z['R'],change),
       Jet(zero),Jet(-one)]
    for j in range(14):F[3]=F[3]+base[j]*lin(z['K'+str(j)],change)
    for u in pars[1:]:F[4]=F[4]+u*u
    eq=[g.factor(k)for g,k in zip(F,z['Scale'])]
    moment=lin(z['J'],change).v*fixed(2000000000)

    assert max(tilt)<(fixed(2)-fixed(3).sqrt()).lo
    for s in (a,-a):
        height=[v[j].v*s+main[j].v for j in range(8)]
        assert min(p.lo for p in height)>0
        for x,w in zip(z['Cut'],z['Chord']):
            xp=z['X']
            j=max(0,min(6,bisect.bisect_left([p.lo for p in xp],x.lo)-1))
            assert xp[j].lo<=x.lo and x.hi<=xp[j+1].hi
            t=(x-xp[j])*(xp[j+1]-xp[j]).inv()
            p=height[j]*(one-t)+height[j+1]*t
            assert 0<2*p.lo<=2*p.hi<w.lo
    return eq,moment
def dot(x,y):return sum((a*b for a,b in zip(x,y,strict=True)),zero)
def replay(root,dest):
    results=[];incl=get(root/'inclusion.csv');covers=[]
    for kind in ('integral','discrete'):
        z=coeff(root,kind)
        info=[q for q in incl if q['metric']==kind]
        n=len(info)
        assert n==128
        r=N//1250
        last=None
        for k,row in enumerate(info):
            assert int(row['index'])==k and int(row['divisions'])==n
            a=R(6*k*N//(5*n),ceiling(6*(k+1)*N,5*n))
            c=[fixed(float(row['center_'+str(i)]))for i in range(5)]
            assert float(row['box_radius'])>=.0008
            pre=[[fixed(float(row['B%d%d'%(i,j)]))for j in range(5)]for i in range(5)]
            x=[z0+R(-r,r)for z0 in c]
            assert x[2].lo>0
            center=[e.v for e in calc(z,c,a)[0]]
            f,interval=calc(z,x,a)
            assert interval.lo>0
            cols=list(zip(*(u.d for u in f)))
            image=[];contraction=0;shift=0
            for i,b in enumerate(pre):
                rownorm=sum(((one if i==j else zero)-dot(b,w)).bound()for j,w in enumerate(cols))
                movement=dot(b,center).bound()+ceiling(r*rownorm,N)
                contraction=max(rownorm,contraction)
                shift=max(shift,movement)
                assert rownorm<N and movement<r
                image.append(c[i]+R(-movement,movement))
            margin=r if last is None else min(min(s.lo-u.lo,u.hi-s.hi)for s,u in zip(last,x))
            assert margin>0
            last=image
            results.append(dict(metric=kind,slab=k,lipschitz_upper=scaled(contraction),
              image_ratio_upper=scaled(ceiling(shift*N,r)),overlap_lower=scaled(margin),
              moment_slope_lower=scaled(interval.lo),moment_slope_upper=scaled(interval.hi)))
    dest.mkdir(parents=True,exist_ok=True)
    with (dest/'integer_replay.csv').open('w',newline='',encoding='utf8')as f:
        wr=csv.DictWriter(f,list(results[0]),lineterminator='\n')
        wr.writeheader();wr.writerows(results)
    print('Verified',len(results),'boxes using integer bounds at scale',N)
    for key in list(results[0])[2:]:
        print(key,min(e[key] for e in results),max(e[key]for e in results))
if __name__=='__main__':
    if sys.flags.optimize:raise ValueError('Assertions must be enabled')
    replay(Path(sys.argv[1]),Path(sys.argv[2]))

