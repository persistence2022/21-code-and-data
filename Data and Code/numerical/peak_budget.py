import sys,os,time
from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from scipy.optimize import minimize
from balance_static import Family,NS,ROOT,records,sr,updates,np,save,top,geometry
from balance_rotor import Rotor,design_input,periodic,shared_configuration,dump_analysis
from model import mm,locked
from preload import unit as test_length
from tangent_controls import state as state_p
from numpy.linalg import norm
TARGET=F(1001,1000)
LEVELS=(0.,.5,1.)
FULL=[(12,8,t)for t in (0,100,500)]
PILOT=(4,5,0)
def name(spec):return 'n%d_H%d_load%d'%(spec[0]*48,*spec[1:])
def mix(x,y,t):return (1-t)*x+t*y
def contact(a,b,p,q,t=TARGET):


    if not a>b>0:raise ArithmeticError('Path order')
    if p>t*a or q>t*a:return None
    return max(0.,(q/t-b)/(a-b))
def test(home,d):
    test_length()


    with localcontext()as ctx:
        ctx.prec=70
        x=D('.2').sqrt()
        val=(1+(1-x)**2)/D('1.1')-1
        lo,hi=F(0),F(1)
        for k in range(128):
            m=(lo+hi)/2
            sufficient=F(11,10)*(1+m)-F(11,5)
            good=(sufficient>=0 or sufficient**2<=F(4,5))
            if good:hi=m
            else:lo=m
        q=lambda a:D(a.numerator)/D(a.denominator)
        assert q(lo)<=val<=q(hi) and hi-lo==F(1,2**128)
        assert contact(F(2),F(1),F(22,10),F(22,10),F(11,10))==1
        assert contact(2.,1.,2.,1.,1.)==0
        assert contact(2.,1.,2.1,1.,1.)is None
        save(d,'exact',[dict(minimum=val,lower=q(lo),upper=q(hi),steps=128)])
    from operator_check import iterative
    from model import ports_at
    g=build(home,None,d,PILOT)
    u=[]
    for i in [0,1]:
        y=g.rotor.system[i][.75]
        w=6.528;imp,err,skew,its=iterative(y,w,8)
        a=ports_at(y,w,0,g.rotor.sets[i],imp,568.,115.)
        b=g.rotor.anchor(i,w,.75,0,(568.,115.),a.gain,a.gain)
        for eta in LEVELS:
            denominator=mix(133.,138.,eta)
            value=mm.Anchor(b,denominator).value([568.,115.])
            assert abs(value*denominator/a.gain-1)<1.e-12 and max(err,skew)<1.e-10
            u.append(dict(i=i,share=eta,actual=value,expected=a.gain/denominator,residual=err,symmetry=skew))
    save(d,'anchors',u)
    print('Analytical switch and six frequency conversions checked',flush=True)

def build(home,wo,dest,spec):
    n,H,micro=spec
    if micro:
        b=state_p(home,dest,wo/'balance_results',(n,H,micro,micro))
        ref=wo/'balance_results'/('n576_H8_T%d'%micro)
    else:


        if n==12:
            geom=locked(home,n)
            other=locked(home,n)
            ref=home/'anchor_results/locked/refined'
        else:
            f=Family(home,n,True)
            geom,q=f.assemble(1.2)
            other=geometry(f,q.e);ref=None
        p,fun,cal,tests=updates(home,other,0.)
        save(dest,'geometry',[r for path in geom.paths for r in path['points']])
        save(dest,'reassembled',cal);save(dest,'length_checks',tests)
        b=NS(geom=geom,match=NS(sides=[NS(K=np.eye(len(geom.s.t)))for _ in range(2)]),
             parameters=p,alternative=fun)
    shared_configuration(b.parameters)
    if ref:
        for x,y in zip(records(dest/'geometry.csv'),records(ref/'geometry.csv'),strict=True):
            for k in ('profile','x_m','e_m'):
                if abs(float(x[k])-float(y[k]))>1e-12:raise ArithmeticError((k,x[k],y[k]))
    b.geom.name=name(spec)
    z=Rotor(b,H,dest)
    return NS(rotor=z,model=b,ref=ref)

def solve_core(obj,seeds,d):
    z=obj.rotor
    baseline={} if obj.ref is None else {int(r['owner']):r for r in records(obj.ref/'optimum.csv')}
    details=[]
    for i in (0,1):
        if obj.ref and z.geom.name.split('load')[-1]!='0':


            r=baseline[i]
            z.estimates[i]=tuple(float(r[k])for k in ('lower','upper'))
            z.winners[i]=tuple(float(r[k])for k in ('k_kNm','d_kNsm'))
            v=z.scan(i,z.winners[i])
            assert abs(v[1]-z.estimates[i][1])<1.e-8 and v[0]<=v[1]
            method='matched single-path cover'
        else:
            z.bound(i,seeds[i])
            method='new single-path cover'
        a,b=z.estimates[i]
        if baseline:
            assert max(a,float(baseline[i]['lower']))<=min(b,float(baseline[i]['upper']))+1.e-9
        details.append(dict(path=i,low=a,high=b,k_kNm=z.winners[i][0],d_kNsm=z.winners[i][1],source=method))
    save(d,'denominators',details)
    assert z.estimates[0][0]>z.estimates[1][1]
    return {i:z.estimates[i]for i in [0,1]},baseline

def shared(z,orig,s,seed):


    n0=len(z.scans)
    active={i:tuple(mix(l,u,s)for l,u in zip(orig[i],orig[0]))for i in (0,1)}
    z.estimates.update(active)
    try:z.bound(2,seed)
    finally:z.estimates.update(orig)
    L,U=z.estimates[2]
    pt=z.winners[2]
    peak=[z.scan(i,pt)for i in (0,1)]
    o=dict(share=s,k_kNm=pt[0],d_kNsm=pt[1],lower=L,upper=U,
       scans=len(z.scans)-n0,area=z.target[-1][6],leaves=z.target[-1][7],depth=z.target[-1][8],
       allowed=1+float(TARGET-1),classification='excluded' if L>float(TARGET) else 'feasible' if U<=float(TARGET)else 'open')
    for i,key in enumerate(['P','Q']):
        lo,hi=active[i]
        o[key+'_low']=lo;o[key+'_high']=hi
        o[key+'_gain_low']=peak[i][0];o[key+'_gain_high']=peak[i][1]
        o[key+'_scan']=peak[i][3]
    assert abs(max(peak[i][1]/active[i][0] for i in [0,1])-U)<1.e-11
    return o

class Threshold:
    def __init__(self,z,original,d):
        self.z=z;self.orig=original;self.d=d
        (self.lp,self.up),(self.lq,self.uq)=original[0],original[1]
        self.t=float(TARGET)
        self.best=1.01;self.witness=None
        self.offers=[];self.cuts=[];self.covers=[];self.top=0.
    def include(self,pt,step,reason):
        pt=tuple(map(float,pt))
        assert 0.<=pt[0]<=2000. and 80.<=pt[1]<=210.
        y=[self.z.scan(i,pt)for i in (0,1)]
        for i in range(2):
            for a in y[i][2]:
                if a['lo']<y[i][0]*.997:continue
                self.z.anchor(i,a['omega'],a['Omega'],a['sector']-1,pt,a['lo'],a['hi'])
        s=contact(self.lp,self.lq,y[0][1],y[1][1],self.t)
        if s is not None:


            s=min(1.,float(s)+2.e-9)
            assert max(y[0][1]/self.lp,y[1][1]/mix(self.lq,self.lp,s))<=self.t+1.e-13
            if s<self.best:self.best=s;self.witness=pt
        self.offers.append(dict(step=step,source=reason,k_kNm=pt[0],d_kNsm=pt[1],
           scan_P=y[0][3],scan_Q=y[1][3],P_high=y[0][1],Q_high=y[1][1],
           reachable=int(s is not None),s_upper=s,best_so_far=min(1.,self.best)))
    def active(self,x):


        cuts=[]
        for i in (0,1):
            rank=[(float(z.gain(np.array([x]))[0]),key,z)for key,z in self.z.points.items()if key[0]==i]
            rank.sort(key=lambda a:-a[0])
            chosen=[];groups=set()
            for v,key,z in rank:
                if key[2:] in groups:continue
                groups.add(key[2:])
                chosen.append((key,z))
            for v,key,z in rank:
                if len(chosen)>=12:break
                if not any(item[0]==key for item in chosen):chosen.append((key,z))
            cuts+=chosen
        return cuts
    def propose(self,k):
        start=self.witness
        raw=self.active(start)
        scale=np.array([1000.,150.])
        m0=1.55*self.z.tol
        def cons(p):
            pt=np.array([p[:2]*scale])
            return np.array([(self.t-m0)-a.gain(pt)[0]/self.lp if key[0]==0
                else p[2]-a.gain(pt)[0]/self.lq for key,a in raw])
        initial=np.r_[np.array(start)/scale,self.t*mix(self.lq,self.lp,self.best)/self.lq]
        sol=minimize(lambda p:p[2],initial,method='SLSQP',
                bounds=[(0.,2.),(80/150,210/150),(.25,1.5)],
                constraints={'type':'ineq','fun':cons},
                options={'maxiter':95,'ftol':1.e-12})
        if not np.isfinite(sol.x).all():return
        pt=np.clip(sol.x[:2]*scale,[0.,80.],[2000.,210.])
        self.include(pt,k,'local')
    def exclude(self,s,k,offer=True):
        active=self.active(self.witness)
        cap=[self.up,mix(self.uq,self.up,s)]
        use=[mm.Anchor(a,cap[key[0]])for key,a in active]

        done,pos,stats=mm.eb.cover(use,self.t+3.e-10)
        for i,(key,a) in enumerate(active):
            self.cuts.append(dict(attempt=k,index=i,route=key[0],omega=key[1],
                  Omega=key[2],sector=key[3]+1,upper_denominator=cap[key[0]]))
        if done:
            assert stats[0]>self.t and abs(stats[1]-260000)<1e-6
            self.top=max(self.top,s)
        r=dict(attempt=k,share=s,complete=int(done),P_high=cap[0],Q_high=cap[1],
              required=self.t+3.e-10,cuts=len(use),minimum=stats[0],area=stats[1],leaves=stats[2],
              depth=stats[3],boxes=stats[4],trials=stats[5],
              k_kNm=None if done else pos[0],d_kNsm=None if done else pos[1])
        self.covers.append(r)
        if not done and offer:self.include(pos,k,'box')
        print('Threshold',k,s,done,self.top,self.best,len(active),flush=True)
        return done
    def localize(self,results,reference):
        if results[0]['classification']!='excluded'or results[-1]['classification']!='feasible':
            raise ArithmeticError(('No decision switch at this threshold',results))
        for j,row in enumerate(results):
            self.include((row['k_kNm'],row['d_kNsm']),-1,'s'+str(j))
            if row['classification']=='excluded':self.top=max(self.top,row['share'])
        self.include(reference,-1,'fit_P')
        assert self.witness is not None


        fail=1.
        for k in range(12):
            self.propose(k)
            assert self.top<self.best
            if self.best-self.top<=.005 and any(x['complete']for x in self.covers):break
            x=self.best-.0048
            if x>=fail or x<=self.top:x=(self.top+min(fail,self.best))*.5
            done=self.exclude(x,k)
            if not done:fail=min(fail,x)
            if self.best-self.top<=.005:break


        high=self.best
        while len(self.covers)<12 and high-self.top>.00024:
            mid=(self.top+high)/2
            step=len(self.covers)
            if not self.exclude(mid,step,offer=False):high=mid
        if not 0<=self.top<self.best<=1:raise ArithmeticError((self.top,self.best))
        save(self.d,'candidates',self.offers)
        save(self.d,'supports',self.cuts)
        save(self.d,'exclusions',self.covers)
        return self.top,self.best,self.witness

def evaluate(home,w,d,spec):
    start=time.perf_counter()
    obj=build(home,w,d,spec)
    z=obj.rotor
    seeds,_,_=design_input(home,12)
    save(d,'starts',[dict(owner=i,k_kNm=v[0],d_kNsm=v[1])for i,v in seeds.items()])
    ref,historic=solve_core(obj,seeds,d)
    print('The same single-path denominators apply throughout',ref,flush=True)
    values=[]
    for s in LEVELS:
        r=shared(z,ref,s,seeds[2])
        if not s and historic:
            a,b=[float(historic[2][k])for k in ('lower','upper')]
            assert max(a,r['lower'])<=min(b,r['upper'])+1.e-9
        if values:assert r['lower']<=values[-1]['upper']+1.e-9
        values.append(r)
    save(d,'weights',values)
    cut=Threshold(z,ref,d)
    L,U,pt=cut.localize(values,z.winners[0])
    for j,v in enumerate(values):
        for i in [0,1]:z.register(20+j,2,i,(v['k_kNm'],v['d_kNsm']))
    for i in (0,1):
        z.register(23,2,i,pt)
        z.register(24,0,i,z.winners[0])
    dump_analysis(z,d)
    rho,err=periodic(z,d,1,1,obj.model.alternative)
    save(d,'nodal',[dict(role=i,Omega=om,**obj.model.alternative(i,om).stats)
           for i in (0,1) for om in mm.speeds])
    out=dict(n_el=48*spec[0],H=spec[1],micro=spec[2],share_low=L,share_high=U,
          width=U-L,k_kNm=pt[0],d_kNsm=pt[1],attempts=len(cut.covers),met_width=int(U-L<=.005),
          rho_max=rho,max_error=err,scans=len(z.scans))
    for key,r in zip(['individual','half','absolute'],values):
        out[key+'_low_pct']=100*(r['lower']-1.)
        out[key+'_high_pct']=100*(r['upper']-1.)
    save(d,'switch',[out])
    print('Complete',spec,out,time.perf_counter()-start,flush=True)

