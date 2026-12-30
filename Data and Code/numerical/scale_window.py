from peak_budget import (Threshold, build, TARGET, LEVELS, PILOT, FULL, name, mm, records, save,
                         np,minimize,periodic,D,F,localcontext)

def left(p,q,s):return p/(q+s*(p-q))
def limits(p,q,L,U):

    assert p[0]>q[1]>0 and 0<=L<U<=1
    return left(p[0],q[1],U),left(p[1],q[0],L)
def pair_feasible(x,y,p,q,t,r):
    return max(x,r*y)<=t*max(p,r*q)

def unit(d):



    with localcontext()as ctx:
        ctx.prec=65
        p,q,t=D(2),D(1),D('1.1')
        xp,xq=(p*(t-1)).sqrt(),1-(q*(t-1)).sqrt()
        qmin=1+(1-xp)**2;pmin=2+xq**2
        lo,hi=t*p/qmin,pmin/(t*q)
        assert xp<xq and lo<p/q<hi
        s=(qmin/t-q)/(p-q)
        assert abs(left(p,q,s)-lo)<D('1e-60')
        assert limits((p,p),(q,q),s-D('0.0001'),s+D('0.0001'))[0]<lo
        out=[]
        for r in [lo-D('.0001'),lo+D('.0001'),p/q,hi-D('.0001'),hi+D('.0001')]:
            ans=r<=lo or r>=hi

            b=t*max(p,r*q)
            lb=1-(b/r-q).sqrt();ub=(b-p).sqrt()
            assert (max(D(0),lb)<=min(ub,D(1)))==ans
            assert pair_feasible(p,q,p,q,D(1),r)
            out.append(dict(critical_low=lo,critical_high=hi,r=r,left=lb,right=ub,ok=int(ans)))
        save(d,'scalar',out)
    tests=[]
    for t in [F(1),F(1001,1000)]:
        for p,q in [(F(1),F(1)),(F(1),F(2)),(F(2),F(1))]:
            for r in [F(1,3),F(1),p/q,F(3)]:
                assert pair_feasible(t*p,t*q,p,q,t,r)
                tests.append(dict(P=p,Q=q,T=float(t),r=float(r),equal=1))
    save(d,'equality',tests)
    print('Two rays, interval reduction, equalized and attainable cases checked',flush=True)

class Right(Threshold):


    def include(self,pt,step,reason):
        pt=tuple(map(float,pt))
        assert 0.<=pt[0]<=2000. and 80.<=pt[1]<=210.
        gain=[self.z.scan(i,pt) for i in (0,1)]
        for i in range(2):
            for a in gain[i][2]:
                if a['lo']<gain[i][0]*.997:continue
                self.z.anchor(i,a['omega'],a['Omega'],a['sector']-1,pt,a['lo'],a['hi'])
        allowed=gain[1][1]<=self.t*self.lq
        r=None
        if allowed:


            r=max(self.up/self.lq,gain[0][1]/(self.t*self.lq))+4.e-11
            if r<self.best:self.best=r;self.witness=pt
        self.offers.append(dict(step=step,source=reason,k_kNm=pt[0],d_kNsm=pt[1],
            scan_P=gain[0][3],scan_Q=gain[1][3],P_high=gain[0][1],Q_high=gain[1][1],
            allowed=int(allowed),scale_upper=r,best_so_far=self.best))
    def propose(self,k):
        raw=self.active(self.witness);units=np.array([1000.,150.])
        def cons(p):
            pt=np.array([p[:2]*units])
            return np.array([self.t-1.65*self.z.tol-a.gain(pt)[0]/self.lq if key[0]==1
                else p[2]-a.gain(pt)[0]/self.lq for key,a in raw])
        x0=np.r_[np.array(self.witness)/units,self.t*self.best]
        sol=minimize(lambda p:p[2],x0,method='SLSQP',bounds=[(0.,2.),(80./150,210./150),(.25,1.5)],
            constraints={'type':'ineq','fun':cons},options={'maxiter':95,'ftol':1.e-12})
        if np.isfinite(sol.x).all():
            self.include(np.clip(sol.x[:2]*units,[0.,80.],[2000.,210.]),k,'proposal')
    def exclude(self,r,k,offer):
        assert self.up/self.lq<r<self.best
        active=self.active(self.witness)

        cap=[r*self.uq+1.e-11,self.uq+1.e-11]
        use=[mm.Anchor(a,cap[key[0]])for key,a in active]
        done,pos,stats=mm.eb.cover(use,self.t+3.e-10)
        for i,(key,a) in enumerate(active):
            self.cuts.append(dict(attempt=k,index=i,route=key[0],omega=key[1],
                  Omega=key[2],sector=key[3]+1,upper_denominator=cap[key[0]]))
        if done:
            assert stats[0]>self.t and abs(stats[1]-260000)<1.e-6
            self.top=max(self.top,r)
        self.covers.append(dict(attempt=k,scale=r,complete=int(done),P_high=cap[0],Q_high=cap[1],
             required=self.t+3.e-10,cuts=len(use),minimum=stats[0],area=stats[1],leaves=stats[2],
             depth=stats[3],boxes=stats[4],trials=stats[5],k_kNm=None if done else pos[0],d_kNsm=None if done else pos[1]))
        if not done and offer:self.include(pos,k,'box')
        print('Upper crossing',k,r,done,self.top,self.best,len(active),flush=True)
        return done
    def locate(self,P):
        self.top=self.up/self.lq;self.best=float('inf')
        def pt(v):return tuple(float(v[k])for k in ('k_kNm','d_kNsm'))
        self.include(pt(records(P/'denominators.csv')[1]),-1,'fit_Q')
        if self.witness is None:raise ArithmeticError('No Q witness')
        self.include(pt(records(P/'weights.csv')[0]),-1,'individual')
        trial=self.best
        for k in range(8):
            self.propose(k)
            assert self.top<self.best
            if any(p['complete']for p in self.covers) and self.best-self.top<=2.e-5:break
            r=self.best-1.36e-5
            if r>=trial or r<=self.top:r=(self.top+min(trial,self.best))*.5
            if not self.exclude(r,k,True):trial=min(trial,r)
        stop=self.best
        while len(self.covers)<13 and stop-self.top>6.e-7:
            mid=(self.top+stop)/2
            if not self.exclude(mid,len(self.covers),False):stop=mid
        if not self.up/self.lq<self.top<self.best:raise ArithmeticError((self.top,self.best))
        save(self.d,'candidates',self.offers);save(self.d,'supports',self.cuts);save(self.d,'exclusions',self.covers)
        return self.top,self.best,self.witness

def evaluate(home,w,d,spec):
    from switches import dump
    tag='pilot' if spec==PILOT else name(spec)
    P=w/'peak_results'/tag
    obj=build(home,w,d,spec);z=obj.rotor
    ref=records(P/'denominators.csv')
    for i in [0,1]:
        z.estimates[i]=tuple(float(ref[i][q])for q in ('low','high'))
    for a,b in zip(records(d/'geometry.csv'),records(P/'geometry.csv'),strict=True):
        for k in ('profile','x_m','e_m'):assert float(a[k])==float(b[k])
    edge=Right(z,z.estimates.copy(),d)
    L,U,pt=edge.locate(P)
    for i in (0,1):z.register(25,2,i,pt)
    dump(d,'bands',z.bands)
    dump(d,'witnesses',z.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(d,'transfer',z.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    save(d,'iterations',z.count)
    save(d,'device',[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)for i,p in enumerate(z.sets)])
    rho,err=periodic(z,d,1,1,obj.model.alternative)
    save(d,'nodal',[dict(role=i,Omega=om,**obj.model.alternative(i,om).stats)
          for i in (0,1) for om in mm.speeds])
    out=dict(n_el=spec[0]*48,H=spec[1],micro=spec[2],scale_low=L,scale_high=U,width=U-L,
             met_width=int(U-L<=2e-5),k_kNm=pt[0],d_kNsm=pt[1],attempts=len(edge.covers),
             rho_max=rho,max_error=err,scans=len(z.scans))
    save(d,'switch',[out])
    print('Completed',out,flush=True)

