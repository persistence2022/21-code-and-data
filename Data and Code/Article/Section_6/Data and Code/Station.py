from Records import *
from functools import lru_cache
from scipy.optimize import brentq
import numpy as np

def moments(t):

    if abs(t)<.12:
        return tuple(math.fsum((-t)**q/(j+q+1) for q in range(24)) for j in range(3))
    a=math.log1p(t)/t
    b=(1.-a)/t
    return a,b,(.5-b)/t

class Span:
    def __init__(self):
        blade=read(DATA/'Blade_properties.csv')
        offsets=read(DATA/'Offsets.csv')
        root=float(blade[0]['radius_m'])
        st=np.array([float(r['radius_m'])-root for r in blade])
        ei=np.array([float(r['edge_Nm2']) for r in blade])
        loc=np.array([float(r['x_m'])for r in offsets if r['profile']=='0'])
        self.cable=loc
        self.grid=np.union1d(st,loc)
        near(self.grid[-1],61.5)
        self.ei=np.interp(self.grid,st,ei)
        self.b=np.zeros((2,len(self.grid)-1,2))
        mid=.5*(self.grid[:-1]+self.grid[1:])
        for j in range(2):
            nodes=subset(offsets,profile=j)
            require(len(nodes)==len(loc),'Cable count')
            e=np.array([float(t['e_m']) for t in nodes])
            slopes=np.diff(e)/np.diff(loc)
            sc=1/np.hypot(1,slopes)
            for t,r in enumerate(nodes[:-1]):
                near(e[t]*sc[t],r['arm_right_m'],3.e-13)
                near(e[t+1]*sc[t],nodes[t+1]['arm_left_m'],3.e-13)
            for q,x in enumerate(mid):
                s=np.searchsorted(loc,x)-1
                self.b[j,q,:]=np.interp(self.grid[q:q+2],loc,e)*sc[s]
        require(np.min(self.b)>0,'Formula requires nonnegative signals')
        self.start=np.zeros((len(self.grid),2,2))
        for j,x in enumerate(self.grid[1:]):self.start[j+1]=self.partial(j,x)
    def partial(self,j,x):
        h=x-self.grid[j]
        frac=h/(self.grid[j+1]-self.grid[j])
        t=frac*(self.ei[j+1]/self.ei[j]-1)
        a,b,c=moments(t)
        l=self.b[:,j,0]
        m=frac*(self.b[:,j,1]-l)
        scale=1.e9*h/self.ei[j]
        u,du=self.start[j]
        return np.array([u+h*du+h*scale*(l*(a-b)+m*(b-c)),du+scale*(l*a+m*b)])
    @lru_cache(maxsize=8192)
    def value(self,x):
        idx=max(0,min(len(self.grid)-2,np.searchsorted(self.grid,x)-1))
        return self.partial(idx,x)
    def branch(self,i,delta,eps=.05):
        h=min(eps,delta)
        coeff=[1.,1.]
        coeff[1-i]=-(1+h)/(1-h)
        w=np.array(coeff)
        points=set(self.grid)

        slopes=w[0]*self.b[0]+w[1]*self.b[1]
        for j,(a,b) in enumerate(slopes):
            if a*b<0:
                points.add(self.grid[j]-(self.grid[j+1]-self.grid[j])*a/(b-a))
        z=sorted(points)
        def grad(x):return w@self.value(x)[1]
        for a,b in zip(z[:-1],z[1:]):
            if grad(a)*grad(b)<0:points.add(brentq(grad,a,b,xtol=1.e-13))
        return max((float(w@self.value(x)[0])/(2*(1+eps)),float(x)) for x in sorted(points))
    def best(self,delta):
        return max(self.branch(i,delta)for i in (0,1))

def level(pair,delta,eps=.05):
    eta=min(eps,delta)
    return max(0.,max(pair)-(1.+eta)/(1.-eta)*min(pair))/(2*(1+eps))

def calculate():
    fn=Span()
    near(fn.value(0.)[0][0],0)
    near(fn.value(0.)[1][1],0)
    for t in [0.,-.12,1.e-8,.7,-.99]:
        from scipy.integrate import quad
        for j,val in enumerate(moments(t)):
            near(val,quad(lambda u:u**j/(1+t*u),0.,1.,epsabs=1.e-14,epsrel=2.e-14)[0],5.e-14)
    profile=data(13,'profiles')
    err=0.
    for r in profile:
        v=fn.value(float(r['x_m']))[0]
        err=max(err,max(abs(v[i]-float(r[k]))for i,k in enumerate(('p_nm_N','q_nm_N'))))
        for d in (0,1,5):near(level(v,d/100.),r['half%d_nm_N'%d],1.e-10)
    require(err<1.e-10,'Station profiles')
    sw,=data(13,'switch')
    root=brentq(lambda x:fn.branch(0,x)[0]-fn.branch(1,x)[0],0,.05,xtol=2.e-16)
    near(root,sw['delta'],2.e-13)
    for j,s in enumerate('PQ'):
        value,x=fn.branch(j,root)
        near(value,sw['threshold_nm_N'])
        near(x,sw['position_'+s+'_m'])
    term1=fn.value(fn.branch(0,.05)[1])[0][1]
    term2=fn.value(fn.branch(1,.0)[1])[0][0]
    near((term1-term2)/1.05,sw['slope_separation_nm_N'])
    require(term1>term2,'Branch separation')
    gap=[]
    for r in read(DATA/'Sensor_tests.csv'):
        delta=float(r['relative_reference'] or 1) if r['mode']=='same' else 1.
        gap.append(abs(float(r['gap_lp_nm_N'])-float(r['gap_formula_nm_N'])))
        near(float(r['gap_lp_nm_N']),2*level(fn.value(float(r['x_m']))[0],delta),1.e-10)
    require(len(gap)==448 and max(gap)<5.e-14,'Linear programs')
    xfix=float(one(data(13,'reference'),mode='absent')['reference_fe_position_m'])
    xout=fn.best(0.)[1]
    records=[]
    for r,m in zip(data(13,'reference'),read(TAB/'Table_5.csv'),strict=True):
        d=float(r['relative_reference'] or 1.) if r['mode']=='same' else 1.
        (best,x),who=max((fn.branch(j,d),'PQ'[j]) for j in range(2))
        fixed=level(fn.value(xfix)[0],d)
        near(best,r['strict_half_nm_N'])
        near(x,r['position_m'],1.e-8)
        near(fixed,r['at_old_position_nm_N'],1.e-10)
        require(r['larger']==who and [m[k]for k in ('Station (m)','Larger','Best (nm/N)','Fixed (nm/N)')]==
                [f'{x:.4f}',who,f'{best:.5f}',f'{fixed:.5f}'],'Rounded entries in Table 5')
        records.append(dict(load=r['mode'],reference_bound=r['relative_reference'],station_m=x,larger=who,
                            threshold_nm_N=best,old_station_m=xfix,old_threshold_nm_N=fixed,
                            change_nm_N=best-fixed,finite_element_abs_change_nm_N=r['abs_change_nm_N']))
    emit('Sensor_thresholds',records)
    trial=[]
    for r in data(13,'tradeoff'):
        d=float(r['delta'])
        for i,q in enumerate('pq'):
            b,x=fn.branch(i,d)
            near(b,r[q+'_half_nm_N'])
            near(x,r[q+'_position_m'],1.e-8)
        trial.append(dict(delta=d,optimal_nm_N=r['best_nm_N'],at_original_nm_N=level(fn.value(xfix)[0],d),
                         at_outer_nm_N=level(fn.value(xout)[0],d)))
    emit('Placement',trial)

    b=12.
    dcrit=brentq(lambda d:fn.best(d)[0]-b,0.,root,xtol=1.e-15)
    _,x=fn.best(dcrit)
    p,q=fn.value(x)[0]
    lam=(p-2.1*b)/q
    near(dcrit,(lam-1.)/(lam+1.),1.e-13)
    require(fn.best(dcrit-1.e-8)[0]>b>fn.best(dcrit+1.e-8)[0],'Contact must be strict')
    require(level(fn.value(xfix)[0],0.)<b,'Retained station')
    emit('Reference_precision',[dict(displacement_nm_N=b,reference_contact_pct=dcrit*100,station_m=x,
          branch_switch_pct=100*root,branch_jump_m=fn.branch(0,root)[1]-fn.branch(1,root)[1],
          original_station_limit_nm_N=level(fn.value(xfix)[0],0.),integral_delta_nm_N=err,lp_gap_delta_nm_N=max(gap))])
    print('Contact in percent, position in m, switch in percent, maximum profile error',dcrit*100,x,root*100,err)
if __name__=='__main__':calculate()
