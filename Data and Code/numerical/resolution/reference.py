from model import *
from scipy.optimize import linprog,brentq
from scipy.special import roots_legendre
from itertools import product

def predicted(x,y,eps,delta):

    eta=min(eps,delta)
    return max(0.,(max(x,y)-min(x,y)*(1.+eta)/(1.-eta))/(1.+eps))

def linear_program(x,y,eps,delta):



    L=1./(1.+eps);U=1./(1.-eps)
    inequalities=[[x,-y,0,-1],[-x,y,0,-1],[1.-delta,0,-1,0],
            [-1.-delta,0,1,0],[0,1.-delta,-1,0],[0,-1.-delta,1,0]]
    r=linprog([0.,0.,0.,1.],A_ub=inequalities,b_ub=np.zeros(6),
              bounds=[(L,U),(L,U),(0.,None),(0.,None)],method='highs')
    if not r.success:raise ValueError(r.message)
    return r.fun,r.x

class Green:



    def __init__(self,pair,n=32):
        x=self.x=pair.x
        self.pair=pair
        self.nodes=a=np.unique(np.r_[pair.s.st,x])
        self.EI=np.interp(a,pair.s.st,pair.s.EI)
        e=np.array([p['arm']for p in pair.paths])
        self.e=e
        self.cos=1./np.hypot(1.,np.diff(e,axis=1)/np.diff(x))
        ii=np.searchsorted(x,.5*(a[1:]+a[:-1]))-1
        m=np.array([np.interp(a,x,row)for row in e])
        self.left=m[:,:-1]*self.cos[:,ii]
        self.right=m[:,1:]*self.cos[:,ii]
        self.v,self.weights=roots_legendre(n)
        self.v=.5*(1+self.v);self.weights*=.5
        self.total=np.zeros((len(a),2,2))
        for i,b in enumerate(a[1:]):self.total[i+1]=self.total[i]+self.part(i,b)

    def part(self,i,z):
        a,b=self.nodes[i:i+2]
        v=self.v*(z-a)/(b-a)
        moment=(1.-v)*self.left[:,i,None]+v*self.right[:,i,None]
        f=(z-a)*self.weights*1.e9/((1.-v)*self.EI[i]+v*self.EI[i+1])
        t=(z-a)*self.v+a
        return np.column_stack([moment@f,moment@(f*t)])

    @functools.lru_cache(maxsize=2048)
    def at(self,z):
        i=min(len(self.nodes)-2,max(0,np.searchsorted(self.nodes,z)-1))
        f=self.total[i]+self.part(i,z)
        return z*f[:,0]-f[:,1],f[:,0]

    def maximum(self,i,eps,delta):
        eta=min(eps,delta);b=(1.+eta)/(1.-eta)
        w=np.array([1.,-b]) if i==0 else np.array([-b,1.])
        def diff(z):return w@self.at(z)[1]

        points=list(self.x)
        for j,(x0,x1)in enumerate(zip(self.x[:-1],self.x[1:])):
            a,c=(w*self.cos[:,j])@self.e[:,j:j+2]
            if a*c<0:points.append(x0+(x1-x0)*a/(a-c))
        points=sorted(set(points))
        candidates=list(points)
        for a,c in zip(points[:-1],points[1:]):
            if diff(a)*diff(c)<0:candidates.append(brentq(diff,a,c,xtol=1.e-12))
        values=[w@self.at(z)[0]/(1.+eps)for z in candidates]
        j=int(np.argmax(values))
        return float(values[j]),float(candidates[j]),len(candidates)

def test():

    worst=0.
    for x,y in [(0.,0.),(0.,2.),(50.,22.),(55.,55.),(9.,10.),(200.,197.)]:
        for eps,delta in product([0.,.05,.12],[0.,.01,.05,.20]):
            for a,b in [(x,y),(y,x)]:
                actual,params0=linear_program(a,b,eps,delta)
                worst=max(worst,abs(actual-predicted(a,b,eps,delta)))
    assert worst<1.e-7
    print('Sensor LP analytic tests',worst,flush=True)

def investigate(home,dest,div,small=False):
    pair=locked(home,div)
    green=Green(pair)
    curves=[st.curve(pair.s,path)for path in pair.paths]
    grid=np.linspace(0.,pair.s.L,40001)
    ref=records(home/'anchor_results/locked'/('refined'if div==12 else 'primary')/'station.csv')
    eps=.05
    cases=[0.,.05]if small else [0.,.005,.01,.02,.05,.10]
    output=[];evidence=[]
    for mode,delta in [('same',a)for a in cases]+[('absent',1.),('separate',0.)]:
        used=delta if mode=='same'else 1.
        eta=min(used,eps)
        opts=[green.maximum(i,eps,used)for i in (0,1)]
        i=int(np.argmax([a[0]for a in opts]))
        gap,z,count=opts[i]
        result=st.solve([curves],eta,grid)
        fe_gap=result['min_gap_nmN']*(1.+eta)/(1.+eps)
        a,b=green.at(z)[0]
        exact=[st.curve_exact(pair.s,path,z)for path in pair.paths]
        check=max(abs(np.array(exact)-[a,b]))
        gap_lp,v=linear_program(a,b,eps,used)
        assert check<1.e-7 and abs(gap-gap_lp)<1.e-7
        assert abs(fe_gap-gap)<1.e-3
        if eta==eps:assert abs(fe_gap-float(ref[1]['min_gap_nmN']))<1.e-8
        errors=[]
        for sample in np.unique(np.r_[np.linspace(0.,pair.s.L,51),pair.x,z]):
            x1,x2=green.at(sample)[0]
            bound=predicted(x1,x2,eps,used)
            value,a0=linear_program(x1,x2,eps,used)
            errors.append(abs(value-bound))
            evidence.append(dict(mode=mode,relative_reference=delta,x_m=sample,p_nm_N=x1,q_nm_N=x2,
                gap_lp_nm_N=value,gap_formula_nm_N=bound,s_P=a0[0],s_Q=a0[1],reference_scale=a0[2]))
        assert max(errors)<1.e-6
        old=float(ref[1]['position_m'])
        old_threshold=.5*predicted(*green.at(old)[0],eps,used)
        output.append(dict(mode=mode,relative_force=eps,relative_reference=delta if mode!='absent'else '',
              eta=eta,position_m=z,x_over_L=z/pair.s.L,larger='PQ'[i],p_nm_N=a,q_nm_N=b,strict_half_nm_N=gap/2.,
              p_position_m=opts[0][1],p_half_nm_N=opts[0][0]/2.,q_position_m=opts[1][1],q_half_nm_N=opts[1][0]/2.,
              at_old_position_nm_N=old_threshold,reference_fe_position_m=result['position_m'],fe_half_nm_N=fe_gap/2.,
              abs_change_nm_N=.5*abs(fe_gap-gap),lp_gap_error_nm_N=max(errors),integral_check_nm_N=check,
              candidates_P=opts[0][2],candidates_Q=opts[1][2]))
    save(dest,'reference',output);save(dest,'lp',evidence)
    def balance(delta):
        return green.maximum(0,eps,delta)[0]-green.maximum(1,eps,delta)[0]
    if balance(0.)*balance(eps)<0.:
        root=brentq(balance,0.,eps,xtol=1.e-13)
        u,v=[green.maximum(i,eps,root)for i in (0,1)]
        assert abs(u[0]-v[0])<1.e-8



        amax=green.maximum(0,eps,eps)
        bmin=green.maximum(1,eps,0.)
        qmin=green.at(amax[1])[0][1]
        pmax=green.at(bmin[1])[0][0]
        assert qmin>pmax and amax[0]>0. and balance(0.)>0.>balance(eps)
        switch=dict(q_lower_nm_N=qmin,p_upper_nm_N=pmax,
                    slope_separation_nm_N=(qmin-pmax)/(1.+eps),balance_zero=balance(0.),balance_end=balance(eps),delta=root,relative_force=eps,position_P_m=u[1],position_Q_m=v[1],
             threshold_nm_N=.5*u[0],balance_left=balance(root-1e-6),balance_right=balance(root+1e-6))
        save(dest,'switch',[switch]);print(switch)
    if not small:
        path=[]
        for d in np.unique(np.r_[np.linspace(0.,.06,241),cases,root] if 'root'in locals()else np.linspace(0.,.06,241)):
            u,v=[green.maximum(i,eps,d)for i in (0,1)]
            path.append(dict(delta=d,p_half_nm_N=u[0]/2.,q_half_nm_N=v[0]/2.,p_position_m=u[1],q_position_m=v[1],
                          best_nm_N=max(u[0],v[0])/2.,position_m=(u if u[0]>=v[0]else v)[1]))
        save(dest,'tradeoff',path)
        profile=[]
        for z in np.unique(np.r_[np.linspace(0.,pair.s.L,701),pair.x,[r['position_m']for r in output]]):
            a,b=green.at(z)[0]
            profile.append(dict(x_m=z,p_nm_N=a,q_nm_N=b,half0_nm_N=predicted(a,b,eps,0.)/2.,
                      half1_nm_N=predicted(a,b,eps,.01)/2.,half5_nm_N=predicted(a,b,eps,.05)/2.))
        save(dest,'profiles',profile)
    for r in output:print(div,r['mode'],r['relative_reference'],r['position_m'],r['strict_half_nm_N'],flush=True)

def run(home,dest,small=False):
    test()
    for div in ([8]if small else [8,12]):investigate(home,dest/str(div),div,small)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv)

