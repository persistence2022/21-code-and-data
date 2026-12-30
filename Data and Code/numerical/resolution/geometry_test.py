from model import *
import itertools,decimal
from scipy.optimize import linprog
from decimal import Decimal as Dec

def intervals(sigma,dx,length,tol,shift):

    a=np.maximum(dx,length-tol)
    b=length+tol
    ranges=np.sqrt(np.maximum(0.,(np.array([a,b])-dx)*(np.array([a,b])+dx)))
    low=(sigma*ranges).min(axis=0);high=(sigma*ranges).max(axis=0)
    return low,high,low.sum()-shift,high.sum()-shift

def threshold(sigma,dx,length,shift):
    def score(d):
        a,b,l,u=intervals(sigma,dx,length,d,shift)
        return max(l,-u)
    if score(0.)<=1.e-9:return 0.

    upper=max(length-dx)*1.01
    assert abs(shift)<1e-12 and score(upper)<=1e-13


    lower=0.
    for count in range(70):
        middle=.5*(upper+lower)
        if score(middle)>0.:lower=middle
        else:upper=middle
    return upper

def physical(x,y):
    xx=np.unique(np.r_[x,mechanics.routes.A[:,0]-mechanics.routes.T[0,0]])
    ratio=max(np.interp(xx,x,y)/mechanics.routes.chord(xx))
    angle=max(np.abs(np.degrees(np.arctan2(np.diff(y),np.diff(x)))))
    return float(ratio),float(angle),int(y.min()>=-1e-12 and ratio<=CFG['chord_fraction']+1e-12 and angle<=CFG['max_deg']+1e-12)

def lp_free(sigma,dx,L,shift,radius):
    lo,hi,_,_=intervals(sigma,dx,L,radius,shift)
    return linprog(np.zeros(len(dx)),A_eq=np.ones((1,len(dx))),b_eq=[shift],bounds=list(zip(lo,hi)),
                   method='highs',options={'primal_feasibility_tolerance':1e-9}).success

def reachability(x,e,L,bits):


    rail=x[1:-1];dx=np.diff(rail);shift=e[-2]-e[1]
    chord_breaks=mechanics.routes.A[:,0]-mechanics.routes.T[0,0]
    probes=np.unique(np.r_[rail,chord_breaks[(chord_breaks>rail[0])&(chord_breaks<rail[-1])]])
    T=np.clip((probes[:,None]-rail[:-1])/dx,0.,1.)
    A=np.vstack([T,-T])
    b=np.r_[CFG['chord_fraction']*mechanics.routes.chord(probes)-e[1],np.full(len(probes),e[1])]
    cap=dx*np.tan(np.radians(CFG['max_deg']))
    signs=np.array(bits,float)
    def feasible(tol):
        lo,hi,_,_=intervals(signs,dx,L,tol,shift)
        lo=np.maximum(lo,-cap);hi=np.minimum(hi,cap)
        if np.any(hi<lo)or lo.sum()>shift+1e-11 or hi.sum()<shift-1e-11:return None
        result=linprog(np.zeros(5),A_ub=A,b_ub=b,A_eq=np.ones((1,5)),b_eq=[shift],
               bounds=list(zip(lo,hi)),method='highs',options={'primal_feasibility_tolerance':1e-10})
        if result.status==2:return None
        if not result.success:raise ArithmeticError(result.message)
        return result.x
    lower=0.;upper=max(L-dx)+1.e-8
    assert feasible(upper)is not None
    for i in range(36):
        mid=(lower+upper)/2.
        if feasible(mid)is None:lower=mid
        else:upper=mid


    check=upper+1.e-8
    if lower>1e-8:assert feasible(lower-1.e-8)is None
    v=feasible(check)
    y=np.r_[e[:2],e[1]+np.cumsum(v),e[-1]]
    ratio,angle,valid=physical(x,y)
    assert abs(y[-2]-e[-2])<2.e-9 and max(abs(np.hypot(v,dx)-L))<=check+1.e-9
    assert ratio<=CFG['chord_fraction']+2.e-9 and angle<=CFG['max_deg']+2e-8 and min(y)>=-2.e-9
    return upper,y,ratio,angle

def enumerate_one(home,dest,tag):
    geo=records(home/'anchor_results'/tag/'geometry.csv')
    e=np.array([[float(g['e_m'])for g in geo if g['profile']==str(i)]for i in (0,1)])
    x=np.array([float(g['x_m'])for g in geo if g['profile']=='0'])
    assert e.shape==(2,8) and np.array_equal(e[0,[0,1,6,7]],e[1,[0,1,6,7]])
    assert np.allclose(e[0,1:7]+e[1,1:7],2*e[0,1],rtol=0.,atol=1e-14)
    lengths=np.hypot(np.diff(x),np.diff(e[0]))
    L=lengths[1:-1];dx=np.diff(x)[1:-1]
    shift=e[0,6]-e[0,1]
    segment=[];cases=[];reconstructed={};feasible_examples=[]
    with decimal.localcontext()as ctx:
        ctx.prec=70


        xs=[Dec(g['x_m']) for g in geo if g['profile']=='0']
        es=[Dec(g['e_m']) for g in geo if g['profile']=='0']
        diffs=[]
        for i in range(7):
            dz=xs[i+1]-xs[i];de=es[i+1]-es[i]
            ll=(dz*dz+de*de).sqrt()
            mag=((ll-dz)*(ll+dz)).sqrt()
            assert abs(mag-abs(de))<Dec('1e-60')
            segment.append(dict(segment=i+1,start_m=xs[i],end_m=xs[i+1],length_m=ll,increment_abs_m=mag,
                                 signed_P_m=de,signed_Q_m=e[1,i+1]-e[1,i],free_sign=int(0<i<6)))
            if 0<i<6:diffs.append(mag)
        assert min(diffs)>Dec(0)
        for bits in itertools.product((-1,1),repeat=5):
            mask=''.join('p' if i==1 else 'm'for i in bits)
            signs=np.array(bits,float)
            dy=[Dec(a)*b for a,b in zip(bits,diffs)]
            yy=np.array([float(z)for z in [es[0],es[1],*[es[1]+sum(dy[:j])for j in range(1,6)],es[-1]]])
            closure=sum(dy)-(es[6]-es[1])
            closed=abs(closure)<Dec('1e-9')
            radius=threshold(signs,dx,L,shift)
            fitP=max(abs(yy-e[0]));fitQ=max(abs(yy-e[1]))


            label=('P' if fitP<1e-9 else 'Q' if fitQ<1e-9 else 'other') if closed else 'excluded'
            if closed:
                reconstructed[label]=yy
                ratio,angle,valid=physical(x,yy)
            else:ratio,angle,valid=None,None,None
            discrepancy=abs(float(closure)-(signs@np.sqrt((L-dx)*(L+dx))-shift))
            if discrepancy>=1.e-9:raise ArithmeticError(mask)
            check=max(0.,radius-1e-8)
            if not closed:
                assert not lp_free(signs,dx,L,shift,check)
            assert lp_free(signs,dx,L,shift,radius+1e-8)
            if closed:gr=0.
            else:
                gr,yg,cg,ag=reachability(x,e[0],L,bits)
                assert gr>=radius-1e-8
                for n,(a,b)in enumerate(zip(x,yg)):
                    feasible_examples.append(dict(signs=mask,station=n,x_m=a,e_m=b,length_radius_m=gr+1.e-8,
                        chord_fraction=cg,angle_deg=ag))
            cases.append(dict(geometric_radius_m=gr,signs=mask,net_m=float(closure),absolute_m=abs(float(closure)),closed=int(closed),route=label,
                  match_P_m=fitP,match_Q_m=fitQ,max_chord_fraction=ratio,max_angle_deg=angle,physical_if_closed=valid,
                  closure_radius_m=radius,check_dx_m=1e-8,precision_gap_m=discrepancy))
    save(dest,'segments',segment);save(dest,'sign_cases',cases)
    assert len(cases)==32 and sum(r['closed']for r in cases)==2 and set(reconstructed)=={'P','Q'}
    assert all(r['physical_if_closed']for r in cases if r['closed'])
    rejected=[r for r in cases if not r['closed']]
    nearest=min(r['absolute_m']for r in rejected);critical=min(r['closure_radius_m']for r in rejected)
    geo_critical=min(r['geometric_radius_m']for r in rejected)
    for ex in feasible_examples:ex['first']=int(abs(ex['length_radius_m']-1.e-8-geo_critical)<1e-8)
    save(dest,'admissible_examples',feasible_examples)

    limiting=[]
    for r in rejected:
        if abs(r['closure_radius_m']-critical)>1.e-12:continue
        signs=np.array([1 if t=='p'else -1 for t in r['signs']])
        lo,hi,l,u=intervals(signs,dx,L,critical,shift)
        increments=lo if abs(l)<abs(u)else hi
        yy=np.r_[e[0,:2],e[0,1]+np.cumsum(increments),e[0,7]]
        ratio,angle,valid=physical(x,yy)
        assert abs(yy[-2]-e[0,6])<1.e-9
        assert max(abs(np.hypot(dx,increments)-L))<=critical+1e-12
        for n,(a,b)in enumerate(zip(x,yy)):
            limiting.append(dict(signs=r['signs'],station=n,x_m=a,e_m=b,radius_m=critical,
                       chord_fraction=ratio,angle_deg=angle,geometry_pass=valid))
    save(dest,'limit_examples',limiting)

    f,g=[actions(x,y)for y in e]
    check=[]
    for i in range(8):
        check.append(dict(node=i,x_m=x[i],e_P_m=e[0,i],e_Q_m=e[1,i],fx_P=f.F[i,0],fx_Q=g.F[i,0],
              fy_P=f.F[i,1],fy_Q=g.F[i,1],moment_P_m=f.M[i],moment_Q_m=g.M[i],signed_half_gap=abs(f.F[i,1]-g.F[i,1])/2))
    assert np.max(abs(f.F[:,0]-g.F[:,0]))<1.e-13
    assert np.allclose(f.F[[0,7]],g.F[[0,7]],atol=1.e-14,rtol=0.)
    assert np.max(abs(f.F[1:6,1]+g.F[1:6,1]))<1.e-13
    best=max(check,key=lambda r:r['signed_half_gap'])
    save(dest,'reaction',check)
    return dict(calibration=tag,assignments=32,closed=2,min_exclusion_m=nearest,critical_length_m=critical,
      geometric_threshold_m=geo_critical,limiting_candidates=len(limiting)//8,limiting_pass=sum(t['geometry_pass']for t in limiting if t['station']==0),
      best_node=best['node'],best_x_m=best['x_m'],reaction_margin=best['signed_half_gap'],
      high_precision_difference_m=max(z['precision_gap_m']for z in cases))

def unit():
    x=np.array([3.,3.]);L=np.array([5.,5.])
    assert threshold(np.array([1,-1]),x,L,0.)==0.
    assert abs(threshold(np.ones(2),x,L,0.)-2.)<1.e-10
    for sig in (1,-1):
        a,b,l,u=intervals(np.array([sig,sig]),x,L,0.,0.)
        assert l==u==8*sig


def run(home,dest,small=False):
    unit()
    tags=['locked/primary'] if small else ['locked/primary','locked/refined','discrete/refined']
    result=[enumerate_one(home,dest/tag,tag)for tag in tags]
    save(dest,'closure',result)
    for x in result:print(x)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv)

