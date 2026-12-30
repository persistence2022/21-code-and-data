import csv,itertools,json,sys,math
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from locations import NUMERICAL as SRC, SOURCE
sys.path.insert(0,str(SOURCE/'equal'))
import construction as ctr

def require(ok,problem):
    if not ok:raise ArithmeticError(str(problem))

def polynomial():

    coeff=(1,-6,6)
    def moment(n,g):
        return sum(F(p,j+n+1)*(1-g**(j+n+1)) for j,p in enumerate(coeff))
    require(moment(0,F(0))==moment(1,F(0))==0,'Affine residual')
    tests=[]
    for g,(a,c) in itertools.product([F(1,5),F(1,3),F(1,2),F(2,3),F(4,5)],
             [(F(-3,4),F(4,5)),(F(-7,24),F(24,25)),(F(0),F(1)),
              (F(7,24),F(24,25)),(F(3,4),F(4,5))]):
        require((1+a*a)*c**2==1,'Unit tangent')
        root=F(1)
        e=root+a*g
        J=g*g*(1-g)**2/2
        dJ=g*(1-g)*(1-2*g)
        zeroth=moment(0,g)
        first=moment(1,g)
        require(J==first-g*zeroth and dJ==-zeroth,'Independent primitive')
        exact=c*(first-g*zeroth)-a*c**3*(root*zeroth+a*first)
        factored=c**3*(J+a*e*dJ)
        partial=c**3*J+a*e*dJ
        require(exact==factored and (a or exact>0),'Ramp projection')
        tests.append(dict(guide=str(g),slope=str(a),cosine=str(c),integrated=str(exact),
                          factored=str(factored),difference=str(exact-factored),
                          partial_cosine_error=str(partial-exact)))
    require(len(tests)==25 and sum(t['partial_cosine_error']!='0'for t in tests)==16,'Sensitivity')
    return tests

def direct(x,e):


    d=np.diff(x)
    z=d/np.sqrt(d*d+np.diff(e)**2)
    return (np.stack((e[:-1],e[1:]),axis=1)*z[:,None]).reshape(-1)

def step(fun,e):
    return np.column_stack([np.imag(fun(e+1j*1e-22*w))/1e-22 for w in np.eye(len(e))])

def relative(A,B):
    return float(np.max(abs(A-B))/max(1e-100,float(np.max(abs(B)))))

def knots(data):



    xloc=ctr.stations();hs=ctr.cfg['tip_projection_m']
    controls=[]; pairs=[]
    for name in ('primary','refined'):
        div,H=ctr.cfg['mesh'][name]
        s=ctr.basis(5,div)
        for g in xloc:
            x=np.array([0.,g,s.L])
            P=ctr.operator(s,x);K=P.T@P
            M=np.array([s.mode,s.t])@P
            Z=np.column_stack([np.ones(4),(s.L-x)[[0,1,1,2]]])
            R=M[0]-K@Z@np.linalg.solve(Z.T@K@Z,Z.T@M[0])
            require(np.max(abs(R@Z))<2e-12,'Affine removal')
            u=np.maximum(x-g,0.)
            J=R@u[[0,1,1,2]];dJ=-R[2:].sum()
            for h in hs:
                e=ctr.line(h,s.rho,s.L,x)
                a=(e[-1]-e[0])/s.L
                c=1./math.sqrt(1+a*a)
                w,B=ctr.project(x,e)
                test=step(lambda p:direct(x,p),e)
                anal=R@(B@u)
                num=R@(test@u)
                theory=c**3*(J+a*e[1]*dJ)
                err=relative(B,test)
                eps=max(abs(num-theory),abs(anal-theory))
                jac=np.vstack((M,2.*w@K))@B
                obs=np.r_[M@w,w@K@w]
                rank=ctr.rank(jac/obs[:,None])
                require(relative(w,direct(x,e))<2e-14 and err<2e-14 and eps<2e-13,(name,g,h))
                controls.append(dict(elements=len(s.mesh)-1,guide_m=g,tip_m=h,
                  signed_slope=a,cosine=c,affine_residual=J,station_derivative_per_m=dJ,
                  from_jacobian=anal,from_complex_step=num,from_identity=theory,
                  identity_abs_error=eps,projected_relative_error=err,scaled_rank_ratio=rank,
                  partial_cosine_abs_error=abs(c**3*J+a*e[1]*dJ-num)))

        for h in hs:
            folder=data/'equal_observations'/name/str(int(round(h*100)))
            with (folder/'geometry.csv').open(encoding='utf-8-sig',newline='')as f:
                geom=list(csv.DictReader(f))
            with (folder/'calibration.csv').open(encoding='utf-8-sig',newline='')as f:
                refs={r['calibration']:r for r in csv.DictReader(f)}
            for mode,profile in itertools.product(('fe','integral'),('0','1')):
                rr=sorted((r for r in geom if r['calibration']==mode and r['profile']==profile),
                          key=lambda t:int(t['node']))
                require([int(q['node']) for q in rr]==list(range(4)),'Station list')
                x=np.array([float(q['x_m'])for q in rr])
                e=np.array([float(q['e_m'])for q in rr])
                model=ctr.Pair(s,x,integral=mode=='integral')
                obs,jac=model.raw(e)
                def eq(z):
                    arm=direct(x,z)
                    return np.r_[model.M@arm,arm@model.T@arm]
                control=step(eq,e)
                prop=[relative(p,q)for p,q in zip(jac,control)]
                target=ctr.line(h,s.rho,s.L,x)
                base=eq(target)
                rank=ctr.rank(jac/base[:,None])
                expected=float(refs[mode]['guided_rank'if profile=='0'else'straight_rank'])
                require(relative(eq(e),obs)<2e-14 and max(prop)<3e-13,'Double-turn Jacobian')
                require(abs(rank-expected)<3e-12 and rank>ctr.cfg['min_rank_ratio'],('Rank',rank,expected))
                pairs.append(dict(elements=len(s.mesh)-1,tip_m=h,measure=mode,path='guided'if profile=='0'else'straight',
                   guide_a_m=x[1],guide_b_m=x[2],modal_relative_error=prop[0],cross_relative_error=prop[1],
                   self_relative_error=prop[2],scaled_rank_ratio=rank,rank_source=expected,rank_abs_error=abs(rank-expected)))
    return controls,pairs

def run():
    tests=polynomial()
    controls,pairs=knots(SRC)
    require(len(controls)==144 and len(pairs)==32,'Coverage')
    print('Ramp and projection checks',len(tests),len(controls),len(pairs),flush=True,file=sys.stderr)
    return [('ramp_exact',tests),('ramp_station',controls),('two_guides',pairs)]

if __name__=='__main__':
    if sys.argv[1:]==['--json']:
        print(json.dumps(run(),allow_nan=False,separators=(',',':')))
        sys.exit(0)
    for name,rows in run():
        print(name,[ (k,float(min(r[k]for r in rows)),float(max(r[k]for r in rows)))for k in rows[0]
                     if (k.endswith('error') and not isinstance(rows[0][k],str)) or k=='scaled_rank_ratio'])

