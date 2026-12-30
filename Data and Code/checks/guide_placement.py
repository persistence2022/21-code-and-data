import argparse,csv,itertools,json,sys,math
from pathlib import Path
from fractions import Fraction as F
from locations import SOURCE,NUMERICAL
sys.path.insert(0,str(SOURCE))
from continuum_check import (Beam,Bound,S,I,one,zero,scale,subtract,multiply,
                             total,number,need,read,ceil)

def inputs():
    q=json.loads((SOURCE/'config/study.json').read_text('utf-8'),parse_float=F)['model']
    st=read(SOURCE/'input/blade5.csv')
    b=F(st[0]['radius_m'])
    EI={F(a['radius_m'])-b:F(a['edge_Nm2']) for a in st}
    mu={F(a['radius_m'])-b:F(a['mass_kgpm'])*q['scale5'] for a in st}

    beta=(I(q['beta_in'])*I(q['beta_out'])).root()
    z=I(F(math.sqrt(float(q['beta_in'])*float(q['beta_out']))))
    beta=Bound(min(beta.l,z.l),max(beta.h,z.h))
    data=NUMERICAL/'equal_observations/design_primary'
    loc=sorted({F(float(r['x']))for r in read(data/'single.csv')})
    need(len(EI)==len(mu)==49 and len(loc)==18 and max(EI)==F('61.5'),'Beam and station data')
    return EI,mu,beta,data,loc

def primitive_residual(b,iterations):
    trial,err=b.modes(iterations)




    den=b.col(b.bend(b.tip),trial,err)
    length=I(b.x[-1])
    radius=(Bound(0,err)*length*b.area(b.mu).root()).h
    num=b.integrate_twice(multiply(b.mu,trial),True)
    m=[]
    for coeff in num:
        m.append(scale([coeff[0].expand(radius)]+coeff[1:],den.inv()))
    rho=b.area(multiply(m,b.inv))
    check=b.area(multiply(multiply(m,b.tip),b.inv))
    need(check.contains(1) and (rho*length-one).l>0,'Tip normalization')

    t,b0=b.tip,b.inv
    b1=multiply(t,b0)
    A0=b.area(b0);A1=b.area(b1);A2=b.area(multiply(t,b1))
    det=A0*A2-A1*A1
    a=(rho*A2-A1)*det.inv()
    d=(A0-rho*A1)*det.inv()
    r=[subtract(u,[a+d*col[0],d*col[1]]) for u,col in zip(m,t,strict=True)]
    field=multiply(r,b0)
    H=b.primitive(field,True)
    J=b.primitive(H,True)
    need(H[0][0].contains(0) and J[0][0].contains(0),'Affine projection at the root')
    return rho,det,den,radius,J,H

def evaluation(model,extra):
    EI,mu,beta,data,loc=inputs()
    ratio,degree,it={'trial':(F(1,5),22,8),'full':(F(1,8),40,14)}[model]
    L=max(EI)
    cells=sorted(set([F(0),L]+loc+extra))
    b=Beam(EI,mu,cells,ratio,degree)
    rho,det,den,radius,J,H=primitive_residual(b,it)


    low=-beta*(rho*I(L)-one).inv()
    gamma=Bound(low.l,beta.h)
    c2=Bound(S-ceil(gamma.mag()**2,S),S)
    need(c2.l>0 and rho.l>0 and beta.l>0,'Admissible straight range')
    itr=rho.inv()
    out=[]
    for g in sorted(set(loc+extra)):
        k=b.edges.index(g);w=J[k][0];wp=-H[k][0]
        need(w.l>0,'Kink functional at station')


        phi=[beta*itr+y*(I(L-g)-itr) for y in (low,beta)]
        bg=Bound(min(p.l for p in phi),max(p.h for p in phi))
        need(bg.l>0,'Nonnegative arm')
        score=c2.root()*(c2*w-gamma*bg*wp)
        minimum=I(100)*score*w.inv()

        def rate(arm):
            h=I(arm)
            s=beta-rho*h
            need(gamma.l<=s.l<=s.h<=gamma.h,'Tested slope')
            co2=one-s*s
            k=co2.root()*(co2*w-s*(h+s*I(L-g))*wp)
            return I(100)*k*w.inv()
        eg=rate(F(15,100));fg=rate(F(60,100))
        need(0<minimum.l<=min(eg.l,fg.l),'Positive fraction')
        sign='positive'if wp.l>0 else 'negative'if wp.h<0 else 'not separated'
        out.append(dict(level=model,role='candidate' if g in loc else 'bracket',x_m=str(float(g)),
                   x_exact=str(g),sign=sign,**w.fields('J'),**wp.fields('derivative_per_m'),
                   **bg.fields('arm_m'),**score.fields('kink'),fraction_floor_pct=number(minimum.l),
                   **eg.fields('tip015_pct'),**fg.fields('tip060_pct')))
    meta=dict(level=model,cells=len(b.dx),degree=degree,iterations=it,**b.omega.fields('omega_rad_s'),
           **rho.fields('tip_slope_per_m'),**beta.fields('target'),**gamma.fields('signed_range'),
           **det.fields('affine_determinant'),**den.fields('orientation'),
           projection_error=b.log[-1]['projection_error'],moment_numerator_error=number(radius))
    return out,meta

def shooting(level,meta,ranks):



    import numpy as np
    from scipy.integrate import solve_ivp
    from scipy.optimize import brentq
    st,mu,beta,data,loc=inputs()
    x=np.array(list(map(float,st)))
    stiff=np.array(list(map(float,st.values())))
    mass=np.array(list(map(float,mu.values())))
    L=x[-1]; sc=1.e9
    tol,order={'trial':(2e-9,24),'full':(2e-12,48)}[level]
    def ivp(om,detail=False):
        v=np.array([1.,0.,0.,1.,0.,0.,0.,0.])
        pieces=[]
        for i in reversed(range(len(x)-1)):
            x0,x1=x[i],x[i+1]
            a,h=stiff[i],stiff[i+1]-stiff[i]
            b,p=mass[i],mass[i+1]-mass[i]
            def rhs(s,z):
                u=(s-x0)/(x1-x0)
                ci=sc/(a+h*u)/L;cm=(b+p*u)*(om*om*L**3/sc)
                return (z[2]/L,z[3]/L,z[4]*ci,z[5]*ci,z[6]/L,z[7]/L,z[0]*cm,z[1]*cm)
            sol=solve_ivp(rhs,(x1,x0),v,method='DOP853',rtol=tol,atol=tol*1e-2,dense_output=detail)
            need(sol.success,'Free-end basis propagation')
            v=sol.y[:,-1]
            if detail:pieces.append(sol.sol)
        if not detail:return v[0]*v[3]-v[1]*v[2]
        a=v[:4].reshape(2,2)
        s=-np.dot(a[:,0],a[:,1])/np.dot(a[:,1],a[:,1])
        return s, np.max(abs(a[:,0]+s*a[:,1])), pieces[::-1]
    om=brentq(ivp,6.,7.8,xtol=5e-14)
    rot,err,iv=ivp(om,True)
    rho=rot/L
    nodes,w=np.polynomial.legendre.leggauss(order)
    def integral(g):
        v=np.zeros(3)
        for u,z in zip(x[:-1],x[1:],strict=True):
            if z<=g:continue
            a=max(u,g);b=(z-a)/2
            loc=(z+a)/2+b*nodes
            weights=b*w/np.interp(loc,x,stiff)
            v+=np.array([np.dot(weights,(L-loc)**j)for j in range(3)])
        return v
    A0,A1,A2=integral(0)
    a,d=np.linalg.solve([[A0,A1],[A1,A2]],[rho,1.])
    def J(g):
        idx=max(0,int(np.searchsorted(x,g))-1)
        y,dy=(iv[idx](g).reshape(4,2)@np.array([1.,rot]))[:2]
        v0,v1,v2=integral(g)
        p1,p2=a*v0+d*v1,a*v1+d*v2
        return (L-g)*(rho-p1)-1+y+p2,dy/L-rho+p1
    root=brentq(lambda g:J(g)[1],30.,56.,xtol=1.e-11)
    points=[]
    for r in ranks:
        g=float(r['x_m'])
        u,v=J(g)
        def error(y,k):
            return max(0.,float(r[k+'_low'])-y,y-float(r[k+'_high']))
        points.append(dict(level=level,x_m=g,J=u,derivative_per_m=v,
            J_distance=error(u,'J'),derivative_distance_per_m=error(v,'derivative_per_m')))
    dev1=max(v['J_distance'] for v in points)
    dev2=max(v['derivative_distance_per_m'] for v in points)
    value=dict(level=level,rtol=tol,gauss_points=order,frequency_rad_s=om,
        tip_slope_per_m=rho,clamp_residual=err,turning_station_m=root,
        distance_to_frequency_lower=abs(om-float(meta['omega_rad_s_low'])),
        distance_to_slope_lower=abs(rho-float(meta['tip_slope_per_m_low'])),
        outside_J=dev1,outside_Jprime=dev2)
    need(43.7727<root<43.7728 and err<1e-8,'Station from propagation')
    need(dev1<1e-7 and dev2<1e-8 and value['distance_to_frequency_lower']<2e-7
         and value['distance_to_slope_lower']<1e-8,value)
    series=[]
    if level=='full':
        for g in sorted(set(np.linspace(0.,L,247))|{root,*map(float,loc)}):
            u,v=J(g)
            series.append(dict(x_m=float(g),J=u,derivative_per_m=v,turn=int(g==root)))
    return value,points,series

def tabulate(signs,data):
    cases=read(data/'station_pairs.csv')
    selected=read(data/'selected.csv')
    d={F(q['x_exact']):q for q in signs if q['role']=='candidate'}
    need(len(cases)==612 and len(selected)==4,'Pair inputs')
    regs={}
    for a in cases:
        g,h=map(lambda k:F(float(a[k])),('x1','x2'))
        need(g<h,'Guide order')
        j,k=d[g]['sign'],d[h]['sign']
        cat={('positive','positive'):'before',('negative','negative'):'after',
             ('positive','negative'):'straddling'}[j,k]
        if (g,h) not in regs:regs[g,h]=[cat,[],[],[]]
        line=regs[g,h]
        line[1].append(int(a['count']))
        line[2].append(float(a['rank_straight']))
        line[3].append(float(a['tip']))
    taken={}
    for a in selected:
        g,h=F(float(a['x1'])),F(float(a['x2']))
        taken.setdefault((g,h),[]).append(float(a['tip']))
    per=[]
    for (g,h),(role,n,r,tips) in sorted(regs.items()):
        need(len(set(tips))==len(n)==4 and min(r)>0,'Offset set or rank')
        per.append(dict(left_m=float(g),right_m=float(h),pair_type=role,successful_starts=sum(n),
                 first_rank_ratio=min(r),covered_offsets=sum(v>0 for v in n),
                 selected_offsets=len(taken.get((g,h),[]))))
    by=[]
    for role in ('before','straddling','after'):
        a=[r for r in per if r['pair_type']==role]
        by.append(dict(pair_type=role,pairs=len(a),pairs_with_success=sum(r['successful_starts']>0 for r in a),
               selected_pairs=sum(r['selected_offsets']>0 for r in a),
               selected_offsets=sum(r['selected_offsets'] for r in a),
               successful_starts=sum(r['successful_starts']for r in a),
               starts=len(a)*4*31,smallest_rank_ratio=min(r['first_rank_ratio']for r in a)))
    need(len(per)==153 and sum(v['pairs_with_success']for v in by)==136,'Unique pairs')
    need(sum(v['starts']for v in by)==18972 and sum(v['successful_starts']for v in by)==1512,'Search totals')
    return per,by

def calculate():
    bracket=[F('43.7727'),F('43.7728')]
    EI,mu,beta,data,loc=inputs()
    rows=[];meta=[]
    for mode in ['trial','full']:
        a,b=evaluation(mode,bracket);rows.extend(a);meta.append(b)
        print('Stationary beam',mode,b['cells'],'interval cells',file=sys.stderr,flush=True)
        q=[r for r in a if r['role']=='candidate']
        z=[r for r in a if r['role']=='bracket']
        need(len(q)==18 and all(F(r['kink_low'])>0 for r in q),'Full signed slope range')
        need([r['sign']for r in z]==['positive','negative'],'Station bracket')
    for pa,pb in zip(rows[:20],rows[20:],strict=True):
        need(pa['x_exact']==pb['x_exact'],'Station consistency')
        for label in ['J','derivative_per_m','arm_m','kink']:
            need(max(F(x[label+'_low'])for x in (pa,pb)) <=
                 min(F(x[label+'_high'])for x in (pa,pb)),'Interval overlap')
    per,by=tabulate(a,data)
    shots=[]; samples=[]
    for u in meta:
        score,points,series=shooting(u['level'],u,[r for r in rows if r['level']==u['level']])
        shots.append(score);samples.extend(points)
    need(len(series)>247 and sum(x['turn']for x in series)==1,'Stationary derivative trace')
    need(abs(shots[0]['turning_station_m']-shots[1]['turning_station_m'])<1e-6,'Independent check')
    need(sum(v['selected_offsets']for v in by if v['pair_type']=='straddling')==4,'Examples')
    return [('station_trace',series),('guide_shooting',shots),('shooting_points',samples),('station_enclosures',rows),('beam_enclosures',meta),('placement_pairs',per),('placement_counts',by)]
if __name__=='__main__':
    r=calculate()
    if sys.argv[1:]==['--json']:print(json.dumps(r,allow_nan=False,separators=(',',':')))
    else:
        for k,a in r:
            print(k,len(a))
            if k=='station_enclosures':
                print([(x['level'],x['x_m'],float(x['derivative_per_m_low']),float(x['derivative_per_m_high']))for x in a if x['role']=='bracket'])
                print('infimum',min(float(x['kink_low'])for x in a if x['role']=='candidate'))
            elif k=='beam_enclosures':
                print(float(a[-1]['omega_rad_s_low']),float(a[-1]['tip_slope_per_m_low']),float(a[-1]['signed_range_low']))
            elif k in ['placement_counts','guide_shooting']:
                for x in a:print(x)

