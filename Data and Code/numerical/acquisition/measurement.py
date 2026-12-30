import json,sys,itertools,math,time,csv,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar,brentq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
cfg=json.loads((HERE/'acquisition.json').read_text('utf8'))
sys.path.insert(0,str(ROOT/'guides'))
from mechanics import basis,trace,actions,values,make,mm,NS,sr,protocol as settings
from observability import Straight



powers={'reported':(1,1),'common':(0,2),'separate':(2,2)}
def reach(x,y,kind):

    qb,qa,qr=np.log(y/x)
    if kind=='reported':return max(abs(qb),abs(qa),abs(qr))
    bound=max(abs(qb),.5*abs(qa),.5*abs(qr))
    return max(bound,.5*abs(qa-qr))if kind=='common'else bound
def independent(s,x,kind):





    B,A,R=x
    def radius(v):
        _,a,r=s.observations(1.,v)
        t,u,w=math.log(B),.5*math.log(A/a),math.log(R/r)
        centers=[t,u,w]
        widths=[1.,.5,1.] if kind=='reported' else [1.,1.,2.]
        if kind=='common':
            centers.append(2*u-w);widths.append(2.)
        return max(abs(centers[i]-centers[j])/(widths[i]+widths[j])
                   for i,j in itertools.combinations(range(len(widths)),2))

    v0=np.linspace(0.,s.H,1001)
    y=np.array([radius(v)for v in v0])
    best=min(y[0],y[-1])
    for j in np.where((y[1:-1]<=y[:-2])&(y[1:-1]<=y[2:]))[0]+1:
        z=minimize_scalar(radius,bounds=(v0[j-1],v0[j+1]),method='bounded',options={'xatol':1.e-14})
        assert z.success
        best=min(best,z.fun)
    return math.tanh(best/2)
def ratio(e):return (1+e)/(1-e)
def edge(s,x,kind,e):
    m,n=powers[kind];f=ratio(e)
    b,a,r=x[0]*f,x[1]*f**m,x[2]/f**n

    assert s.T*b*b<a<s.capacity*b*b
    assert b*max(1.,abs(1.-s.H*s.rho))<1.
    h=s.root(b,a)
    yy=s.observations(b,h)
    return r-yy[2],h,yy
def witness(s,x,kind):
    tol=cfg['analytic_tolerance']
    a,b=0.,cfg['maximum_error_trial']
    m,n=powers[kind]

    assert edge(s,x,kind,a)[0]>0 and edge(s,x,kind,b)[0]<0
    rad=brentq(lambda e:edge(s,x,kind,e)[0]/x[2],a,b,xtol=1.e-15,rtol=1.e-14)
    gap,h,y=edge(s,x,kind,rad)
    f=ratio(rad)
    assert 0<h<s.H*y[0] and abs(gap)<tol*x[2]
    assert edge(s,x,kind,rad-1.e-9)[0]>0 and edge(s,x,kind,rad+1.e-9)[0]<0
    assert abs(reach(x,y,kind)-math.log(f))<tol
    ref=independent(s,x,kind)
    assert abs(rad-ref)<cfg['crosscheck_tolerance'],(rad,ref)
    slope=y[0]-s.rho*h;c=math.sqrt(1.-slope**2)
    e0=(h+s.L*slope)/c;e1=h/c

    if kind=='reported':
        ej=np.array([rad,rad,-rad]);load=np.array([0.,0.])
    else:
        ej=np.array([rad,rad,-rad]);load=np.array([rad if kind=='common'else-rad,rad])
    def registers(true,offset,force_error):
        sign=1.+offset
        return true*sign/np.r_[1.,1.+force_error]
    u=registers(x,ej,load);v=registers(y,-ej,-load)
    err=float(np.max(abs(u/v-1.)))
    assert err<tol
    if kind=='common':assert load[0]==load[1] and abs(y[1]/x[1]-1)<tol

    row=dict(critical_pct=100.*rad,check_pct=100.*ref,
             log_radius=math.log(f),discrepancy=abs(rad-ref),register_error=err,
             alt_root_m=e0,alt_tip_m=e1,alt_projected_m=h,
             guided_beta=x[0],guided_aa=x[1],guided_ta=x[2],
             alt_beta=y[0],alt_aa=y[1],alt_ta=y[2],
             reading_beta=u[0],reading_aa=u[1],reading_ta=u[2],
             guided_force_error_A=load[0],guided_force_error_R=load[1],
             alt_force_error_A=-load[0],alt_force_error_R=-load[1],
             extra_log_ratio=.5*abs(math.log((y[1]/x[1])/(y[2]/x[2]))))
    return row

def elementary():
    assert set(cfg['models'])==set(powers)
    rng=np.random.default_rng(cfg['seed'])
    s=Straight(1.,.35,1.2,1.,2.)


    n=0
    for i in range(4000):
        x=np.exp(rng.uniform(-1.,1.,3))
        y=x*np.exp(rng.uniform(-.35,.35,3))
        e=float(rng.uniform(0.,.15));f=ratio(e)
        b,a,r=y/x
        raw=1/f<=b<=f
        exact=raw and max(1/f,a/f,r/f)<=min(f,a*f,r*f)
        split=raw and 1/f**2<=a<=f**2 and 1/f**2<=r<=f**2
        assert exact==(reach(x,y,'common')<=math.log(f))
        assert split==(reach(x,y,'separate')<=math.log(f))
        assert not exact or split
        n+=int(split and not exact)
    assert n>0
    print('Common denominator interval checks',4000,'only separate possible',n)
    for i in range(12):
        b=rng.uniform(.045,.065);h=rng.uniform(.57,.69)*b
        x=s.observations(b,h)
        x[2]*=rng.uniform(1.03,1.09)
        values=[witness(s,x,m)['critical_pct'] for m in cfg['models']]
        assert values[2]<=values[1]<=values[0]
    print('Interior witness and independent log-radius checks',36)

def assemble(name,stage,kind):
    assert stage in cfg['states']and kind in powers
    div,N=settings['refine' if stage=='refined'else stage]
    s=basis(5,div)
    nominal=make(s,name)
    first=nominal.paths[0];record=first['record']
    truth=np.array([record['beta'],record['Caa'],record['Cta']])
    straight=Straight(*s.FE,s.L,s.rho)
    result=witness(straight,truth,kind)
    x=nominal.x
    off=result['alt_root_m']*(1.-x/s.L)+result['alt_tip_m']*x/s.L


    alt=trace(s,name,x,off,'frozen',1)
    sr0=alt['record']
    for col,suffix in [('beta','beta'),('Caa','aa'),('Cta','ta')]:
        assert abs(sr0[col]/result['alt_'+suffix]-1.)<cfg['analytic_tolerance']
    assert max(z['record']['max_chord_fraction']for z in (first,alt))<.5
    tag=stage+'_'+kind
    for p in (first,alt):
        p['record']['variant']=tag
        for line in p['points']:line['variant']=tag
    geom=NS(b=s.b,paths=[first,alt],x=x,name=name,div=div,s=s,variant=tag)
    contact=dict(case=name,stage=stage,kind=kind,div=div,N=N,**result)
    return geom,contact

if __name__=='__main__':elementary()

