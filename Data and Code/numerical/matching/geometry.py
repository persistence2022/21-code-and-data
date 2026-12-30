from decimal import Decimal as D, localcontext
from pathlib import Path
from types import SimpleNamespace
import json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path.insert(0,str(BASE/'extension'))
import wide,routes,compatibility as co,bandcover as bc,second_rotor as sr
from ports import beta,kc

cfg=json.loads((HERE/'conditions.json').read_text('utf8'))
L=routes.L
cases=dict(zip(cfg['case_names'],cfg['case_onsets']))
speeds=wide.conf['speeds']
rv=cfg['ratio']

def product(x,a,b,k):





    with localcontext() as ct:
        ct.prec=72
        x,a,b,k=[[D(str(z))for z in arr]for arr in (x,a,b,k)]
        s=D(0)
        for i in range(len(x)-1):
            u=k[i];v=k[i+1]-u
            if not v:h=[D(1)/(j*u)for j in (1,2,3)]
            else:
                h=[(k[i+1]/u).ln()/v]
                for j in (1,2):h.append((D(1)/j-u*h[-1])/v)
            da=a[i+1]-a[i];db=b[i+1]-b[i]
            s+=(x[i+1]-x[i])*(a[i]*b[i]*h[0]+(a[i]*db+da*b[i])*h[1]+da*db*h[2])
        return float(s)

def segments(x,e):

    def load(b):
        v=np.zeros(len(b['H']));v[-1]=e[-1]
        for slope,i,j in zip(np.diff(e)/np.diff(x),x,x[1:]):
            v-=slope*(routes.interpolation(b,j)-routes.interpolation(b,i))
        return v
    return load

def interpolate(a,t):
    q=np.asarray([1-t,t])
    return q[0]*a[0]+q[1]*a[1]

def choose(selfs):
    tt,tc,cc,target=selfs
    A=tt+cc-2*tc;B=2*(tc-tt);C=tt-target
    assert A>0 and C<0 and cc>target
    t=(-2*C)/(B+np.sqrt(B*B-4*A*C))
    roots=np.roots([A,B,C]);inside=roots[(roots>=0)&(roots<=1)]
    assert len(inside)==1 and abs(inside[0]-t)<1e-13 and 0<t<1
    return t

def pair(name,div,freeze=None):




    b=sr.beam(5,div);a=bc.curvature(b,div)
    f=co.first(a['M'],np.eye(len(a['M'])))[1]
    unit=SimpleNamespace(U=(a['T']@f)[:,None])
    x=np.unique(np.r_[routes.station,routes.A[:,0]-routes.T[0,0],routes.shape(cases[name])[0]])
    L=x[-1];k=routes.EI(x)
    assert np.all(np.diff(x)>0) and x[0]==0
    x0=[];e0=[];q0=[];arms=[];checks=[]
    for path in (0.,1.,cases[name]):
        arm,u,e=routes.offset(b,unit,path)
        x0.append(u);e0.append(np.interp(x,u,e));q0.append(a['T'].T@arm);arms.append(arm)
        checks.append(abs(float(arm@unit.U[:,0]/unit.U[-2,0]/beta-1)))
    assert max(checks)<1e-10
    ids=[(0,0),(0,1),(1,1),(2,2)]
    tm=choose([q0[i]@q0[j]for i,j in ids])
    te=choose([product(x,e0[i],e0[j],k)for i,j in ids])
    tiny=te if freeze is None else freeze.te
    qmix=interpolate(q0,tm);marm=interpolate(arms,tm)
    vals=[e0[2],interpolate(e0,tm)];nodal=[arms[2],marm]
    if freeze is not None:
        assert np.all(x==freeze.x)
        vals=[v['arm']for v in freeze.paths]
        nodal=[segments(x,e)(b)for e in vals]
        tm=freeze.tm
    U=a['T'];t=U[-2];kt=product(x,L-x,L-x,k);y=[]
    for flag,(arm,e) in enumerate(zip(nodal,vals)):
        assert e.min()>=-1e-12
        g=U.T@arm
        B=a.copy();B['Q']=a['Q'].copy();B['Q'][:,1]=g
        Caa=g@g;Cta=t@g;Ctt=t@t
        Aaa=product(x,e,e,k);Ata=product(x,e,L-x,k)
        resid=abs((U.T@segments(x,e)(b)-g)).max()/np.max(abs(g))
        assert resid<1e-10
        extension=f@g/(f@t)
        eff=kc*100000./(kc+100000.)
        Tstat=Ctt-eff*Cta*Cta/(1+eff*Caa)
        qr=t-eff*g*(Cta/(1+eff*Caa))
        assert abs(t@qr/Tstat-1)<1e-12
        rec=dict(pair=name,route=flag,div=div,held=int(freeze is not None),mix_FE=tm,mix_integral=tiny,
            beta=extension,Caa=Caa,Cta=Cta,Ctt=Ctt,Caa_integral=Aaa,Cta_integral=Ata,Ctt_integral=kt,
            Caa_error=abs(Caa/Aaa-1),Cta_error=abs(Cta/Ata-1),arm_chord=max(e/routes.chord(x)),
            arm_max_m=max(e),tip_offset_m=e[-1],tip_gain_static=Tstat,tip_gain_free=Ctt,
            force_map_err=resid)
        y.append(dict(base=B,load=arm,arm=e,record=rec))
    pairq=SimpleNamespace(paths=y,b=b,x=x,tm=tm,te=tiny,name=name,div=div)
    if freeze is None:
        assert max(abs(v['record']['beta']/beta-1)for v in y)<1e-10
        assert abs(y[0]['record']['Caa']/y[1]['record']['Caa']-1)<1e-12
        eexact=interpolate(e0,te)
        assert abs(product(x,eexact,eexact,k)/product(x,e0[2],e0[2],k)-1)<1e-12
        assert np.allclose(qmix,a['T'].T@marm,rtol=0,atol=1e-15)
    return pairq

def modules():
    st=[0.,2.,3.];a=[1.,1.,1.];k=[2.,2.,2.]
    np.testing.assert_allclose(product(st,a,a,k),1.5,atol=1e-15)
    np.testing.assert_allclose(product(st,a,a,[1.,3.,4.]),np.log(4.),rtol=1e-14)
    np.testing.assert_allclose(product(st,st,st,k),4.5,rtol=1e-14)
    np.testing.assert_allclose(product(st,st,[1.,3.,4.],[1.,3.,4.]),4.5,rtol=1e-14)
    for key in cases:
        q=pair(key,2)
        print(key,'test blend',q.tm,q.te,'beta and flexibility',[(t['record']['beta'],t['record']['Caa'],t['record']['Cta'],t['record']['arm_chord'])for t in q.paths])
if __name__=='__main__':modules()

