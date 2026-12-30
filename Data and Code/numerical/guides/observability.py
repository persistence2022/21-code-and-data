from __future__ import annotations
from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
import math as m,sys,csv,hashlib
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from mechanics import invert,mm,protocol as cfg,actions
from solve_pair import readouts

def read(file):
    with file.open(encoding='utf8',newline='') as stream:return list(csv.DictReader(stream))

class Straight:
    def __init__(self,T,Y,Z,L,rho):
        self.T=T;self.Y=Y;self.Z=Z;self.L=L;self.rho=rho
        self.H=L/(L*rho-1.)
        self.capacity=T+2*self.H*Y+Z*self.H**2
        assert self.H>0 and min(Y,T,Z)>0 and T*Z>Y*Y
    def observations(self,b,h):
        T,Y,Z=self.T,self.Y,self.Z
        return np.array([b,T*b*b+2*b*h*Y+Z*h*h,T*b+Y*h])
    def root(self,b,a):

        t=max(0.,a-b*b*self.T)
        return t/(self.Y*b+m.sqrt((self.Y*b)**2+self.Z*t))
    def range(self,xb,xa):


        bl,bh=xb;al,ah=xa
        if bh*max(1.,abs(1-self.H*self.rho))>=1:
            raise ValueError("The relaxed straight region extends beyond a physical inclination")
        low=max(bl,m.sqrt(al/self.capacity))
        high=min(bh,m.sqrt(ah/self.T))
        if low>high*(1+1.e-14):return None
        low=min(low,high)
        a1=max(al,self.T*low**2)
        a2=min(ah,self.capacity*high**2)
        h1=self.root(low,a1);h2=self.root(high,a2)
        lower=self.observations(low,h1)
        upper=self.observations(high,h2)
        return lower,upper,h1,h2

    def contact(self,x,mask):
        eps=np.asarray(mask,float)
        def trial(e):
            f=(1+e*eps)/(1-e*eps)
            lo=x/f;hi=x*f
            result=self.range((lo[0],hi[0]),(lo[1],hi[1]))
            if result is None:return False,None
            p,q,h,k=result


            return q[2]>=lo[2] and hi[2]>=p[2],(p,q,h,k)
        a,b=0.,.60
        assert trial(b)[0]
        for i in range(68):
            mid=(a+b)/2
            if trial(mid)[0]:b=mid
            else:a=mid
        ok,(p,q,h,k)=trial(b)
        assert ok
        if b>1.e-9:assert not trial(b-1.e-9)[0]
        assert trial(b+1.e-9)[0]

        f=(1+b*eps)/(1-b*eps)
        def violation(z):return max(np.max(z/(x*f)),np.max((x/f)/z))
        y,t=(q,k)if violation(q)<violation(p)else (p,h)
        low=np.maximum(x,y)*(1-b*eps)
        high=np.minimum(x,y)*(1+b*eps)
        assert np.all(low<=high*(1+1e-12))
        shift=y[0]-self.rho*t;f=m.sqrt(1-shift**2)
        loc=np.array([(t+self.L*shift)/f,t/f])
        assert min(loc)>=-1.e-12
        act=actions([0.,self.L],loc)
        observed=self.observations(act.F[-1,1]+self.rho*act.M[-1],act.M[-1])
        assert np.allclose(observed,y,rtol=2e-13,atol=0.)
        return b,t,y,(low+high)/2,loc

    def independent(self,x,mask):



        b,a,r=x
        if sum(mask)==1:
            if mask[0]:
                h=m.sqrt((a-r*r/self.T)/(self.Z-self.Y**2/self.T))
                b=(r-self.Y*h)/self.T
            elif mask[1]:h=(r-b*self.T)/self.Y
            else:
                intercept=(b*self.Y)**2+self.Z*(a-b*b*self.T)
                h=(m.sqrt(intercept)-b*self.Y)/self.Z
            assert 0<=h<=self.H*b
            y=self.observations(b,h)
            return max(abs(y-x)/(y+x))
        def radius(v):
            aa,ta=self.observations(1.,v)[1:]
            m0,m1,m2=m.log(b),.5*m.log(a/aa),m.log(r/ta)
            return max(abs(m0-m1)/1.5,abs(m0-m2)/2.,abs(m1-m2)/1.5)
        assert sum(mask)==3
        res=minimize_scalar(radius,bounds=(0.,self.H),method='bounded',options={'xatol':1.e-13})
        assert res.success
        return m.tanh(res.fun/2)

def calibrate(home,mode):
    source=home/'guided_routes'
    output=source/'identification'
    output.mkdir(parents=True,exist_ok=True)
    logs=home/'logs'/'guided_routes'
    logs.mkdir(parents=True,exist_ok=True)
    def inputs(f):
        hashes[str(f.relative_to(home).as_posix())]=hashlib.sha256(f.read_bytes()).hexdigest()
        return read(f)
    hashes={}
    rng=np.random.default_rng(cfg['seed'])
    def test_random(s):
        for k in range(64):
            b=float(rng.uniform(.015,.03));h=b*s.H*float(rng.uniform(.12,.85))
            v=s.observations(b,h)
            assert abs(s.root(b,v[1])-h)<1.e-13
            assert abs(s.contact(v,(1,1,1))[0])<1e-12


            xl,xh,_,_=s.range((.9*b,1.1*b),(.9*v[1],1.1*v[1]))
            for w in np.linspace(.9*b,1.1*b,15):
                for r in np.linspace(.9*v[1],1.1*v[1],11):
                    if s.T*w*w<=r<=s.capacity*w*w:
                        val=s.observations(w,s.root(w,r))[2]
                        assert xl[2]*(1-1e-12)<=val<=xh[2]*(1+1e-12)
        print('Random inverse and rectangle checks passed, 64 boxes')
    sample=Straight(1.,.4,1.5,1.,2.)
    test_random(sample)
    if mode=='tests':return
    inv=inputs(source/'inverse'/'all'/'slope.csv')
    tables=[];tracks=[]
    scenarios=[('pilot','turn')]if mode=='smoke'else [
        (sc,name)for sc in ['primary','check']for name in cfg['cases']]
    for scenario,name in scenarios:
        data=source/scenario/name
        stat=inputs(data/'static.csv')
        known=inputs(data/'readout.csv')
        for row in stat:
            tag=row['variant']
            if row['profile']!='0' or tag in ('frozen','harmonics'):continue
            model='integral' if tag=='continuous' else 'FE'
            detail=next(q for q in inv if q['MW']=='5'and q['model']==model and q['div']==row['div'])
            s=Straight(*[float(detail[v])for v in ('tt','tz','zz','span','rho')])
            fields=['beta','exact_aa','exact_ta'] if tag=='continuous' else ['beta','Caa','Cta']
            x=np.array([float(row[m])for m in fields])
            for subject,mask in [('cross',[0,0,1]),('self',[0,1,0]),('modal',[1,0,0]),('joint',[1,1,1])]:
                e,h,y,j,loc=s.contact(x,mask)
                comp=s.independent(x,mask)
                assert abs(e-comp)<1e-8,(e,comp)
                obs=max(max(abs(j/x-1)),max(abs(j/y-1)))
                assert abs(obs-e)<5.e-13
                if subject=='cross' and tag!='continuous':
                    v=next(v for v in known if v['variant']==tag)
                    assert abs(float(v['single_pct'])*.01-e)<1.e-12
                tables.append(dict(case=name,variant=tag,div=safeint(row['div']),noisy=subject,
                    relative_pct=e*100,ref_pct=comp*100,error=abs(e-comp),
                    tip_projected=h,root_offset_m=loc[0],tip_offset_m=loc[1],
                    blade_beta=x[0],blade_aa=x[1],blade_ta=x[2],
                    alternative_beta=y[0],alternative_aa=y[1],alternative_ta=y[2],
                    common_beta=j[0],common_aa=j[1],common_ta=j[2]))
                if subject=='joint' and tag=='primary':
                    for pct in sorted(set([*np.linspace(0.,4.,161),100*e])):
                        f=(1+pct/100.)/(1-pct/100.)
                        first,last,_,_=s.range((x[0]/f,x[0]*f),(x[1]/f,x[1]*f))
                        tracks.append(dict(case=name,pct=pct,low_cross=first[2],high_cross=last[2],
                             target_min=x[2]/f,target_max=x[2]*f,
                             gap_nmN=(x[2]/f-last[2])*1e9))
            print(name,tag,'possible joint contact (%)',tables[-1]['relative_pct'])
    d='pilot'if mode=='smoke'else'contact'
    mm.dump(output,d,tables)
    if tracks:mm.dump(output,'intervals',tracks)
    import json
    package={f.name:hashlib.sha256(f.read_bytes()).hexdigest()for f in output.glob('*.csv') if f.name in [d+'.csv','intervals.csv'] and (tracks or f.name!='intervals.csv')}
    report=dict(mode=mode,inputs=hashes,results=package,code=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),python=_identity(sys.version),seed=cfg['seed'])
    (logs/('measurement_'+mode+'.json')).write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
def safeint(v):return int(float(v))
if __name__=='__main__':calibrate(Path(sys.argv[1]).resolve(),sys.argv[2])

