import argparse,sys,os,json,csv,math,hashlib,io
from pathlib import Path
ROOT=Path(__file__).resolve().parent
CTL=json.loads((ROOT/'static_settings.json').read_text('utf8'))
CFG=json.loads((ROOT/'config'/'study.json').read_text('utf8'))['model']
BETA=math.sqrt(CFG['beta_in']*CFG['beta_out'])
def check(ok,value):
    if not ok:raise ValueError(str(value))
def sha(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as h:return list(csv.DictReader(h))
def write(out,name,rows):
    f=out/(name+'.csv')
    check(f.resolve().is_relative_to(out),'Bad path')
    with f.open('w',encoding='utf-8-sig',newline='')as h:
        c=csv.DictWriter(h,fieldnames=list(rows[0]),lineterminator='\n')
        c.writeheader()
        for row in rows:c.writerow({k:format(v,'.17g')if isinstance(v,(float,np.floating))else v for k,v in row.items()})
def sources(base):
    src=[ROOT/'input'/'blade5.csv',ROOT/'input'/'chord5.csv',ROOT/'config'/'study.json',
        ROOT/'fixed_anchors'/'settings.json',ROOT/'static_settings.json',ROOT/'static_integral.py']
    out=[dict(group='program',source=f.relative_to(ROOT).as_posix(),sha256=sha(f))for f in src]
    for rel in CTL['cases']:
        for s in ['geometry','static','match','station']:
            f=base/'anchor_results'/rel/(s+'.csv')
            out.append(dict(group='case',source=f.relative_to(base).as_posix(),sha256=sha(f)))
    return out

class Integral:
    def __init__(self,knots,order):
        from numpy.polynomial import chebyshev as C
        self.L=knots[-1];self.k=knots;self.h=np.diff(knots)[:,None]
        check(knots[0]==0 and min(np.diff(knots))>1.e-9,'Knots')
        z=-np.cos(np.pi*np.arange(order+1)/order)
        self.x=knots[:-1,None]+(1+z)*self.h*.5

        v=C.chebvander(z,order)
        prim=C.chebint(np.eye(order+1),lbnd=-1,axis=0)
        w=C.chebvander(z,order+1)@prim
        self.H=np.linalg.solve(v.T,w.T).T
        self.H[0,:]=0.
        self.weights=self.h*.5*self.H[-1]
        self.Hr=self.H[::-1,::-1].copy()
    def ahead(self,f):
        a=(f@self.H.T)*(self.h*.5)
        a[1:]+=np.cumsum(a[:-1,-1])[:,None]
        return a
    def back(self,f):
        a=(f@self.Hr.T)*(self.h*.5)
        a[:-1]+=np.cumsum(a[:0:-1,0])[::-1,None]
        return a
    def area(self,f):
        return np.sum(f*self.weights)
    def mode(self,m,EI):
        u=(self.x/self.L)**2
        for itr in range(1,CTL['max_iterations']+1):
            curvature=self.back(self.back(m*u))/EI
            angle=self.ahead(curvature)
            nextu=self.ahead(angle)
            q=nextu[-1,-1]
            check(q>0,'Nonpositive flexibility eigenvalue')
            nextu=nextu/q
            change=np.max(abs(nextu-u))
            u=nextu
            if change<=CTL['modal_tolerance']:break
        check(change<=CTL['modal_tolerance'],'Power iteration')
        self.u=u;self.v=angle/q;self.c=curvature/q
        self.omega=1./math.sqrt(q)
        self.it=itr
        self.change=change
        check(u.min()>=-1e-12 and np.min(np.diff(u[:,0]))>0,'First shape')
        self.EI=EI
        return self
    def at(self,v,x):
        y=np.r_[v[:,0],v[-1,-1]]
        ids=np.array([np.argmin(abs(q-self.k))for q in x])
        check(max(abs(x-self.k[ids]))<1.e-11,'Missing end')
        return y[ids]
    def readouts(self,x,e,probe):
        h=np.diff(x);a=np.diff(e);segments=np.hypot(h,a)
        i=np.searchsorted(x,self.k[:-1]+self.h[:,0]*.5,side='right')-1
        c=(h/segments)[i,None]
        offset=e[i,None]+(a/h)[i,None]*(self.x-x[i,None])
        arm=c*offset
        density=arm/self.EI
        b=self.area(arm*self.c)
        A=self.area(density*arm)
        R=self.area(density*(self.L-self.x))
        dots=self.at(self.u,x);v=self.at(self.v,x)
        axial=-e*v
        bynodes=-np.sum((h*np.diff(axial)+a*np.diff(dots))/segments)
        check(abs(b/bynodes-1)<CTL['integration_tolerance'],'Kinematic length closure')
        vals=[self.area(density*np.maximum(p-self.x,0.))*1.e9 for p in probe]
        return np.array([b,A,R]),dict(beta=b,self_nmN=A*1.e9,tip_nmN=R*1.e9,beta_from_length=bynodes,
            work_rel=abs(b/bynodes-1),station0_nmN=vals[0],station5_nmN=vals[1])
def unique(x):
    v=np.sort(x);return v[np.r_[True,np.diff(v)>1.e-10]]
def unit():
    n=24;L=2.;EI=11.;m=3.
    q=Integral(np.array([0.,.12,.60,1.20,1.46,L]),n)
    r=q.x**4
    err=max(np.max(abs(q.ahead(r)-q.x**5/5)),np.max(abs(q.back(r)-(L**5-q.x**5)/5)))
    q.mode(np.full_like(q.x,m),np.full_like(q.x,EI))
    exact=1.875104068711961**2*math.sqrt(EI/m)/L**2
    x=np.array([0.,.60,L]);a=.25
    u,_=q.readouts(x,np.array([a]*3),[.12,1.2])
    analytical=np.array([a*q.v[-1,-1],L*a*a/EI,a*L**2/(2*EI)])
    errs=[err,abs(q.omega/exact-1),max(abs(u/analytical-1.))]
    print('Uniform cantilever. Polynomial, frequency, virtual work and flexibility errors',errs)
    check(max(errs)<CTL['integration_tolerance'],'Uniform test')
def trial(base,case,n):
    path=base/'anchor_results'/case
    data=np.genfromtxt(ROOT/'input'/'blade5.csv',delimiter=',',names=True)
    st=data['radius_m']-data['radius_m'][0]
    sg=read(path/'geometry.csv');match=read(path/'match.csv')[0];orig=read(path/'static.csv')
    x=np.array([float(t['x_m'])for t in sg if t['profile']=='0'])
    e=np.array([[float(t['e_m'])for t in sg if t['profile']==str(j)]for j in (0,1)])
    stations=read(path/'station.csv')
    check([float(r['eps_pct'])for r in stations]==[0.,5.],'Station settings')
    probe=np.array([float(r['position_m'])for r in stations])
    knots=unique(np.r_[st,x,probe]); s=Integral(knots,n)
    s.mode(CFG['scale5']*np.interp(s.x,st,data['mass_kgpm']),np.interp(s.x,st,data['edge_Nm2']))
    ref=np.array([float(match['mean_m']),*[float(match[f'v{i}_m'])for i in (1,2,3,4)]])
    ampl=float(match['amplitude_m'])
    def shape(w):
        z=np.full_like(e,w[0]);z[:,-1]=e[:,-1];z[0,2:6]+=w[1:];z[1,2:6]-=w[1:]
        return z
    check(np.max(abs(shape(ref)-e))<1.e-12,'Reflection coordinates')
    def residual(w):
        a,b=[s.readouts(x,y,probe)[0]for y in shape(w)]
        return np.array([a[0]/BETA-1.,b[0]/BETA-1.,a[1]/b[1]-1.,a[2]/b[2]-1.,np.dot(w[1:],w[1:])/ampl**2-1.])
    raw=residual(ref)
    fit=opt.root(residual,ref,method='hybr',options={'xtol':1.e-11,'maxfev':100})
    new=shape(fit.x);adj=residual(fit.x)
    check(np.max(abs(adj))<CTL['fit_tolerance'],'Integration fit')
    diff=np.max(abs(new-e))
    check(diff/st[-1]<=CTL['relative_geometry_trigger'],'Review geometry and recompute periodic response')
    lengths=np.hypot(np.diff(x),np.diff(new,axis=1))
    check(np.max(abs(lengths[0]-lengths[1]))<1.e-12 and np.array_equal(new[0,[0,1,-2,-1]],new[1,[0,1,-2,-1]]),'Segments')
    criteria=json.loads((ROOT/'fixed_anchors'/'settings.json').read_text('utf8'))
    ch=np.loadtxt(ROOT/'input'/'chord5.csv',skiprows=1,delimiter=',')
    xx=unique(np.r_[x,ch[:,0]-data['radius_m'][0]])
    span=np.stack([np.interp(xx,x,y)for y in new])
    chord=np.interp(xx,ch[:,0]-data['radius_m'][0],ch[:,1])
    angle=np.max(np.rad2deg(np.arctan(abs(np.diff(new,axis=1))/np.diff(x))))
    check(np.max(span/chord)<=criteria['chord_fraction'] and np.min(new)>0 and angle<=criteria['max_deg'],'Feasibility')
    common=dict(branch=case,order=n)
    summary=dict(**common,omega_rad_s=s.omega,steps=s.it,final_change=s.change,
        frozen_beta_rel=max(abs(raw[:2])),frozen_self_rel=abs(raw[2]),frozen_tip_rel=abs(raw[3]),
        corrected_residual=np.max(abs(adj)),solver_status=int(fit.status),calls=fit.nfev,
        max_offset_change_m=diff,offset_over_span=diff/st[-1],segment_error_m=np.max(abs(lengths[0]-lengths[1])),
        max_angle_deg=angle,max_fraction=np.max(span/chord))
    readings=[];g=[];probes=[]
    for j,choices in enumerate([e,new]):
        tmp=[]
        for i,y in enumerate(choices):
            w,z=s.readouts(x,y,probe)
            tmp.append(z)
            k='frozen'if not j else'rematched'
            readings.append(dict(**common,geometry=k,profile=i,**z,rel_beta=abs(w[0]/BETA-1),
                rel_to_old_self=abs(w[1]/float(orig[i]['exact_aa'])-1),rel_to_old_tip=abs(w[2]/float(orig[i]['exact_ta'])-1)))
            for v in range(len(x)):g.append(dict(**common,geometry=k,profile=i,node=v,station_m=x[v],offset_m=y[v]))
        for v in range(2):
            eps=float(stations[v]['eps_pct'])/100.
            low,high=sorted(r[['station0_nmN','station5_nmN'][v]]for r in tmp)
            check(low>=0, 'Nonnegative readings')
            gap=(high/(1+eps)-low/(1-eps))/2.
            probes.append(dict(**common,geometry=k,force_pct=100*eps,x_m=probe[v],strict_half_nmN=gap,
                    archived_direct_half_nmN=float(stations[v]['direct_half_nmN']),
                    abs_change_nmN=abs(gap-float(stations[v]['direct_half_nmN']))))
    return summary,readings,g,probes
def compute(home,out,smoke):
    pack=[];obs=[];g=[];probes=[]
    for case in CTL['cases'][:1 if smoke else None]:
        prev=None
        for n in CTL['orders']:
            summary,reads,geo,pr=trial(home,case,n)
            vec=np.array([summary['omega_rad_s']]+[row[k]for row in reads for k in ('beta','self_nmN','tip_nmN','station0_nmN','station5_nmN')])
            r=max(abs(vec/prev-1.))if prev is not None else None
            summary['max_prior_relative']=r if r is not None else ''
            prev=vec
            pack.append(summary);obs.extend(reads);g.extend(geo);probes.extend(pr)
            print(case,n,'frequency and discrepancy',summary['omega_rad_s'],r,'refit distance and residual',summary['max_offset_change_m'],summary['corrected_residual'])
        check(r<=CTL['integration_tolerance'],'Order comparison')
    if smoke:return
    check(not out.is_relative_to(ROOT)and not ROOT.is_relative_to(out),'Use a separate folder')
    out.mkdir(exist_ok=True,parents=True)
    for filename,items in [('mode',pack),('observables',obs),('geometry',g),('probe',probes),('dependencies',sources(home))]:
        write(out,filename,items)

def audit(home,out,compare):
    for f,n in [('mode',12),('observables',48),('geometry',384),('probe',48),('dependencies',18)]:
        path=out/(f+'.csv')
        check(len(read(path))==n,f)
        if compare:check(sha(path)==sha(ROOT/'static_check'/path.name),f)
    check(read(out/'dependencies.csv')==sources(home),'Static inputs')
    for r in read(out/'mode.csv'):
        if int(r['order'])==CTL['orders'][-1]:check(float(r['max_prior_relative'])<CTL['integration_tolerance'],'Order')
        check(float(r['corrected_residual'])<CTL['fit_tolerance']and float(r['offset_over_span'])<=CTL['relative_geometry_trigger'],'Reconstruction')
    check(all(float(r['work_rel'])<CTL['integration_tolerance']for r in read(out/'observables.csv')),'Work')
    print('Static integral checks. Three geometries and four orders, five tables.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description='Check stationary readouts without the beam finite element implementation.')
    p.add_argument('--mode',choices=['tests','smoke','full','audit','compare'],default='audit')
    p.add_argument('--run',type=Path,default=ROOT)
    p.add_argument('--out',type=Path,default=ROOT/'static_check')
    a=p.parse_args()
    if a.mode in ('audit','compare'):
        audit(a.run,a.out,a.mode=='compare')
    else:
        import numpy as np
        from scipy import optimize as opt
        if a.mode=='tests':unit()
        else:compute(a.run,a.out.resolve(),a.mode=='smoke')
