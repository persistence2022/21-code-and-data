from __future__ import annotations
import argparse,csv,json,sys,hashlib,time,os,platform,math,functools
from pathlib import Path
from types import SimpleNamespace as NS
for v in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[v]='1'
from fractions import Fraction as F
from itertools import product
from decimal import Decimal
import numpy as np
import scipy
from setpoint_check import need,read,write,stamp,FORMAL,disp,COLUMNS,Q,sha
from radius_search import CORNERS,SIGNS,realized,transform,rounded
from radius_check import winner
from border_check import intersect
from mesh_check import cfg,parameters,export_reference
import mesh_check as mc
import coupling_check as cc
import radius_search as rs
from reserve_check import validate_points
GRIDS=('C','F')
NAMES={'C':'radius_results','F':'mesh_results'}
PAIRS={'coarse':'CC','fine':'FF','joint':'FC'}
GUARD=2.e-10
TARGET=1.001+GUARD
LABELS=('pilot',*FORMAL)
ROOT=Path(__file__).resolve().parent
def rownum(row,*keys):return tuple(F(str(row[key])) for key in keys)
def enclosure(pt,ppm,ref):

    result=[]
    for val,base in zip(pt,ref,strict=True):
        v,r=F(str(val)),F(str(base))
        need(v>0 and r>0 and 0<=ppm<=1000,'Actual setting domain')
        result.append(max(abs(v*(1000000+j*ppm)/r-1000000)for j in (-1,1)))
    return tuple(result)
def signed(value,ref):
    return (value/ref-Q)*10**6
def decide(lo,hi,ref):
    need(0<lo<=hi and 0<ref[0]<=ref[1],'Ordered gain and reference')
    a=signed(lo,ref[1]);b=signed(hi,ref[0])
    return a,b,'pass' if b<=0 else 'fail' if a>0 else 'open'
def limits_at(r):
    a,b=rownum(r,'lower','upper')
    need(0<a<=b,'Ordered limits')
    return a,b
def inputs(w,label,g):
    base=w/NAMES[g]/label
    if g=='C':
        r,q=read(w/'peak_results'/label/'denominators.csv')
        v,=read(w/'sharpen_results'/label/'comparison.csv')
        ref=intersect(rownum(r,'low','high'),rownum(v,'P_revised','P_high'))
        qlim=F(q['high'])
    else:
        r,=read(w/'border_results'/label/'optimum.csv')
        ref=intersect(limits_at(r),rownum(read(w/'border_results'/label/'comparison.csv')[0],'reference_low','reference_high'))
        qlim=F(read(base/'path_Q.csv')[0]['upper'])
    need(qlim<ref[0],'Q dominated')
    return base,ref,parameters(r),qlim
def specs(label,g):
    a,b,n,H,T=cfg(label)
    return (a,b,T) if g=='C'else(n,H,T)
def create(w,folder,label,g):
    import peak_budget as api
    root=folder/g;root.mkdir(exist_ok=True,parents=True)
    if g=='C':
        z=api.build(w/'run',w,root,specs(label,g))
        dev=[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*api.mm.rv)for i,p in enumerate(z.rotor.sets)]
        write(root/'device.csv',dev)
    else:z,dev=mc.build(w,label,root)
    base,old,seed,qlim=inputs(w,label,g)
    for fn in ('geometry','reassembled','device','spectrum','length_checks'):
        need(read(root/(fn+'.csv'))==read(base/(fn+'.csv')),'Matching assembly '+fn)


    from factorized import Factored
    details=[]
    for i,systems in enumerate(z.rotor.system):
        for om,y in list(systems.items()):
            a=Factored(y.b,y.om,8,y.N,dict(Q=y.full_P),
                       (y.full_mu,np.eye(len(y.full_mu)),y.full_G,y.stats))
            need(all(np.array_equal(getattr(a,k),getattr(y,k))for k in
                 ['full_P','full_G','full_mu','orders']),'Underlying model changed')
            details.append(dict(route=i,Omega=om,modes=len(y.full_mu),order=y.p,refined=a.p,
                                 port_defect=a.port_defect,gram=a.gram,tail_mass=a.high_mass))
            systems[om]=a
    write(root/'projection.csv',details)
    return NS(w=w,base=base,label=label,g=g,root=root,z=z,rot=z.rotor,dev=dev,old=old,seed=seed,qlim=qlim)
def plan_ref(m,rtol=4.e-8,stol=1.e-8):
    z=m.rot
    z.tol=stol;z.cut_tol=rtol
    z.bound(0,m.seed)
    export_reference(z,m.root)
    latest=read(m.root/'optimum.csv')[0]
    low,high=intersect(m.old,limits_at(latest))
    need(m.qlim<low,'Q cap')
    m.ref=low,high
    row=dict(grid=m.g,old_low=disp(m.old[0]),old_high=disp(m.old[1]),fresh_low=latest['lower'],fresh_high=latest['upper'],
             lower=disp(low),upper=disp(high),width_ppm=float(1.e6*float((high-low)/low)),Q_upper=disp(m.qlim),
             peak_tolerance=stol,reference_tolerance=rtol)
    write(m.root/'reference.csv',[row])
    write(m.root/'reference_bands.csv',z.bands)
    for i in range(2):z.estimates[i]=tuple(map(float,m.ref))
    print(stamp(),m.label,m.g,'reference',*map(float,m.ref),row['width_ppm'],flush=True)
def unit():
    need(enclosure(('100','200'),999,(100,200))==(999,999),'centered subbox')
    need(enclosure(('100.1','200'),0,(100,200))==(1000,0),'touch')
    need(enclosure((100.1,200),1,(100,200))[0]>1000,'translated overflow')
    need(enclosure((99.99,199.99),850,(100,200))[0]<1000,'translated interior')
    need([decide(F(1001),F(1001),ref)[2]for ref in [(1000,1001),(999,1001),(998,999)]]==['pass','open','fail'],'reference ratios')
    for which,pt in enumerate(CORNERS):
        box={k:(F(20),F(20))if k==pt else(F(14),F(15))for k in CORNERS}
        need(winner(box,F(1))==(pt,5,True,20),'Strict vertex')
        need(not winner(box,F(5,4))[2],'Strict gap test equality rejected')
    for a,b in ((1.,1.),(1.2,.8),(.95,1.2)):
        y=np.linspace(-1,1,51)
        alpha=np.tile([-1.,0.,1.],3)
        def aff(r,t):
            return (r[None,:],np.array([[0.,t]]),np.ones(1),np.ones(1))
        pair=(aff(2+a*alpha,a),aff(2-b*alpha,-b))
        vals,unmixed,w=cc.combine(*pair,'envelope')
        need(abs(vals[0]-2.)<1.e-12 and abs(w[0]-b/(a+b))<1.e-12 and unmixed[0]<2.,'Competing slopes')
    print('Unequal normalizers, nested and translated rectangles, corner gaps and joint support passed',flush=True)

def two_crests(rotor,info,theta,freq,cap):



    from scipy.optimize import least_squares
    from scipy.linalg import lu_factor,lu_solve
    import peak_budget as api
    import limits
    base=np.r_[theta,list(freq)]
    sizes=np.array([1.,.3,100.,.001,.001])
    def derivatives(pt,key,a,w):
        y,p,j=rs.channel(rotor,key,a)
        sc=transform(key,pt[2])
        k,d=pt[:2]*sc
        s=limits.System(y,p,1.,api.mm.rv,k,d,j)
        M,E,_=s.coefficient(w)
        lu=lu_factor(M)
        g=lu_solve(lu,s.R[:,s.center])
        v=s.R.T@g
        h=np.linalg.norm(v)

        adj=lu_solve(lu,s.R@(v.conj()/h),trans=1)
        ix=np.arange(y.L)*(y.m+1)+y.m
        q=-adj[ix]*g[ix]*1000./p.kc
        z=q.sum().real*sc[0]
        r=(1j*q*(s.v0+w)).sum().real*sc[1]
        o=-(adj@(E@g)).real
        return 1.e6*np.array([h,z,r,o])/cap[key[2]]
    def eqs(x,full=False):
        pt=base+sizes*x
        vals=np.array([derivatives(pt,key,a,w)for key,a,w in zip(SIGNS,info,pt[3:],strict=True)])
        if full:return pt,vals
        Z=vals[:,1:3]
        unit=Z/np.linalg.norm(Z,axis=1)[:,None]
        return np.r_[1.e6*(vals[:,0]-1),1.e3*vals[:,3],1.e5*np.linalg.det(unit)]

    def numerical(v,key,a,w):
        y,p,j=rs.channel(rotor,key,a)
        s=limits.System(y,p,1.,api.mm.rv,*(v[:2]*transform(key,v[2])),j)
        return np.linalg.norm(s.R.T@np.linalg.solve(s.coefficient(w)[0],s.R[:,s.center]))*1.e6/cap[key[2]]
    checks=[]
    for key,a,w in zip(SIGNS,info,base[3:],strict=True):
        vals=derivatives(base,key,a,w)
        for j,h in zip((0,1,2),(.001,.00025,.000002)):
            def f(d):
                v=base.copy()
                if j<2:v[j]+=d
                return numerical(v,key,a,w+(d if j==2 else 0))
            df=(f(h)-f(-h))/(2*h)
            checks.append(dict(route=key[2],quantity=['k','d','omega'][j],step=h,adjoint=vals[j+1],difference=df,error=abs(df-vals[j+1])))
    need(max(t['error']for t in checks)<2.e-7,'Adjoint slopes')
    res=least_squares(eqs,np.zeros(5),jac='3-point',diff_step=1.e-4,max_nfev=90,
               bounds=([-20.,-20.,-4.,-20.,-20.],[20.,20.,2.,20.,20.]),xtol=1.e-11,gtol=1.e-11,ftol=1.e-12)
    x,b=eqs(res.x,True)
    e=eqs(res.x)
    align=np.dot(b[0,1:3],b[1,1:3])/(np.linalg.norm(b[0,1:3])*np.linalg.norm(b[1,1:3]))
    need(max(abs(e))<1.e-5 and align<-.999999 and res.success,'Local crest match')
    return x,b,res.nfev,e,checks


def propose(models,folder,policy):
    pair=PAIRS[policy];left,right=(models[k]for k in pair)
    smaller=NS(sets=[left.rot.sets[0],right.rot.sets[1]],system=[left.rot.system[0],right.rot.system[1]])
    raw=read(models['C'].base/'stationary.csv')
    rows=[dict(t,k_permille=u,d_permille=v)for t,(u,v,i)in zip(raw,SIGNS,strict=True)]
    start=np.array([*parameters(raw[0]),float(raw[0]['ppm'])])
    ref=np.array([float(sum(models[k].ref)*Q/2)for k in pair])
    freq=[float(t['omega'])for t in rows]
    pt,slopes,calls,eq,ds=two_crests(smaller,rows,start,freq,ref)
    need(400<pt[2]<999 and np.all(pt[3:]>5.)and np.all(pt[3:]<9.),'Local design')
    record=[]
    for i,(m,key,r)in enumerate(zip((left,right),SIGNS,rows,strict=True)):
        x=rs.preferred(smaller,key,r,pt)
        need(abs(x-pt[3+i])<1.e-5,'Local peaks changed')
        record.append(dict(grid=m.g,route=i,Omega=r['Omega'],sector=r['sector'],u=key[0],v=key[1],
                           center_cap=ref[i],k_kNm=pt[0],d_kNsm=pt[1],ppm=pt[2],
                           omega=pt[3+i],nearby_max=x,level=slopes[i,0],
                           slope_k=slopes[i,1],slope_d=slopes[i,2],slope_omega=slopes[i,3],
                           residual=max(abs(eq)),evaluations=calls))
    write(folder/'proposal.csv',record)
    write(folder/'adjoint.csv',ds)
    print(stamp(),left.label,policy,pt,flush=True)
    return record
def load_ref(m):
    r,=read(m.root/'reference.csv')
    m.ref=limits_at(r)
    m.rot.tol=float(r['peak_tolerance'])
    for i in range(2):m.rot.estimates[i]=tuple(map(float,m.ref))

def cut_pair(models,proposal,rho,cmd):

    cuts=[];info=[]
    from operator_check import iterative
    import limits,peak_budget as api
    for i,r in enumerate(proposal):
        m=models[r['grid']]
        g=m.g
        n,H,_=specs(m.label,g);om=float(r['Omega']);j=int(r['sector'])-1
        ref=float(m.ref[1])
        row=dict(r,ppm=int(rho),reference=ref)
        if not hasattr(m,'basis'):m.basis=cc.roots(n,m.w/'run');m.points={}
        if (i,om)not in m.points:m.points[i,om]=cc.assemble(m.basis,m.base,i,om)
        op,coupled,check=cc.mixed(m.points[i,om],H,row)
        frequency=float(r['omega'])
        y=m.rot.system[i][om]
        U,res,skew,steps=iterative(y,frequency,8)
        other=limits.Point(y,m.rot.sets[i],U,frequency,j,1.,api.mm.rv,1.,1.)
        a=m.rot.sets[i];key=SIGNS[i]
        signals=np.array([[0.,80.],[0.,210.],[2000.,80.],[2000.,210.],[500.,120.],[1000.,145.],list(cmd)])
        direct=other.gain(signals*transform(key,rho))
        full=np.asarray([coupled(point)for point in signals])
        condensed=np.array([op.direct(point)*ref for point in signals])
        error=max(np.max(abs(full[:,0]/direct-1)),np.max(abs(condensed/direct-1)))
        need(max(error,res,skew,full[:,1].max())<1.e-10,'Common witness consistency')
        d=dict(mesh=g,route=i,omega=frequency,Omega=om,sector=j+1,reference=ref,u=key[0],v=key[1],
               ppm=rho,k_kNm=cmd[0],d_kNsm=cmd[1],direct=direct[-1],mixed=full[-1,0],condensed=condensed[-1],
               point_count=len(signals),relative_error=error,direct_res=res,symmetry=skew,
               coupled_res=full[:,1].max(),iterations_direct=steps,**check)
        cuts.append(op);info.append(d)
    return cuts,info
def exclude(models,folder,proposal):
    start=math.ceil(float(proposal[0]['ppm']))
    tried=[];witness=[]
    cmd=parameters(proposal[0])
    for radius in range(start,start+12):
        cuts,pair=cut_pair(models,proposal,radius,cmd)
        witness+=pair
        records,left=cc.sweep(cuts,TARGET,18,'envelope')
        centers=cc.lattice(18,left)if len(left)else None
        low=min(t['minimum']for t in records)
        if len(left):
            gap=min(max(c.direct(v[:2])for c in cuts)for v in centers)-TARGET
        else:
            gap=0
            cc.check_partition(records)
            write(folder/'leaves.csv',records)
        tried.append(dict(ppm=radius,excluded=int(len(left)==0),leaves=len(records),pending=len(left),
                           max_depth=max(v['level']for v in records),minimum=low,unresolved_center_gap=gap,
                           guard_ppm=GUARD*1.e6,threshold=TARGET))
        print(stamp(),folder.name,'exclusion',tried[-1],flush=True)
        write(folder/'domains.csv',tried);write(folder/'witnesses.csv',witness)
        if not len(left):return radius
    raise ArithmeticError('No all-domain exclusion')

def fresh_controls(m,folder,pt):

    import peak_budget as api
    import error_gain as eg,error_metric as em,limits
    from error_box import SPEEDS,MODES
    k,d=map(float,pt)
    samples=read(m.base/'interior.csv')
    slabs=[];features=[];periods=[];detail=[]
    for i in range(2):
        p=m.rot.sets[i]
        for om in SPEEDS:
            y=m.rot.system[i][om]
            tags=dict(route=i,Omega=om,k_kNm=k,d_kNsm=d)
            for j in range(3):
                s=limits.System(y,p,1.,api.mm.rv,k,d,j)
                cells=eg.cover(s,k,d,p.kc,float(m.ref[0])*1.5e-6)
                slabs.extend(dict(**tags,sector=j+1,**t)for t in cells)
                item,=[r for r in samples if r.get('policy','1')=='1'and
                       (int(r['route']),float(r['Omega']),int(r['sector']))==(i,om,j+1)]
                w=float(item['omega'])
                cell=next(c for c in cells if c['left']<=w<=c['right'])
                features.append(dict(**tags,sector=j+1,**eg.interior(y,p,s,k,d,w,j+1,cell)))
            for n in MODES:
                r,dets=em.solve(m.z,i,om,k,d,m.dev[i],n)
                periods.append(dict(**tags,**r))
                detail.extend(dict(**tags,retained=n,**t) for t in dets)
    for name,seq in [('slabs',slabs),('interior',features),('metric',periods),('fourier',detail)]:
        write(folder/(name+'.csv'),seq)
def outer(m,folder,pt,rho):
    center=mc.control(m.w,m.label)[0]
    req=enclosure(pt,rho,center)
    prior=max(req)<=1000
    if not prior:
        fresh_controls(m,folder,pt)
        center=pt
    d=m.base if prior else folder
    data=[a for a in read(d/'slabs.csv')if a.get('policy','1')=='1']
    need(all(parameters(t)==tuple(map(float,center))for t in data),'Outer center')
    u,v=enclosure(pt,rho,center)
    need(max(u,v)<=1000,'Nested box')
    inc=[max(F(t['increment'])for t in data if int(t['route'])==i)for i in (0,1)]
    return inc,dict(reused=int(prior),old_k_ppm=disp(req[0]),old_d_ppm=disp(req[1]),k_ppm=disp(u),d_ppm=disp(v),
            parent_k=center[0],parent_d=center[1],increment_P=disp(inc[0]),increment_Q=disp(inc[1]))
def scan_vertex(m,i,pt,proposal,tag,compare=False):

    import peak_budget as api
    import limits
    from scipy.optimize import minimize_scalar
    z=m.rot;k,d=pt;p=z.sets[i];tol=z.tol
    lines=[];r=proposal[i]
    om0=float(r['Omega']);j0=int(r['sector'])-1
    mark_prime=time.perf_counter()
    s=limits.System(z.system[i][om0],p,1.,api.mm.rv,k,d,j0)
    w0=float(r['omega'])
    def neg(w):
        return -np.linalg.norm(s.R.T@np.linalg.solve(s.coefficient(w)[0],s.R[:,s.center]))
    search=minimize_scalar(neg,method='bounded',bounds=(w0-.035,w0+.035),options={'xatol':1.e-9})
    w=float(search.x)
    ok,b=limits.bc.interval(s,w,0.)
    need(search.success and 5<w<9 and ok and b[0]>b[-1]>=0,'Valid lower witness')
    lo0=b[0]-b[-1];best=lo0
    sid=int(tag)
    for om,y in z.system[i].items():
        for j in range(3):
            q=limits.System(y,p,1.,api.mm.rv,k,d,j)
            lo,hi,f,trials,cells=limits.single_band(q,p,best,tol=tol)
            if (om,j)==(om0,j0) and lo<lo0:
                lo,f=lo0,w
            need(hi>=lo,'Band ceiling below attained level')
            best=max(best,lo)
            lines.append(dict(run=sid,route=i,k_kNm=k,d_kNsm=d,omega=f,Omega=om,sector=j+1,
                              lo=lo,hi=hi,evals=trials,intervals=len(cells),depth=int(max(cells[:,2])),
                              left=cells[0,0],right=cells[-1,1],gap=float(max(abs(cells[1:,0]-cells[:-1,1])))))
    lines.sort(key=lambda t:-t['lo'])
    top=lines[0];high=max(t['hi']for t in lines)
    need(0<best<=high<=best*(1+tol+1.e-12),'Band gap')
    record=dict(run=sid,Omega=om0,sector=j0+1,omega=w,point=b[0],residual=b[-1],prior_low=lo0,
                lower=best,upper=high,screened_evals=sum(t['evals']for t in lines),search_evals=search.nfev,
                checked=int(compare),original_lower='',original_upper='',original_evals='')
    if compare:
        seconds_primed=time.perf_counter()-mark_prime
        mark=time.perf_counter()
        a,h,t,_=z.scan(i,pt)
        elapsed=time.perf_counter()-mark
        need(max(a,best)<=min(h,high),'Pruning changed the peak')
        need(decide(F(str(a)),F(str(h)),m.ref)[2]==decide(F(str(best)),F(str(high)),m.ref)[2],'Pruning changed a decision')
        record.update(original_lower=a,original_upper=h,original_evals=sum(q['evals']for q in t))
        print('reference and primed scan times',m.label,m.g,sid,elapsed,seconds_primed,flush=True)
    row=dict(method=sid,owner=2,receiver=i,k_kNm=k,d_kNsm=d,scan=sid,gain_low=best,gain_high=high,
             common_low=disp(m.ref[0]),common_high=disp(m.ref[1]),omega=top['omega'],Omega=top['Omega'],sector=top['sector'])
    return row,lines,record
def trial(m,folder,pt,proposal,rho,tag,check=False):
    folder.mkdir(parents=True,exist_ok=True)
    allband=[];entries=[];diagnose=[];out=[]
    inc,outerrow=outer(m,folder,pt,rho)
    write(folder/'parent.csv',[outerrow])
    for i in range(2):
        box={}
        for j,key in enumerate(CORNERS):
            actual=realized(pt,key,rho)
            row,lines,log=scan_vertex(m,i,actual,proposal,tag+i*4+j,compare=check and key==SIGNS[i][:2])
            entries.append(row);allband.extend(lines);diagnose.append(log)
            box[key]=rownum(row,'gain_low','gain_high')
        lead,gap,strict,bound=winner(box,inc[i])
        peak=box[lead][0]
        a,b,decision=decide(peak,bound,m.ref)
        out.append(dict(grid=m.g,route=i,ppm=rho,k_kNm=pt[0],d_kNsm=pt[1],u=lead[0],v=lead[1],
                        gap=disp(gap),four_remainders=disp(4*inc[i]),strict=int(strict),
                        gain_low=disp(peak),gain_high=disp(bound),lower_ppm=disp(a),upper_ppm=disp(b),decision=decision))
        print(stamp(),m.label,m.g,pt,rho,i,lead,float(a),float(b),decision,flush=True)
    write(folder/'transfer.csv',entries);write(folder/'bands.csv',allband)
    write(folder/'points.csv',diagnose);write(folder/'decision.csv',out)
    return out
def endchecks(m,locations):
    import peak_budget as api
    folder=m.root/'checks'
    folder.mkdir(parents=True,exist_ok=True)
    t=[r for d in locations for r in read(d/'transfer.csv')]
    write(folder/'device.csv',m.dev);write(folder/'transfer.csv',t)
    need(len({int(r['method'])for r in t})==len(t),'Unique trial tags')

    m.rot.records=t
    api.periodic(m.rot,folder,1,1,m.z.model.alternative)
    validate_points(m.z,m.dev,m.base,folder,t,include_original=False)

def local_round(proposal,radius):



    levels=[];center=parameters(proposal[0]);near=rounded(center)
    for l in range(-10,11):
        for j in range(-6,7):
            cmd=tuple(format(Decimal(v)+Decimal(idx)/10000,'.4f')for v,idx in zip(near,(l,j)))
            scores=[]
            for rr in proposal:
                sign=SIGNS[int(rr['route'])]
                s=np.array([float(rr['slope_k']),float(rr['slope_d'])])
                base=transform(sign,float(rr['ppm']))
                delta=(transform(sign,radius)/base)*np.array(cmd,float)-center
                scores.append(1.e6*(s@delta))
            levels.append((float(max(scores)),cmd))
    return min(levels)[1]
def candidates(proposal):
    base=parameters(proposal[0]);rounded_pt=rounded(base)
    high=math.floor(float(proposal[0]['ppm']))
    yield rounded_pt,high,'nearest'
    other=local_round(proposal,high)
    if other!=rounded_pt:yield other,high,'adjusted'
    for trial0 in range(1,5):yield rounded_pt,high-trial0,'inward'
def solve(w,dest,label):
    unit()
    root=dest/label
    need(not root.exists()or not any(root.iterdir()),'Use an empty case folder')
    t=time.perf_counter()
    models={}
    for g in GRIDS:
        m=create(w,root,label,g)
        plan_ref(m)
        models[g]=m
    locations={g:[]for g in GRIDS}
    for j,policy in enumerate(PAIRS):
        f=root/policy
        prop=propose(models,f,policy)
        right=exclude(models,f,prop)
        trials=[]
        for k,(pt,rho,rule)in enumerate(candidates(prop)):
            tests=[]
            for g in sorted(set(PAIRS[policy])):
                out=f/('test'+str(k))/g
                tests+=trial(models[g],out,pt,prop,rho,700+j*100+k*10,check=j<2 and k==0)
                locations[g].append(out)
            result='fail'if any(r['decision']=='fail'for r in tests)else 'pass'if all(r['decision']=='pass'for r in tests)else 'open'
            trials.append(dict(attempt=k,rule=rule,k_kNm=pt[0],d_kNsm=pt[1],ppm=rho,decision=result,
                               worst_low=max(F(a['lower_ppm'])for a in tests),worst_high=max(F(a['upper_ppm'])for a in tests)))
            for name in ('worst_low','worst_high'):trials[-1][name]=disp(trials[-1][name])
            write(f/'trials.csv',trials)
            if result=='pass':break
        need(result=='pass'and rho<right,'Check the radius brackets')
    for g in GRIDS:endchecks(models[g],locations[g])
    print(stamp(),label,'elapsed',time.perf_counter()-t,flush=True)

