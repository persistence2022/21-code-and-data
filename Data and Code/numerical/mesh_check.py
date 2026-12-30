import sys, numpy as np
from fractions import Fraction as F
from itertools import product
from copy import copy
from setpoint_check import read,write,stamp,FORMAL,need,Q,disp,COLUMNS
from radius_check import winner
from radius_search import CORNERS,SIGNS,exclusion,realized
from error_box import SPEEDS,MODES
import error_gain as eg
import error_metric as em

def cfg(label):
    return (4,5,6,7,0)if label=='pilot'else (12,8,16,10,int(label.split('load')[-1]))
def parameters(r):return (float(r['k_kNm']),float(r['d_kNsm']))
def control(w,label):
    base=w/'radius_results'/label
    rows=[r for r in read(base/'comparison.csv')if r['policy']=='retuned']
    a,b=rows
    need(parameters(a)==parameters(b)and [r['route']for r in rows]==['0','1'],'shared')
    stop=int(a['shared_excluded_ppm'])
    lo=int(a['radius_ppm'])
    need(0<lo<stop<=1000 and all(int(t['shared_feasible_ppm'])==lo and
          int(t['shared_excluded_ppm'])==stop for t in rows),'Original endpoints')
    return parameters(a),lo,stop
def build(w,label,root):
    import peak_budget as api
    _,_,n,H,t=cfg(label)
    home=w/'run'
    src=w/'radius_results'/label
    guide=read(src/'geometry.csv')
    if t:
        b=api.state_p(home,root,w/'balance_results',(n,H,t,t))
    else:


        f=api.Family(home,n,True)
        e=np.array([[float(g['e_m'])for g in guide if int(g['profile'])==i]for i in (0,1)])
        geom=api.geometry(f,e)
        p,fun,cal,tests=api.updates(home,api.geometry(f,e),0.)
        api.save(root,'geometry',[r for path in geom.paths for r in path['points']])
        api.save(root,'reassembled',cal);api.save(root,'length_checks',tests)
        b=api.NS(geom=geom,match=api.NS(sides=[api.NS(K=np.eye(len(geom.s.t)))for _ in range(2)]),
                parameters=p,alternative=fun)
    for a,r in zip(guide,read(root/'geometry.csv'),strict=True):
        need(all(abs(float(a[k])-float(r[k]))<=1.e-12 for k in ['profile','node','x_m','e_m']),'Guide changed')
    api.shared_configuration(b.parameters)
    b.geom.name='transfer_'+label
    z=api.Rotor(b,H,root)
    dev=[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*api.mm.rv)for i,p in enumerate(z.sets)]
    write(root/'device.csv',dev)
    for a,r in zip(dev,read(src/'device.csv'),strict=True):
        need(max(abs(float(a[k])/float(r[k])-1.)for k in ('kc_Nm','mc_kg','mi_kg'))<=1.e-10,'Device changed')
    return api.NS(model=b,rotor=z),dev
def test(lo,hi,pmin,pmax):
    need(0<lo<=hi and 0<pmin<=pmax,'Gain interval')
    return 'pass' if hi<=Q*pmin else 'exceeds' if lo>Q*pmax else 'open'
def unit():
    need(test(1000,1001,1000,1001)=='pass'and test(1001,1002,1000,1000)=='open'
         and test(1002,1003,1000,1000)=='exceeds','Three outcomes')
    need(realized((500.,120.),(-1,1),920)==(499.54,120.1104),'Units')
    print('Transfer decisions and command units passed',flush=True)

def energy_grid(z,i,om,k,d,dev,w,j):

    from coordinate_check import spectrum,enrich
    from model import dyn
    geo=z.rotor.geom
    s=geo.s;A=s.a
    K=z.model.match.sides[i].K+om**2*A['S']
    spec=spectrum(A['M'],K,48)
    P=np.column_stack((s.U[-2],s.U.T@geo.paths[i]['load'],s.U.T@s.b['H']))
    ans=[]
    for keep in (12,24,48):
        V,T,err=enrich(spec,P,keep)
        def proj(U):
            U=V.T@(U@V)
            return .5*(U+U.T)
        M=proj(A['M'])
        Y=dict(M=M,K=proj(K),C=s.b['alpha']*M,G=proj(A['G']),tip=T[:,0],a=T[:,1],H=T[:,2])
        obj=dyn.system(Y,om,dev,k,d)
        u=obj.harmonic(w,[0,1,-1][j],3)


        ratio=A['rest']/s.b['bare']
        Y['C']=Y['C']*ratio
        modified=dyn.system(Y,om,dev,k,d).harmonic(w,[0,1,-1][j],3)
        ans.append(dict(retained=keep,static_error=err,subspace=spec.res,gain=u,alpha=s.b['alpha'],
                        damping_ppm=1.e6*(ratio-1.),damping_gain=modified))
    return ans

def point_grid(z,src,root,dev,n,H):

    from model import ports_at,dyn
    from switches import mb
    from operator_check import iterative
    data=[];vectors=[];checks=[]
    old=read(src/'transfer.csv')
    for i,sign in enumerate(SIGNS):
        r=next(t for t in old if int(t['receiver'])==i and int(t['method'])==300+CORNERS.index(sign[:2]))
        k,d=parameters(r)
        w=float(r['omega']);om=float(r['Omega']);j=int(r['sector'])-1
        attrs=dict(route=i,n_el=n*48,Omega=om,sector=j+1,omega=w,k_kNm=k,d_kNsm=d)
        ref=None
        for h in sorted({H,8,10,12,14}):
            y=copy(z.rotor.system[i][om])
            y.N=h;y.orders=np.arange(-h,h+1);y.L=len(y.orders)
            U,er,sk,its=iterative(y,w,r=8)
            gain=ports_at(y,w,j,z.rotor.sets[i],U,k,d).gain
            need(max(er,sk)<1.e-10,'Fixed point iteration')
            if h==H:ref=gain
            data.append(dict(**attrs,H=h,gain=gain,iterations=its,residual=er,symmetry=sk))
        need(ref is not None,'Reference')
        for record in energy_grid(z,i,om,k,d,dev[i],w,j):
            checks.append(dict(**attrs,**record,reference_H=H,rotating=ref,relative_ppm=1.e6*(record['gain']/ref-1.)))
        q=z.model.alternative(i,om)
        for keep in (12,24,48,96):
            Y,rank,err=mb.build(q,z.rotor.geom.paths[i]['load'],keep)
            obj=dyn.system(Y,om,dev[i],k,d)
            for L in (2,3,4,5):
                u=obj.harmonic(w,[0,1,-1][j],L)
                vectors.append(dict(**attrs,retained=keep,static=rank,static_error=err,layers=L,gain=u,
                                  reference_H=H,rotating=ref,relative_ppm=1.e6*(u/ref-1.)))
        print(stamp(),'Same carrier',n*48,i,ref,vectors[-1]['relative_ppm'],flush=True)
    return data,vectors,checks
def export_reference(z,root):
    from model import dump
    dump(root,'witness_points',z.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(root,'boxes',z.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(root,'moves',z.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(root,'optimum',z.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    write(root/'iterations.csv',z.count)

def solve(w,label):
    import peak_budget as api
    import limits
    from operator_check import iterative
    root=w/'mesh_results'/label;root.mkdir(parents=True,exist_ok=True)
    src=w/'radius_results'/label
    point,feas,stop=control(w,label)
    a,H0,n,H,t=cfg(label)
    btemp=root/'original';btemp.mkdir(exist_ok=True)
    z0=api.build(w/'run',w,btemp,(a,H0,t))
    result,modes,checks=point_grid(z0,src,root,read(src/'device.csv'),a,H0)
    del z0
    z,dev=build(w,label,root)
    result2,modes2,checks2=point_grid(z,src,root,dev,n,H)
    write(root/'energy.csv',checks+checks2)
    write(root/'carrier.csv',result+result2)
    write(root/'modes.csv',modes+modes2)
    rotor=z.rotor
    den=read(w/'peak_results'/label/'denominators.csv')
    rotor.cut_tol=4.e-7
    rotor.bound(0,parameters(den[0]))
    low,high=rotor.estimates[0]
    qpt=parameters(den[1])
    qlo,qhi,_,qs=rotor.scan(1,qpt)
    need(qhi<low,'Dominant reference')
    write(root/'path_Q.csv',[dict(k_kNm=qpt[0],d_kNsm=qpt[1],lower=qlo,upper=qhi,scan=qs)])
    export_reference(rotor,root)
    print(stamp(),'Larger isolated optimum',low,high,'Q feasible peak',qhi,flush=True)

    info=[dict(r,k_permille=r['u'],d_permille=r['v'])for r in read(src/'witnesses.csv')]
    raw=[]
    for r in info:
        i=int(r['route']);j=int(r['sector'])-1
        y=rotor.system[i][float(r['Omega'])]
        omega=float(r['omega'])
        U,err,sk,it=iterative(y,omega,8)
        raw.append(limits.Point(y,rotor.sets[i],U,omega,j,1.,api.mm.rv,1.,1.))
        need(max(err,sk)<1.e-10,'Convergence')
    ok,domains,detail=exclusion(rotor,info,info,high,point,raw,stop)
    write(root/'domain.csv',domains)
    write(root/'witnesses.csv',detail)
    print(stamp(),'Original upper endpoint',stop,ok,flush=True)
    slabs=[];inside=[];metric=[];coeff=[]
    for i in (0,1):
        p=rotor.sets[i]
        k,d=point
        for om in SPEEDS:
            y=rotor.system[i][om]
            keys=dict(route=i,Omega=om,k_kNm=k,d_kNsm=d)
            for j in range(1,4):
                s=limits.System(y,p,1.,api.mm.rv,k,d,j-1)
                spans=eg.cover(s,k,d,p.kc,low*eg.REFINE_PPM*1.e-6)
                slabs.extend(dict(**keys,sector=j,**r)for r in spans)
                r=next(t for t in read(src/'interior.csv')if int(t['policy'])==1 and int(t['route'])==i
                       and float(t['Omega'])==om and int(t['sector'])==j)
                omega=float(r['omega'])
                slab=next(r for r in spans if r['left']<=omega<=r['right'])
                inside.append(dict(**keys,sector=j,**eg.interior(y,p,s,k,d,omega,j,slab)))
            for keep in MODES:
                m,c=em.solve(z,i,om,k,d,dev[i],keep)
                metric.append(dict(**keys,**m))
                coeff.extend(dict(**keys,retained=keep,**r)for r in c)
            print(stamp(),'Envelopes',i,om,len(slabs),flush=True)
        for idx,key in enumerate(CORNERS):
            theta=realized(point,key,feas)

            rotor.estimates[i]=(low,high)
            rotor.register(400+idx,2,i,theta)
    for f,arr in [('slabs',slabs),('interior',inside),('metric',metric),('fourier',coeff)]:write(root/(f+'.csv'),arr)
    cols=COLUMNS[:8]+['common_low','common_high','excess_low_pct','excess_high_pct']+COLUMNS[12:]
    for rec in rotor.records:rec[10]=100*(rec[6]/high-1)
    write(root/'transfer.csv',[dict(zip(cols,r,strict=True))for r in rotor.records])
    write(root/'bands.csv',rotor.bands)
    api.periodic(rotor,root,1,1,z.model.alternative)
    write(root/'comparison.csv',analyze(w,label))

def validate_contrasts(root,src,label):
    from math import isclose
    old=read(src/'transfer.csv')
    carrier=read(root/'carrier.csv')
    modes=read(root/'modes.csv')
    energy=read(root/'energy.csv')
    a,g,n,h,t=cfg(label)
    need(len(modes)==64 and len(energy)==12 and len(carrier)==(20 if label=='pilot'else 16),'grid counts')
    for i,key in enumerate(SIGNS):
        ref=next(x for x in old if int(x['receiver'])==i and int(x['method'])==300+CORNERS.index(key[:2]))
        for nel,N in ((48*a,g),(48*n,h)):
            def select(data):return [r for r in data if int(r['n_el'])==nel and int(r['route'])==i]
            e=select(energy);m=select(modes);b=select(carrier)
            need(all(all(x[k]==ref[k]for k in ('Omega','sector','omega','k_kNm','d_kNsm'))and
                    float(x['gain'])>0 for x in b+m+e),'Fixed controls')
            need({int(x['retained'])for x in e}=={12,24,48} and
                 {(int(x['retained']),int(x['layers']))for x in m}==set(product((12,24,48,96),(2,3,4,5)))
                 and {int(x['H'])for x in b}=={8,10,12,14,N},'Orders')
            v=float(next(x['gain']for x in b if int(x['H'])==N))
            need(all(max(float(x['symmetry']),float(x['residual']))<1.e-10 for x in b),'Iteration')
            if nel==48*a:need(float(ref['gain_low'])-1.e-8<=v<=float(ref['gain_high'])+1.e-8,'Original gain')
            need(all(v==float(x['rotating']) and int(x['reference_H'])==N and
                isclose(1.e6*(float(x['gain'])/v-1.),float(x['relative_ppm']),abs_tol=1.e-8)
                and float(x['static_error'])<1.e-8 for x in e+m),'MBC gain')
            need(all(float(x['subspace'])<1.e-10 and float(x['damping_gain'])>0 and
                     abs(float(x['relative_ppm']))<.1 for x in e if int(x['retained'])>=24),'Energy formulation')
def analyze(w,label):
    import error_box as eb
    root=w/'mesh_results'/label;src=w/'radius_results'/label
    point,feas,stop=control(w,label)
    a,g,n,h,t=cfg(label)
    for p in ('geometry','device','reassembled'):
        keys={'geometry':['profile','node','x_m','e_m'],'device':['role','kc_Nm','mc_kg','mi_kg'],
              'reassembled':['role','tension_N']}[p]
        for x,y in zip(read(root/(p+'.csv')),read(src/(p+'.csv')),strict=True):
            need(all(abs(float(x[k])-float(y[k]))<=(1.e-12 if p=='geometry'else
                  1.e-10*max(1.,abs(float(x[k]))))for k in keys),'Parameter equivalence')
            if p=='geometry':need(int(x['div'])==n and int(y['div'])==a,'Subdivisions')
    validate_contrasts(root,src,label)
    opt,=read(root/'optimum.csv');q,=read(root/'path_Q.csv');final=read(root/'boxes.csv')[-1]
    low,high=F(opt['lower']),F(opt['upper'])
    need(opt['owner']=='0' and final['final']=='1'and opt['lower']==final['lower']and
         opt['upper']==final['upper']and abs(float(final['area'])-260000.)<1.e-6 and
         0<F(q['lower'])<=F(q['upper'])<low<=high and high/low<F('1.000004'),'Reference')
    comp=read(root/'domain.csv');cuts=read(root/'witnesses.csv')
    need(len(cuts)==2,'Witnesses')
    for x,y in zip(cuts,read(src/'witnesses.csv'),strict=True):
        need(all(x[k]==y[k]for k in ['route','u','v','Omega','sector','omega','ppm'])
              and np.nextafter(float(high),np.inf)==float(x['reference']) and max(float(x[j]) for j in
              ['relative','iterative_res','iterative_symmetry','direct_res','direct_symmetry'])<1.e-10,'Old frequencies')
    excluded=int(comp[0]['complete'])
    need([v['method']for v in comp]==(['scaled','mapped']if excluded else['scaled'])and
         all(int(x['ppm'])==stop and (not excluded or (int(x['complete'])and
         float(x['minimum'])>=float(x['target'])>1.001 and abs(float(x['area'])-260000.)<1.e-6))for x in comp),'Domain')
    tr=read(root/'transfer.csv');bands=read(root/'bands.csv');phase=read(root/'periodic.csv')
    metrics=read(root/'metric.csv');coeff=read(root/'fourier.csv')
    inside=read(root/'interior.csv');slabs=read(root/'slabs.csv')
    accepted=[r for r in phase if int(r['accepted'])]
    need((len(tr),len(metrics),len(coeff),len(inside),len(accepted))==(8,12,48,18,24),'Counts')
    need(len({r['scan']for r in tr})==8 and len(bands)==9*len({r['run']for r in bands}),'Band count')
    for m in (metrics,coeff,inside,slabs):
        need(all(parameters(x)==point and int(x['route'])in (0,1)and float(x['Omega'])in SPEEDS for x in m),'Shared point')
    def check(sid,i,pt):
        sel=[x for x in bands if x['run']==sid]
        need(len(sel)==9 and {(float(x['Omega']),int(x['sector']))for x in sel}==set(product(SPEEDS,(1,2,3)))
             and all(parameters(x)==pt and int(x['route'])==i and float(x['left'])==5. and float(x['right'])==9.
                    and float(x['gap'])==0. for x in sel),'Complete bands')
        return max(F(x['lo'])for x in sel),max(F(x['hi'])for x in sel)
    need(check(q['scan'],1,parameters(q))==(F(q['lower']),F(q['upper'])),'Q peak')
    active=next(x for x in bands if parameters(x)==parameters(opt)and x['route']=='0')
    need(abs(float(check(active['run'],0,parameters(opt))[1]-high))<1.e-10,'P peak')
    rows=[]
    for i in (0,1):
        box={}
        for j,key in enumerate(CORNERS):
            x,=[r for r in tr if int(r['receiver'])==i and int(r['method'])==400+j]
            theta=realized(point,key,feas)
            need(parameters(x)==theta and F(x['common_low'])==F(str(float(low)))and F(x['common_high'])==F(str(float(high))),'Command')
            box[key]=check(x['scan'],i,theta)
            need(box[key]==(F(x['gain_low']),F(x['gain_high']))and
                  0<box[key][0]<=box[key][1]<F('1.000000081')*box[key][0],'Gain')
            states=[r for r in accepted if int(r['receiver'])==i and r['method']==x['method']]
            need({float(r['Omega'])for r in states}==set(SPEEDS)and all(parameters(r)==theta and
                 0<float(r['rho'])<1-float(r['mode_change'])-float(r['step_change'])for r in states),'Multiplier')
            y,=[r for r in states if r['frequency_checked']=='1']
            need(all(y[k]==x[k]for k in ('omega','Omega','sector'))and
                 float(x['gain_low'])-1.e-8<=float(y['point_um_N'])<=float(x['gain_high'])+1.e-8 and
                 eb.close(abs(float(y['mbc_um_N'])/float(y['point_um_N'])-1.),float(y['relative_difference']))
                 and float(y['relative_difference'])<=2.e-5,'Second formulation')
        for om in SPEEDS:
            def select(v):return [x for x in v if int(x['route'])==i and float(x['Omega'])==om]
            for j in (1,2,3):
                def ch(v):return [x for x in select(v)if int(x['sector'])==j]
                ref,=[x for x in ch(read(src/'interior.csv'))if x['policy']=='1']
                eb.check_coverage(ch(slabs),ch(inside),float(ref['omega']),float(low))
            checks=[r for r in accepted if int(r['receiver'])==i and float(r['Omega'])==om]
            values=[]
            for k in MODES:
                m,=[x for x in select(metrics)if int(x['retained'])==k]
                eb.check_metric(m,[x for x in select(coeff)if int(x['retained'])==k],checks,range(400,404))
                values.append(float(m['rho256']))
            need(abs(values[0]-values[1])<=1.e-6,'Mode refinement')
        inc=max(F(r['increment'])for r in slabs if int(r['route'])==i)
        lead,gap,ok,bound=winner(box,inc)
        lo=box[lead][0]
        rows.append(dict(case=label,route=str(i),n_el=str(n*48),H=str(h),radius_ppm=str(feas),test_ppm=str(stop),
          k_kNm=str(point[0]),d_kNsm=str(point[1]),u=str(lead[0]),v=str(lead[1]),unique=str(int(ok)),gap=disp(gap),
          four_remainders=disp(4*inc),factor=disp(gap/(4*inc)),low=disp(lo),high=disp(bound),
          reference_low=disp(low),reference_high=disp(high),lower_pct=disp(100*(lo/high-1)),upper_pct=disp(100*(bound/low-1)),
          determination=test(lo,bound,low,high),upper_excluded=str(excluded)))
    return rows

def align(w,label):
    out=analyze(w,label)
    need(out==read(w/'mesh_results'/label/'comparison.csv'),'Transfer report')
    return out
def verify(w):
    align(w,'pilot')
    rows=[r for label in FORMAL for r in align(w,label)]
    need(rows==read(w/'mesh_results/cases.csv'),'Transfer summary')
    print('Refined endpoints',[(r['route'],r['determination'],r['upper_excluded'])for r in rows])
if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'mesh')

