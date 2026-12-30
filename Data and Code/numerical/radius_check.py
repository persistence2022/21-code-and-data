import sys
from itertools import product
from fractions import Fraction as F
import numpy as np
from setpoint_check import need,read,write,stamp,disp,FORMAL,COLUMNS,Q
from setting_limits import state_map
from radius_search import (SIGNS,CORNERS,TARGET,transform,realized,rounded,
                           endpoints,propose,exclusion,refine)
import error_box as eb
import error_metric as em
import error_gain as eg
FIELDS=('k_kNm','d_kNsm')
def winner(box,inc):




    need(set(box)==set(CORNERS) and inc>=0 and
         all(0<x[0]<=x[1]for x in box.values()),'Four valid endpoints')
    lead=max(CORNERS,key=lambda v:box[v][0])
    lo,hi=box[lead]
    gap=lo-max(y[1]for c,y in box.items()if c!=lead)
    return lead,gap,gap>4*inc,hi if gap>4*inc else max(y[1]for y in box.values())+inc
def unit():
    need(realized(('500','100'),(-1,1),900)==(499.55,100.09)and
         endpoints(922.41)==(921,926)and rounded([5.23265,181.20005])==('5.2327','181.2001'),'Realized settings')

    box={k:(F(97,100),F(98,100)) for k in CORNERS}
    need(winner(box,F(1,10))[2:]==(False,F(108,100)),'Interior peak control')
    box[1,1]=(F(102,100),F(103,100))
    need(not winner(box,F(1,100))[2]and winner(box,F(9,1000))[2],'Strict margin')
    rng=np.random.default_rng(215021)

    x=np.array([1.,.25j,.13-.62j])
    def value(u,v):return x/(1+.01*u+.02*v)
    a=.03
    b=a*a*np.linalg.norm(x)/(1-a)**3
    point={k:(np.linalg.norm(value(*k)),)*2 for k in CORNERS}
    lead,_,hit,cap=winner(point,b)
    need(hit and lead==(-1,-1),'Known dominant corner')
    for u,v in [*CORNERS,*rng.uniform(-1.,1.,(64,2)),(-.9999999,-.9999999)]:
        weights={(j,k):.25*(1+u*j)*(1+v*k)for j,k in CORNERS}
        mix=sum(t*value(*k) for k,t in weights.items())
        need(np.linalg.norm(value(u,v))<=cap+1.e-14 and
              np.linalg.norm(value(u,v)-mix)<=4*b*(1-weights[lead])+1.e-14,'Weighted bound')

    A=np.eye(4)+.15j*np.diag([2.,1.,4.,3.])
    B=rng.normal(size=(4,3))*.09;R=rng.normal(size=(4,3))
    for u,v in rng.uniform(-1.,1.,(36,2)):
        err,ceiling=eg.check_identity(A,B,R,np.exp(1j*np.arange(3)),u,v)
        need(all(err<=4*ceiling*(1-.25*(1+u*j)*(1+v*k))+1.e-13 for j,k in CORNERS),'Complex remainder')
    print('Checked strict corner test, interior maximum, weights, complex phases and rounding',flush=True)

def known(w,label,i):
    parent,den,dev,tr,bands=eb.inputs(w,label)
    rows=eb.prior(i,den,tr,bands)[0]
    return {(u,v):(F(s['gain_low']),F(s['gain_high']))for s,(u,v)in
           zip(sorted(rows,key=lambda r:int(r['method'])),CORNERS,strict=True)}
def previous(w,label,i):
    data=state_map(w,label)
    selected=[x for x in read(w/'channel_results'/label/'active.csv')if int(x['route'])==i]
    result={}
    for r in selected:
        a,b=int(r['u']),int(r['v'])
        if (a,b)in CORNERS:
            t=data[a,b,i]
            need(max(F(r['lower']),F(t['gain_low']))<=min(F(r['upper']),F(t['gain_high'])),'Common command at vertex')
            result[a,b]=F(r['lower']),F(r['upper'])
    need(len(result)==4,'Previous vertices')
    return result
def base(w,label):
    data=state_map(w,label)
    old=tuple(data[0,0,0][x]for x in FIELDS)
    need(all(float(data[0,0,1][x])==float(data[0,0,0][x])for x in FIELDS),'Originally shared command')
    return old
def solve(w,label):
    import peak_budget as api
    import limits
    root=w/'radius_results'/label
    root.mkdir(parents=True,exist_ok=True)
    spec=api.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    z=api.build(w/'run',w,root,spec)
    parent,den,dev,tr,bands=eb.inputs(w,label)
    rotor=z.rotor
    for i in (0,1):
        rotor.estimates[i]=tuple(float(den[i][key])for key in ('low','high'))
    ref,high=rotor.estimates[0]
    old=base(w,label)
    info=read(parent/'constraints.csv')
    point,(feas,out),history,lookup,original,raw=propose(rotor,info,ref,old)
    write(root/'search.csv',history)
    write(root/'frequencies.csv',lookup)
    point,(feas,out),fixed,raw=refine(rotor,info,den,history,lookup,root)
    print(stamp(),label,point,feas,out,fixed,flush=True)
    tested=[];detail=[]
    for attempt in range(8):
        success,records,checks=exclusion(rotor,info,fixed,high,point,raw,out)
        tested+=records;detail+=checks
        write(root/'domain.csv',tested)
        write(root/'witnesses.csv',detail)
        print(stamp(),'Excluded',out,success,flush=True)
        if success:break
        out+=2
    need(success and out-feas<=20,'Unresolved upper radius')


    rows=[];control=[];quadratic=[];harmonics=[];inc={}
    for policy,pt in enumerate((old,point)):
        k,d=map(float,pt)
        for i in (0,1):
            p=rotor.sets[i]
            for om in eb.SPEEDS:
                y=rotor.system[i][om]
                key=dict(policy=policy,route=i,Omega=om,k_kNm=k,d_kNsm=d)
                for j in range(1,4):
                    s=limits.System(y,p,1.,api.mm.rv,k,d,j-1)
                    slabs=eg.cover(s,k,d,p.kc,ref*eg.REFINE_PPM*1.e-6)
                    rows.extend(dict(**key,sector=j,**r)for r in slabs)

                    r=next(t for t in read(w/'channel_results'/label/'bands.csv')
                           if int(t['route'])==i and float(t['Omega'])==om and int(t['sector'])==j
                           and t['u']=='0'and t['v']=='0')
                    omega=float(r['omega'])
                    cover=next(r for r in slabs if r['left']<=omega<=r['right'])
                    control.append(dict(**key,sector=j,**eg.interior(y,p,s,k,d,omega,j,cover)))
                for keep in eb.MODES:
                    r,coefs=em.solve(z,i,om,k,d,dev[i],keep)
                    quadratic.append(dict(**key,**r))
                    harmonics.extend(dict(**key,retained=keep,**t)for t in coefs)
                print(stamp(),label,policy,i,om,len(rows),r['metric_low'],flush=True)
            inc[policy,i]=max(F(str(t['increment']))for t in rows if t['policy']==policy and t['route']==i)
    for f,arr in [('slabs',rows),('interior',control),('metric',quadratic),('fourier',harmonics)]:write(root/(f+'.csv'),arr)
    tested=[]
    for attempt in range(8):
        need(out-feas<=20,'Width')
        success=True
        for i in (0,1):
            box={}
            for idx,key in enumerate(CORNERS):
                theta=realized(point,key,feas)
                tag=300+4*attempt+idx
                rotor.register(tag,2,i,theta)
                row=dict(zip(COLUMNS,rotor.records[-1],strict=True))
                box[key]=tuple(F(str(row[n]))for n in ['gain_low','gain_high'])
            lead,gap,ok,upper=winner(box,inc[1,i])
            passed=upper<=Q*F(den[0]['low'])
            tested.append(dict(attempt=attempt,ppm=feas,route=i,leader_k=lead[0],leader_d=lead[1],
                  gap=disp(gap),certified=int(ok),bound=disp(upper),feasible=int(passed)))
            success=success and passed
            print(stamp(),label,'feasibility',tested[-1],flush=True)
        write(root/'trials.csv',tested)
        if success:break
        feas-=2
    need(success,'Unresolved lower radius')
    write(root/'transfer.csv',[dict(zip(COLUMNS,r,strict=True))for r in rotor.records])
    write(root/'bands.csv',rotor.bands)
    write(root/'device.csv',[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*api.mm.rv)for i,p in enumerate(rotor.sets)])
    api.periodic(rotor,root,1,1,z.model.alternative)
    old_test=[]
    for key,op,a in zip(SIGNS,original,info,strict=True):
        pt=realized(old,key,feas)
        h=op.gain(np.asarray(pt)[None,:])[0]
        y,p,j=rotor.system[key[2]][float(a['Omega'])],rotor.sets[key[2]],int(a['sector'])-1
        w0=float(a['omega'])
        q=limits.System(y,p,1.,api.mm.rv,*pt,j)
        ok,data=limits.bc.interval(q,w0,0.)
        need(ok and abs(data[0]-h)<=data[-1]+1.e-10*h,'Old setting replay')
        old_test.append(dict(route=key[2],u=key[0],v=key[1],ppm=feas,k_kNm=pt[0],d_kNsm=pt[1],
                 Omega=y.om,sector=j+1,omega=w0,gain=h,projected=data[0],projection_error=data[-1],
                 point_low=data[0]-data[-1]))
    write(root/'old_command.csv',old_test)
    write(root/'comparison.csv',analyze(w,label))

def check_scenarios(w,label,root,feas,point):
    rows=read(root/'transfer.csv')
    s=read(root/'bands.csv')
    phase=read(root/'periodic.csv')
    trials=read(root/'trials.csv')
    active=[r for r in phase if r['accepted']=='1']
    need(len(trials)>=2 and len(trials)%2==0 and len(rows)==4*len(trials)
        and len(s)==9*len(rows)and len(active)==3*len(rows),'Counts')
    need(len({r['scan'] for r in rows})==len(rows),'Scan identifiers')
    for v in rows:
        sel=[a for a in s if a['run']==v['scan']]
        i=int(v['receiver'])
        idx=int(v['method'])-300
        trial=trials[2*(idx//4)+i]
        act=realized(point,CORNERS[idx%4],int(trial['ppm']))
        need(i in (0,1) and int(v['owner'])==2 and
             tuple(float(v[k])for k in FIELDS)==act,'Same realized setting')
        need(len(sel)==9 and {(float(a['Omega']),int(a['sector']))for a in sel}
             ==set(product(eb.SPEEDS,(1,2,3))),'Coverage across channels')
        need(all(a['route']==v['receiver']and all(a[k]==v[k]for k in FIELDS)
             and float(a['left'])==5. and float(a['right'])==9. and float(a['gap'])==0. for a in sel),'Frequency coverage')
        need(max(F(a['lo'])for a in sel)==F(v['gain_low'])and
             max(F(a['hi'])for a in sel)==F(v['gain_high'])and
             F(v['gain_low'])<=F(v['gain_high'])<F('1.000000081')*F(v['gain_low']),'Peak')
        group=[x for x in active if x['receiver']==v['receiver']and x['method']==v['method']]
        need({float(x['Omega'])for x in group}==set(eb.SPEEDS)and
             all(all(x[k]==v[k]for k in FIELDS)and
                 0<float(x['rho'])<1-float(x['mode_change'])-float(x['step_change'])for x in group),'Floquet')
        r,=[x for x in group if x['frequency_checked']=='1']
        need(all(x in r and r[x]==v[x]for x in ('Omega','omega','sector'))and
             float(v['gain_low'])-1.e-8<=float(r['point_um_N'])<=float(v['gain_high'])+1.e-8 and
             eb.close(abs(float(r['mbc_um_N'])/float(r['point_um_N'])-1.),float(r['relative_difference']))
             and float(r['relative_difference'])<=2.e-5,'Matched carriers')
    return rows,active

def metric_check(w,label,root,point,feas,reference,phase):
    controls=read(root/'interior.csv');metric=read(root/'metric.csv')
    slabs=read(root/'slabs.csv');harm=read(root/'fourier.csv')
    need((len(controls),len(metric),len(harm))==(36,24,96),'Stability count')
    tagged=[slabs,controls,metric,harm]
    command=[base(w,label),point]
    for q in tagged:
        for r in q:
            policy=int(r['policy'])
            need(policy in (0,1)and int(r['route'])in (0,1)and float(r['Omega'])in eb.SPEEDS and
                 tuple(float(r[k])for k in FIELDS)==tuple(map(float,command[policy])),'Metric command')
            if 'sector'in r:need(int(r['sector'])in (1,2,3),'Metric sector')
    def unpack(rows):return [{k:x for k,x in r.items()if k!='policy'}for r in rows]
    pilots=read(w/'channel_results'/label/'bands.csv')
    previous=read(w/'setpoint_results'/label/'periodic.csv')
    methods=[int(r['setting'])for r in read(w/'setpoint_results'/label/'requested.csv')
               if r['source_method']=='22'and r['operation']in ('offset','q4')]
    need(len(methods)==9,'Original shared tests')
    for pol,i,om in product((0,1),(0,1),eb.SPEEDS):
        def select(rows):
            return unpack([r for r in rows if int(r['policy'])==pol and int(r['route'])==i and float(r['Omega'])==om])
        for j in (1,2,3):
            def ch(rows):return [r for r in select(rows)if int(r['sector'])==j]
            a,=[r for r in pilots if int(r['route'])==i and float(r['Omega'])==om and int(r['sector'])==j
                and r['u']=='0'and r['v']=='0']
            eb.check_coverage(ch(slabs),ch(controls),float(a['omega']),float(reference))
        test=methods if pol==0 else sorted({int(r['method'])for r in phase})
        earlier=[r for r in (previous if pol==0 else phase) if r['accepted']=='1' and int(r['receiver'])==i
                 and float(r['Omega'])==om and int(r['method']) in test]
        radii=[]
        for k in eb.MODES:
            f,=[r for r in select(metric)if int(r['retained'])==k]
            eb.check_metric(f,[r for r in select(harm)if int(r['retained'])==k],earlier,test)
            radii.append(float(f['rho256']))
        need(abs(radii[0]-radii[1])<=1.e-6,'Mode refinement')
    return {(policy,i):max(F(r['increment'])for r in slabs if int(r['route'])==i and int(r['policy'])==policy)
           for policy,i in product((0,1),repeat=2)}
def check_cuts(w,label,root,den):
    checks=read(root/'derivatives.csv')
    need(len(checks)==6 and {(r['route'],r['quantity'])for r in checks}==
         set(product(('0','1'),('k','d','omega'))) and all(eb.close(abs(float(r['adjoint'])-float(r['difference'])),
              float(r['error']))and float(r['error'])<2.e-7 for r in checks),'Sensitivity')
    q=read(root/'stationary.csv');p=read(root/'search.csv');freq=read(root/'frequencies.csv')
    need(len(q)==len(p)==2 and len(freq)==4 and [v['route']for v in q]==['0','1'],'Search')
    point=rounded([q[0][k]for k in FIELDS])
    need(all(q[0][k]==q[1][k]for k in (*FIELDS,'ppm'))and all(
         abs(float(t['level'])-1)<1.e-10 and abs(float(t['slope_omega']))<1.e-8 and
         float(t['max_equation_residual'])<1.e-5 for t in q),'Stationary proposal')
    g=np.array([[float(t[x])for x in ('slope_k','slope_d')]for t in q])
    cos=(g[0]@g[1])/np.linalg.norm(g[0])/np.linalg.norm(g[1])
    need(cos<-.999999 and abs(np.linalg.det(g/np.linalg.norm(g,axis=1)[:,None]))<1.e-9,'Opposing slopes')
    a,b=endpoints(float(q[0]['ppm']))
    local=read(root/'local.csv')
    need(len(local)==6,'Local checks')
    for pos,r in enumerate(local):
        step=pos//2+1;i=pos%2
        v=p[step-1]if step<3 else q[i]
        u=freq[pos]if step<3 else q[i]
        need((int(r['step']),int(r['route']))==(step,i)and
             all(r[k]==v[k]for k in (*FIELDS,'ppm'))and all(r[k]==u[k]for k in ('omega','Omega','sector'))
             and abs(float(r['omega_local'])-float(r['omega']))<=.04 and
             eb.close(float(r['reference']),1.001*float(den[0]['low']))and
             all(eb.close(1.e6*(float(r[t])/float(r['reference'])-1),float(r[e]))for t,e in
             [('gain','at_target_ppm'),('gain_local','after_search_ppm')]),'Local response')
    covers=read(root/'domain.csv');aux=read(root/'witnesses.csv')
    n=len(covers)-2
    need(n>=0 and len(aux)==2*(n+1),'Exclusions')
    for ix,r in enumerate(covers):
        last=ix>=n
        need((int(r['complete'])==1)==last and int(r['ppm'])==b+2*min(n,ix)and
             r['method']==('mapped'if ix==n+1 else'scaled')and float(r['target'])==TARGET,'Search order')
        if last:need(float(r['minimum'])>=TARGET and abs(float(r['area'])-260000.)<1.e-6,'All-domain exclusion')
    for j,r in enumerate(aux):
        i=j%2
        need(int(r['ppm'])==b+2*(j//2) and all(r[k]==q[i][k]for k in ('route','omega','Omega','sector'))
             and (int(r['u']),int(r['v']),i)==SIGNS[i]and int(r['points'])==6
             and max(float(r[k])for k in ('iterative_res','iterative_symmetry','direct_res','direct_symmetry',
             'relative'))<1.e-10 and F(r['reference'])>=F(den[0]['high']),'Independent lower witnesses')
    return point,a,b+2*n

def analyze(w,label):
    root=w/'radius_results'/label
    parent,den,dev,tr,bands=eb.inputs(w,label)
    need(read(root/'device.csv')==dev,'Same devices')
    for x,y in zip(read(root/'geometry.csv'),read(parent/'geometry.csv'),strict=True):
        need(all(x[k]==y[k]for k in ('profile','x_m','e_m')),'Geometry')
    point,initial,out=check_cuts(w,label,root,den)
    low,high=F(den[0]['low']),F(den[0]['high'])
    trials=read(root/'trials.csv')
    feas=int(trials[-1]['ppm'])
    need(0<feas<out<=1000 and out-feas<=20,'Radius bracket')
    rows,phase=check_scenarios(w,label,root,feas,point)
    rem=metric_check(w,label,root,point,feas,low,phase)
    old=base(w,label)
    x=read(root/'old_command.csv')
    need(len(x)==2,'Counterexamples')
    for i,r in enumerate(x):
        h=realized(old,SIGNS[i],feas)
        need(int(r['ppm'])==feas and tuple(float(r[k])for k in FIELDS)==h
          and (int(r['u']),int(r['v']),int(r['route']))==SIGNS[i]and
          eb.close(float(r['point_low']),float(r['projected'])-float(r['projection_error']))and
          abs(float(r['gain'])-float(r['projected']))<=float(r['projection_error'])+1.e-10*float(r['gain']),
          'Original command comparison')
    final={}
    for j,r in enumerate(trials):
        i=j%2;k=j//2
        need(int(r['attempt'])==k and int(r['ppm'])==initial-2*k and int(r['route'])==i,'Trial sequence')
        group=[a for a in rows if int(a['receiver'])==i and (int(a['method'])-300)//4==k]
        need(len(group)==4,'Four corners')
        box={CORNERS[(int(t['method'])-300)%4]:(F(t['gain_low']),F(t['gain_high']))for t in group}
        lead,gap,hit,cap=winner(box,rem[1,i])
        need((int(r['leader_k']),int(r['leader_d']))==lead and r['gap']==disp(gap)
            and r['bound']==disp(cap)and int(r['certified'])==int(hit)
            and int(r['feasible'])==int(cap<=Q*low),'Vertex and bound')
        final[i]=box
    need(all(r['feasible']=='1'for r in trials[-2:]) and
         all(any(x['feasible']=='0'for x in trials[j:j+2])for j in range(0,len(trials)-2,2)),'Trial stopping rule')
    outrows=[]
    route_rows=read(w/'error_results'/label/'comparison.csv')
    for mode in ('separate','nominal','retuned'):
        for i in (0,1):
            if mode=='separate':
                box=known(w,label,i);inc=F(route_rows[i]['increment']);values=tuple(den[i][f]for f in FIELDS)
            elif mode=='nominal':box=previous(w,label,i);inc=rem[0,i];values=old
            else:box=final[i];inc=rem[1,i];values=point
            lead,gap,ok,cap=winner(box,inc)
            lo=box[lead][0]
            h=F(x[i]['point_low'])if mode=='nominal'else None
            outrows.append(dict(case=label,policy=mode,route=str(i),radius_ppm=str(feas if mode=='retuned'else 1000),
               k_kNm=values[0],d_kNsm=values[1],u=str(lead[0]),v=str(lead[1]),
               gap=disp(gap),four_remainders=disp(4*inc),factor=disp(gap/(4*inc)),unique=str(int(ok)),
               low=disp(lo),high=disp(cap),lower_pct=disp(100*(lo/high-1)),upper_pct=disp(100*(cap/low-1)),
               determination='pass'if cap<=low*Q else'exceeds'if lo>high*Q else'open',
               shared_feasible_ppm=str(feas),shared_excluded_ppm=str(out),
               old_at_feasible_min_pct=disp(100*(h/high-1))if h is not None else''))
    return outrows
def align(w,label):
    out=analyze(w,label)
    need(out==read(w/'radius_results'/label/'comparison.csv'),'Radius report')
    return out
def verify(w):
    align(w,'pilot')
    rows=[r for label in FORMAL for r in align(w,label)]
    need(rows==read(w/'radius_results/cases.csv'),'Pooled rectangles')
    print('Verified intervals',[(r['shared_feasible_ppm'],r['shared_excluded_ppm'])
          for r in rows[::6]],'strict vertex checks',sum(int(r['unique'])for r in rows))

if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'radius')

