from itertools import product
from fractions import Fraction as F
import numpy as np
import csv,sys,math,collections
from cross_grid import (PAIRS,GRIDS,Q,cfg,inputs,need,read,write,intersect,rownum,limits_at,parameters,
                     disp,mc,cc,rounded,realized,enclosure,winner,decide,CORNERS,SIGNS,GUARD,TARGET,
                     candidates,FORMAL,LABELS,stamp)
from error_box import SPEEDS,MODES,check_metric,check_coverage
def num(r,key):return float(r[key])
def neq(x,y,r=1.e-12,t=2.e-14):return not math.isclose(float(x),float(y),rel_tol=r,abs_tol=t)
def tagged(arr,k):
    vals=collections.defaultdict(list)
    for z in arr:vals[z[k]].append(z)
    return vals
def bands(t,pt,i,tol):
    need(len(t)==9 and {(float(x['Omega']),int(x['sector']))for x in t}==set(product(SPEEDS,(1,2,3))),'Nine bands')
    for a in t:
        need(int(a['route'])==i and parameters(a)==pt and rownum(a,'left','right','gap')==(5,9,0),'Fixed band inputs')
        need(5<float(a['omega'])<9 and 0<float(a['lo'])<=float(a['hi']) and
             int(a['evals'])==2*int(a['intervals'])-16 and 0<int(a['depth'])<=26,'Band branches')
    x,y=(max(F(a[q])for a in t)for q in ('lo','hi'))
    need(0<x<=y and float(y/x)-1<=tol+1.e-12,'Joint band enclosure')
    return x,y
def reference(w,label,g,p):
    base,old,seed,qhi=inputs(w,label,g)
    for stem in ('geometry','reassembled','device','spectrum','length_checks'):
        need(read(p/(stem+'.csv'))==read(base/(stem+'.csv')),'Source match '+stem)
    proj=read(p/'projection.csv')
    need(len(proj)==6 and {(int(r['route']),float(r['Omega']))for r in proj}==set(product(range(2),SPEEDS)),'Projection index')
    need(all((int(a['order']),int(a['refined']))==(6,8) and max(float(a[k])for k in ('port_defect','gram'))<1.e-10
             and 0<float(a['tail_mass'])<1 for a in proj),'Projection residuals')
    r,=read(p/'reference.csv')
    opt,=read(p/'optimum.csv')
    box=read(p/'boxes.csv')[-1]
    ref=intersect(old,limits_at(opt))
    need(rownum(r,'old_low','old_high')==old and rownum(r,'fresh_low','fresh_high')==limits_at(opt) and
         limits_at(r)==ref and qhi==F(r['Q_upper'])<ref[0] and not neq((ref[1]/ref[0]-1)*10**6,r['width_ppm']),'Intersect references')
    need(box['owner']==opt['owner']=='0'and box['final']=='1'and limits_at(opt)==limits_at(box)
         and abs(float(box['area'])-260000.)<=1.e-6 and float(box['lower'])>=float(box['threshold']) and
         not neq(float(box['threshold'])*(1+float(box['tolerance'])),float(box['upper'])) and
         float(box['tolerance'])<=8*float(r['reference_tolerance'])+1.e-16,'Reference domain')
    b=tagged(read(p/'reference_bands.csv'),'run')
    scanned={}
    for group in b.values():
        p0=parameters(group[0])
        scanned[p0]=bands(group,p0,0,float(r['peak_tolerance']))
    need(parameters(opt)in scanned and not neq(min(a[1]for a in scanned.values()),opt['upper'])and
         not neq(scanned[parameters(opt)][1],opt['upper']),'Nominal peak witness')
    witnesses=read(p/'witness_points.csv')
    need(len(witnesses)==int(box['anchors'])==int(opt['anchors'])==len(read(p/'iterations.csv'))and
         all(int(z['route'])==0 and max(float(z[k])for k in ['residual','symmetry'])<1.e-10 and
             float(z['lower'])-1.e-8<=float(z['complete'])<=float(z['upper'])+1.e-8 for z in witnesses),'Nominal anchors')
    return ref
def exclusion(p,policy,refs):
    prop=read(p/'proposal.csv')
    pair=PAIRS[policy];grad=[];x=prop[0]
    for i,(g,r,key)in enumerate(zip(pair,prop,SIGNS,strict=True)):
        ref=refs[g]
        need(g==r['grid']and (int(r['u']),int(r['v']),int(r['route']))==key and
             not neq(r['center_cap'],sum(ref)*Q/2)and 5<float(r['omega'])<9 and
             abs(float(r['nearby_max'])-float(r['omega']))<1.e-5 and
             abs(float(r['level'])-1)<1.e-10 and abs(float(r['slope_omega']))<1.e-7 and
             float(r['residual'])<1.e-5 and 400<float(r['ppm'])<999 and
             r['ppm']==x['ppm']and parameters(x)==parameters(r),'Two-path stationarity')
        grad.append([float(r[k])for k in ('slope_k','slope_d')])
    need(float(np.dot(*grad))<0. and abs(float(np.linalg.det(grad)))<1.e-13,'Opposed command derivatives')
    a=read(p/'adjoint.csv')
    need(len(a)==6 and {(int(q['route']),q['quantity'])for q in a}==set(product(range(2),('k','d','omega')))
         and all(abs(float(v['adjoint'])-float(v['difference']))<2.e-7 and not neq(abs(float(v['adjoint'])-float(v['difference'])),v['error'])for v in a),'Derivative check')
    path=read(p/'domains.csv')
    final=path[-1];right=int(final['ppm'])
    need([int(q['ppm'])for q in path]==list(range(math.ceil(float(x['ppm'])),right+1))
         and all((q['excluded']=='1')==(j==len(path)-1)==(q['pending']=='0') and
                 not neq(q['threshold'],TARGET)and not neq(q['guard_ppm'],GUARD*1.e6)
                 for j,q in enumerate(path)),'All exclusion attempts')
    details=read(p/'witnesses.csv')
    need(len(details)==2*len(path),'Witness count')
    for j,r in enumerate(details):
        i=j%2;g=pair[i]
        need(r['mesh']==g and int(r['route'])==i and parameters(r)==parameters(x) and
             int(r['ppm'])==int(path[j//2]['ppm'])and int(r['point_count'])==7 and
             all(float(r[k])==float(prop[i][k])for k in ['Omega','sector','omega','u','v'])and
             float(r['reference'])==float(refs[g][1]),'Mesh-specific normalization')
        need(max(float(r[k])for k in ('relative_error','direct_res','symmetry','coupled_res','free_res',
                                   'reciprocity','energy_error','mass_error'))<1.e-10 and
             max(abs(float(r[a])/float(r['direct'])-1)for a in ['mixed','condensed'])<1.e-10,'Matrix agreement')
    records=read(p/'leaves.csv')
    need(int(final['leaves'])==len(records) and min(float(t['minimum'])for t in records)==float(final['minimum'])>=TARGET,'Global cut')
    ids=[]
    for r in records:
        d,k=int(r['level']),int(r['key'])
        need(0<=d<=18 and 0<=k<4**d,'Level and leaf')
        ids.append(dict(level=d,key=k))
        need(0<=float(r['weight'])<=1 and 0<=float(r['single'])<=float(r['minimum'])+5.e-14<=
                  float(r['centre'])+5.e-13,'Leaf support')
    need(cc.check_partition(ids)==int(final['max_depth']),'Domain partition')
    return right
def remainder(w,label,g,d,pt,rho):
    base=inputs(w,label,g)[0];old=mc.control(w,label)[0]
    r,=read(d/'parent.csv')
    reach=enclosure(pt,rho,old)
    used=max(reach)<=1000
    center=old if used else pt
    where=base if used else d
    need(int(r['reused'])==int(used)and tuple(disp(a)for a in reach)==(r['old_k_ppm'],r['old_d_ppm'])
         and tuple(disp(a)for a in enclosure(pt,rho,center))==(r['k_ppm'],r['d_ppm'])
         and max(rownum(r,'k_ppm','d_ppm'))<=1000 and
         tuple(map(float,center))==(float(r['parent_k']),float(r['parent_d'])),'Translated error box')
    def file(stem):
        s=[q for q in read(where/(stem+'.csv'))if q.get('policy','1')=='1']
        need(all(parameters(t)==tuple(map(float,center))for t in s),'Constant outer command')
        return s
    slabs=file('slabs');values=file('interior');met=file('metric');coefs=file('fourier')
    need((len(values),len(met),len(coefs))==(18,12,48),'Continuous controls')
    def pick(t,a,b,k,v):return [r0 for r0 in t if int(r0['route'])==a and float(r0['Omega'])==b and int(r0[k])==v]
    for i,om in product((0,1),SPEEDS):
        for j in (1,2,3):
            s=pick(slabs,i,om,'sector',j);vs=pick(values,i,om,'sector',j)
            check_coverage(s,vs,float(vs[0]['omega']),float(inputs(w,label,g)[1][1])+1.e-4)
        for n in MODES:
            a,=pick(met,i,om,'retained',n)
            check_metric(a,pick(coefs,i,om,'retained',n),[],())
    b=[max(F(t['increment'])for t in slabs if int(t['route'])==i)for i in range(2)]
    need(b==list(rownum(r,'increment_P','increment_Q')),'Common interpolation remainder')
    return b,met
def decision(w,label,g,folder,refs,trial,prop):
    ref=refs[g];pt=parameters(trial);rho=int(trial['ppm'])
    inc,met=remainder(w,label,g,folder,pt,rho)
    t=read(folder/'transfer.csv');points=read(folder/'points.csv')
    freq=tagged(read(folder/'bands.csv'),'run')
    require=need
    require(len(t)==len(points)==len(freq)==8 and
            list(freq)==[r['scan']for r in t]==[q['run']for q in points],'Response groups')
    rows=read(folder/'decision.csv')
    require(len(rows)==2,'Two routes')
    for i,d in enumerate(rows):
        box={}
        for j,key in enumerate(CORNERS):
            r=t[4*i+j];s=points[4*i+j]
            theta=realized(pt,key,rho)
            need(parameters(r)==theta and int(r['receiver'])==i and
                 rownum(r,'common_low','common_high')==ref,'Receiver and realized setting')
            f=freq[r['scan']]
            x,y=bands(f,theta,i,1.e-8)
            need((x,y)==rownum(r,'gain_low','gain_high')==rownum(s,'lower','upper')and
                 (f[0]['omega'],f[0]['Omega'],f[0]['sector'])==(r['omega'],r['Omega'],r['sector'])and
                 F(f[0]['lo'])==x and 0<F(s['prior_low'])<=x and 0<F(s['residual']) and
                 not neq(float(s['point'])-float(s['residual']),s['prior_low']) and
                 (int(prop[i]['sector']),float(prop[i]['Omega']))==(int(s['sector']),float(s['Omega']))
                 and 5<float(s['omega'])<9 and
                 int(s['screened_evals'])==sum(int(z['evals'])for z in f),'Attained lower bound')
            test=('joint' not in folder.parts and trial['attempt']=='0' and key==SIGNS[i][:2])
            need(int(s['checked'])==int(test),'Optimized control')
            if test:
                a,b=rownum(s,'original_lower','original_upper')
                need(max(a,x)<=min(b,y)and decide(a,b,ref)[2]==decide(x,y,ref)[2],'Reordered peak inequality')
            box[key]=x,y
        lead,gap,strict,upper=winner(box,inc[i])
        x,y,side=decide(box[lead][0],upper,ref)
        need(len(d)>0 and d['grid']==g and int(d['route'])==i and int(d['ppm'])==rho and parameters(d)==pt and
             (int(d['u']),int(d['v']))==lead and int(d['strict'])==int(strict)and
             rownum(d,'gap','four_remainders','gain_low','gain_high')==(gap,4*inc[i],box[lead][0],upper)and
             (d['lower_ppm'],d['upper_ppm'],d['decision'])==(disp(x),disp(y),side),'Corner gap, excess and decision')
    return t,rows,points,met
def periodic(p,all_rows,metrics):
    need(read(p/'checks/transfer.csv')==all_rows and read(p/'device.csv')==read(p/'checks/device.csv'),'Period inputs')
    keep=tagged([r for r in read(p/'checks/periodic.csv')if r['accepted']=='1'],'method')
    more=tagged(read(p/'checks/enriched.csv'),'method')
    need(len(keep)==len(all_rows)==len(more),'One periodic group per row')
    for d in all_rows:
        name=d['method'];i=int(d['receiver'])
        a=keep[name]
        need(len(a)==3 and {float(r['Omega'])for r in a}==set(SPEEDS),'Rotor speeds')
        for r in a:
            caps=[float(v['rho_ceiling'])for v in metrics[name]if int(v['route'])==i and
                  float(v['Omega'])==float(r['Omega'])and v['retained']==r['retained']]
            need(len(caps)==1 and parameters(d)==parameters(r)and r['receiver']==d['receiver']and
                 0<float(r['rho'])<caps[0]<1 and float(r['rho'])+float(r['step_change'])+float(r['mode_change'])<1,'Period limit')
        peak,=[r for r in a if r['frequency_checked']=='1']
        gain=float(peak['point_um_N'])
        need((peak['omega'],peak['sector'],peak['Omega'])==(d['omega'],d['sector'],d['Omega']) and
             float(d['gain_low'])-1.e-8<=gain<=float(d['gain_high'])+1.e-8,'Carrier match')
        b=more[name]
        need(len(b)==2 and {int(r['retained'])for r in b}==set(MODES),'Energy basis')
        for z in b:
            need(parameters(z)==parameters(d)and int(z['route'])==i and float(z['rotating'])==gain and
                 all(float(z[k])==float(d[k])for k in ('omega','sector','Omega'))and
                 max(float(z[k])for k in ('residual','static_error'))<1.e-8 and
                 abs(float(z['energy'])/gain-1)<1.e-10 and not neq(float(z['energy_ppm']),1.e6*(float(z['energy'])/gain-1)),'Matched-frequency energy basis')
def review(w,root,label):
    folder=root/label
    refs={g:reference(w,label,g,folder/g)for g in GRIDS}
    rows={g:[]for g in GRIDS};limits={g:{}for g in GRIDS};summary=[];gain=[];cost=[]
    for policy,pair in PAIRS.items():
        f=folder/policy
        right=exclusion(f,policy,refs)
        prop=read(f/'proposal.csv');tries=read(f/'trials.csv')
        need(1<=len(tries)<=6 and tries[-1]['decision']=='pass'and all(a['decision']!='pass'for a in tries[:-1]),'First full success')
        for j,(t,(pt,rho,name))in enumerate(zip(tries,candidates(prop))):
            need(int(t['attempt'])==j and (t['k_kNm'],t['d_kNsm'])==pt and int(t['ppm'])==rho and t['rule']==name,'Design sequence')
            levels=[]
            for g in sorted(set(pair)):
                v,decision_rows,points,metric=decision(w,label,g,f/('test'+str(j))/g,refs,t,prop)
                rows[g].extend(v)
                for a in v:limits[g][a['method']]=metric
                for s in points:
                    if s['checked']=='1':
                        cost.append(dict(case=label,policy=policy,**s))
                levels+=decision_rows
            side='fail'if any(d['decision']=='fail'for d in levels)else 'pass'if all(d['decision']=='pass'for d in levels)else 'open'
            need(t['decision']==side and
                 rownum(t,'worst_low','worst_high')==tuple(max(F(d[k])for d in levels)for k in ('lower_ppm','upper_ppm')),'All-receiver decision')
        need(j+1==len(tries)and rho<right,'Integer bracket')
        fixed=read(w/'border_results'/label/'comparison.csv')[0]
        old=int(fixed['pass_ppm'])
        dom=read(f/'domains.csv')[-1]
        summary.append(dict(case=label,policy=policy,P_grid=pair[0],Q_grid=pair[1],fixed=old,k_kNm=t['k_kNm'],d_kNsm=t['d_kNsm'],
                candidate_ppm=prop[0]['ppm'],feasible_ppm=rho,excluded_ppm=right,integer_resolved=int(right-rho==1),
                upper_minus_cap_ppm=t['worst_high'],least_lower_minus_cap_ppm=disp(10**6*(F(dom['minimum'])-Q)),
                min_guard_ppm=dom['guard_ppm'],leaves=dom['leaves'],depth=dom['max_depth'],attempts=len(tries)))
        gain.extend(dict(case=label,policy=policy,**z)for z in levels)
    for g in GRIDS:periodic(folder/g,rows[g],limits[g])
    s={r['policy']:r for r in summary}
    need(s['joint']['feasible_ppm']<min(s[t]['excluded_ppm']for t in ('coarse','fine')),'Infeasible subset relation')
    print('Brackets',label,[(r['policy'],r['feasible_ppm'],r['excluded_ppm'])for r in summary],flush=True)
    return summary,gain,cost
def assemble(w,out,save=False):
    data=[review(w,out,label)for label in LABELS]
    for stem,records in zip(('comparison','corners','optimization'),zip(*data,strict=True),strict=True):
        table=[v for seq in records for v in seq]
        f=out/(stem+'.csv')
        if save:write(f,table)
        need(read(f)==[{k:str(v)for k,v in t.items()}for t in table],'Derived values '+stem)
def support(w,root,label):
    path=root/label
    data=tagged(read(path/'support.csv'),'policy')
    need(set(data)==set(PAIRS),'Reconstructed partitions')
    for name,actual in data.items():
        records=read(path/name/'leaves.csv')
        for y,a in zip(records,actual,strict=True):
            need(all(y[k]==a[k]for k in ['level','key','weight'])and label==a['case'],'Recomputed leaf identity')
            need(abs(float(y['minimum'])-float(a['combined']))<1.e-10 and
                 abs(float(y['single'])-float(a['larger_single']))<1.e-10 and float(a['combined'])>=TARGET and
                 not neq(a['support_difference'],abs(float(a['combined'])-float(y['minimum']))) and
                 all(0<=float(a[k])<1.e-10 for k in ['support_difference','centre_difference','contraction_difference']),'Independent bounds')
    field=read(path/'section.csv');roots=read(path/'zeros.csv')
    p=path/'joint'
    proposal=read(p/'proposal.csv')
    a=read(p/'trials.csv')[-1];b=read(p/'domains.csv')[-1]
    need(len(field)==964 and len(roots)==4,'Section samples')
    for j,((r,i),z) in enumerate(zip(product([a,b],[0,1]),roots,strict=True)):
        g=PAIRS['joint'][i]
        v=field[j*241:(j+1)*241]
        need(z['case']==label and z['grid']==g and int(z['route'])==i and z['ppm']==r['ppm'] and
             rownum(z,'k_print','d_print')==rownum(a,'k_kNm','d_kNsm') and
             all(float(z[k])==float(proposal[i][k])for k in ('omega','sector','Omega','u','v')) and
             F(z['reference'])==F(read(path/g/'reference.csv')[0]['upper']),'Slice conditions')
        need(all(all(q[k]==z[k]for k in z if k not in ('crossing_Nm','residual_ppm')) for q in v),'Same cut')
        u=np.array([float(q['offset_Nm'])for q in v]);y=np.array([float(q['excess_ppm'])for q in v])
        sign=-1 if i==0 else 1
        need(np.max(abs(u-np.arange(-120,121)/100))<1.e-14 and np.all(np.diff(y)*sign>0),'Cut order')
        t=float(z['crossing_Nm'])
        need(abs(float(z['residual_ppm']))<1.e-7 and abs(float(np.interp(t,u,y)))<5.e-6,'Zero crossing')
    return sum(len(q)for q in data.values())
def confirm(w,root):
    assemble(w,root)
    n=sum(support(w,root,l)for l in LABELS)
    print('Fixed-weight reconstructions and line samples',n,4*964)

