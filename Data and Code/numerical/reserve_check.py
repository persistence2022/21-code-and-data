import sys
import numpy as np
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from setpoint_check import need,read,write,stamp,disp,FORMAL,Q,COLUMNS
from radius_check import winner
from radius_search import CORNERS,SIGNS,exclusion,realized
import mesh_check as mc
from error_box import SPEEDS
DECREASE=(1,2,3,4,8,16,32,64,128,256)
INCREASE=(2,4,8,16,32,64)
COLS=COLUMNS[:8]+['common_low','common_high','excess_low_pct','excess_high_pct']+COLUMNS[12:]

def report(i,ppm,box,inc,ref):
    need(set(box)==set(CORNERS) or (i==0 and set(box)=={SIGNS[0][:2]}),'Test order')
    if len(box)==4:
        key,g,ok,y=winner(box,inc)
    else:
        key=next(iter(box));g=None;ok=False;y=box[key][1]
    x=box[key][0]
    a,b=ref
    return dict(route=str(i),ppm=str(ppm),vertices=str(len(box)),u=str(key[0]),v=str(key[1]),
         gap=disp(g)if g is not None else'',four_remainders=disp(4*inc),
         strict=str(int(ok)),level='box'if len(box)==4 else'point',
         low=disp(x),high=disp(y),lower_pct=disp(100*(x/b-1)),upper_pct=disp(100*(y/a-1)),
         decision=mc.test(x,y,a,b))
def unit():
    a=F(1000)
    box={r:(a,a)for r in CORNERS}
    s=report(0,900,box,F(2),[a,a])
    need((s['decision'],s['strict'],s['level'])==('open','0','box'),'No assumed monotonicity')
    box[1,-1]=(a+2,a+2)
    s=report(0,900,box,F(1,10),[a,a])
    need(s['strict']=='1'and s['decision']=='exceeds','Adverse vertex')
    print('Partial, inconclusive and strict tests checked',flush=True)
def inputs(w,label):
    d=w/'mesh_results'/label
    refs=read(d/'comparison.csv')
    k,first,last=mc.control(w,label)
    ref=tuple(F(refs[0][z])for z in ('reference_low','reference_high'))
    inc=[F(r['four_remainders'])/4 for r in refs]
    need(all(mc.parameters(r)==k and int(r['radius_ppm'])==first and int(r['test_ppm'])==last for r in refs),'Command')
    return d,k,first,last,ref,inc

def check_upper(z,src,root,point,last,high):
    import peak_budget as api
    from operator_check import iterative
    import limits
    tests=read(src/'domain.csv')
    if tests[0]['complete']=='1':return last
    info=[dict(q,k_permille=q['u'],d_permille=q['v'])for q in read(src/'witnesses.csv')]
    raw=[];areas=[];obs=[]
    for r in info:
        i=int(r['route']);j=int(r['sector'])-1
        y=z.system[i][float(r['Omega'])];w=float(r['omega'])
        U,res,err,it=iterative(y,w,8)
        need(max(res,err)<1.e-10,'Outer search residual')
        raw.append(limits.Point(y,z.sets[i],U,w,j,1.,api.mm.rv,1.,1.))
    for step in INCREASE:
        ok,rows,detail=exclusion(z,info,info,high,point,raw,last+step)
        areas+=rows;obs+=detail
        write(root/'domain.csv',areas);write(root/'witnesses.csv',obs)
        if ok:return last+step
    return None

def validate_points(z,dev,src,root,final,include_original=True):

    from coordinate_check import spectrum,enrich
    from model import dyn
    geo=z.rotor.geom;s=geo.s;A=s.a
    @lru_cache(maxsize=6)
    def precompute(i,om):
        K=z.model.match.sides[i].K+om**2*A['S']
        spec=spectrum(A['M'],K,48)
        P=np.column_stack((s.U[-2],s.U.T@geo.paths[i]['load'],s.U.T@s.b['H']))
        ans=[]
        for n in (24,48):
            V,T,err=enrich(spec,P,n)
            def project(B):
                C=V.T@(B@V)
                return .5*(C+C.T)
            M=project(A['M'])
            Y=dict(M=M,K=project(K),C=s.b['alpha']*M,G=project(A['G']),tip=T[:,0],a=T[:,1],H=T[:,2])
            ans.append((n,spec.res,err,Y))
        return ans
    more=[];frozen=read(src/'transfer.csv')
    for group,d,rows in [('endpoint',src,frozen),('inward',root,final)]:
        if group=='endpoint' and not include_original:continue
        periodic=[q for q in read(d/'periodic.csv')if q['accepted']==q['frequency_checked']=='1']
        for line in rows:
            r,=[q for q in periodic if q['method']==line['method']and q['receiver']==line['receiver']]
            i=int(r['receiver']);k,c=mc.parameters(r);om=float(r['Omega']);w=float(r['omega'])
            j=int(r['sector'])-1;v=float(r['point_um_N'])
            for n,res,err,Y in precompute(i,om):
                u=dyn.system(Y,om,dev[i],k,c).harmonic(w,[0,1,-1][j],3)
                ratio=A['rest']/s.b['bare']
                alt=dyn.system(dict(Y,C=Y['C']*ratio),om,dev[i],k,c).harmonic(w,[0,1,-1][j],3)
                more.append(dict(stage=group,method=r['method'],route=i,Omega=om,sector=j+1,omega=w,
                    k_kNm=k,d_kNsm=c,retained=n,residual=res,static_error=err,rotating=v,
                    nodal=float(r['mbc_um_N']),energy=u,damping_gain=alt,
                    nodal_ppm=1.e6*(float(r['mbc_um_N'])/v-1),energy_ppm=1.e6*(u/v-1),
                    damping_ppm=1.e6*(alt/u-1)))
    write(root/'enriched.csv',more)
def solve(w,label):
    import peak_budget as api
    root=w/'reserve_results'/label;root.mkdir(parents=True,exist_ok=True)
    src,pt,first,last,ref,inc=inputs(w,label)
    z,dev=mc.build(w,label,root)
    rotor=z.rotor
    for i in (0,1):rotor.estimates[i]=tuple(map(float,ref))
    stop=check_upper(rotor,src,root,pt,last,float(ref[1]))
    print(stamp(),'Exclusion',stop,flush=True)
    history=[];tr=[];ok=False
    for it,delta in enumerate(DECREASE):
        ppm=first-delta
        for i in (0,1):
            box={}
            for key in sorted(CORNERS,key=lambda x:x!=SIGNS[i][:2]):
                tag=500+4*it+CORNERS.index(key)
                before=realized(pt,key,ppm)
                rotor.register(tag,2,i,before)
                row=rotor.records[-1];row[10]=100*(row[6]/float(ref[1])-1)
                tr.append(dict(zip(COLS,row,strict=True)))
                box[key]=F(str(row[6])),F(str(row[7]))
                if not i and len(box)==1 and box[key][1]>ref[0]*Q:break
            out=report(i,ppm,box,inc[i],ref)
            history.append(out)
            print(stamp(),ppm,i,len(box),out['upper_pct'],out['decision'],flush=True)
            ok=out['decision']=='pass' and len(box)==4
            if not ok:break
        write(root/'trials.csv',history)
        if ok:break
    need(ok,'Inward endpoint open')
    write(root/'transfer.csv',tr)
    write(root/'bands.csv',rotor.bands)
    api.periodic(rotor,root,1,1,z.model.alternative)
    validate_points(z,dev,src,root,read(root/'transfer.csv')[-8:])
    write(root/'comparison.csv',analyze(w,label))

def upper(src,root,last):
    status=read(src/'domain.csv')
    if status[0]['complete']=='1':
        need(len(status)==2 and status[1]['complete']=='1','Paired exclusion')
        return last
    obs=read(root/'witnesses.csv');attempts=read(root/'domain.csv')
    valid=None
    for step in INCREASE:
        pts=[r for r in obs if int(r['ppm'])==last+step]
        area=[r for r in attempts if int(r['ppm'])==last+step]
        for x,y in zip(pts,read(src/'witnesses.csv'),strict=True):
            need(all(x[q]==y[q]for q in ('route','u','v','Omega','sector','omega','reference')) and
              max(float(x[q])for q in ('relative','iterative_res','iterative_symmetry','direct_res','direct_symmetry'))<1.e-10,'Cut')
        if area[0]['complete']=='1':
            need([r['method']for r in area]==['scaled','mapped'] and all(
                 int(r['complete'])and float(r['minimum'])>=float(r['target'])>1.001 and
                 abs(float(r['area'])-260000.)<1.e-6 for r in area),'Exclusion')
            valid=last+step
            break
    return valid

def analyze(w,label):
    import error_box as eb
    earlier=mc.align(w,label)
    src,pt,first,last,ref,inc=inputs(w,label)
    root=w/'reserve_results'/label
    for file in ['geometry','device','reassembled','spectrum']:
        need(read(root/(file+'.csv'))==read(src/(file+'.csv')),'Model transfer '+file)
    stop=upper(src,root,last)
    tr=read(root/'transfer.csv');bands=read(root/'bands.csv')
    live=[r for r in read(root/'periodic.csv')if r['accepted']=='1']
    need(len({r['scan']for r in tr})==len(tr)==len({(r['method'],r['receiver'])for r in tr}) and
          len(bands)==9*len(tr)and len(live)==3*len(tr),'Consistency')
    groups={}
    for r in tr:
        i=int(r['receiver'])
        n,j=divmod(int(r['method'])-500,4)
        need(0<=n<len(DECREASE)and i in (0,1),'Index')
        ppm=first-DECREASE[n]
        theta=realized(pt,CORNERS[j],ppm)
        a=[x for x in bands if x['run']==r['scan']]
        need(len(a)==9 and {(float(x['Omega']),int(x['sector']))for x in a}==set(product(SPEEDS,(1,2,3))) and
             all(int(x['route'])==i and mc.parameters(x)==theta and float(x['left'])==5.
                 and float(x['right'])==9. and float(x['gap'])==0. for x in a),'Carrier coverage')
        pair=max(F(x['lo'])for x in a),max(F(x['hi'])for x in a)
        need(pair==(F(r['gain_low']),F(r['gain_high'])) and 0<pair[0]<=pair[1]<F('1.000000081')*pair[0]
             and mc.parameters(r)==theta and
             tuple(float(r[k])for k in ('common_low','common_high'))==tuple(map(float,ref)),'Gains and command')
        groups.setdefault((n,i),{})[CORNERS[j]]=pair
        state=[x for x in live if int(x['receiver'])==i and x['method']==r['method']]
        need({float(x['Omega'])for x in state}==set(SPEEDS)and
              all(mc.parameters(x)==theta and 0<float(x['rho'])<1-float(x['mode_change'])-float(x['step_change'])for x in state),'Floquet')
        s,=[x for x in state if x['frequency_checked']=='1']
        need(all(s[k]==r[k]for k in ('omega','Omega','sector'))and
             float(r['gain_low'])-1.e-8<=float(s['point_um_N'])<=float(r['gain_high'])+1.e-8 and
             eb.close(abs(float(s['mbc_um_N'])/float(s['point_um_N'])-1.),float(s['relative_difference']))
             and float(s['relative_difference'])<=2.e-5,'Matched response')
    hist=[];done=False
    for n,delta in enumerate(DECREASE):
        ppm=first-delta
        for i in (0,1):
            group=groups[n,i]
            if i==0:need((len(group)==1)==(group[SIGNS[0][:2]][1]>ref[0]*Q),'Pruning')
            row=report(i,ppm,group,inc[i],ref)
            hist.append(row)
            done=row['decision']=='pass' and len(group)==4
            if not done:break
        if done:break
    need(done and len(hist)==len(groups) and hist==read(root/'trials.csv'),'Trials')
    highest=first-delta

    bad={int(r['ppm']) for r in hist if r['decision']=='exceeds'}
    if any(r['determination']=='exceeds'for r in earlier):bad.add(first)
    if stop is not None:bad.add(stop)
    fixed=min(bad)if bad else None
    need((fixed is None or fixed>highest) and (stop is None or stop>highest),'Nesting')
    energy=read(root/'enriched.csv')
    need(len(energy)==32,'Projection count')
    for kind,file,records in [('endpoint',src,read(src/'transfer.csv')),('inward',root,tr[-8:])]:
        ph=[r for r in read(file/'periodic.csv') if r['accepted']==r['frequency_checked']=='1']
        for a in records:
            i=a['receiver'];tag=a['method']
            p,=[r for r in ph if r['receiver']==i and r['method']==tag]
            subset=[r for r in energy if r['stage']==kind and r['route']==i and r['method']==tag]
            need({int(r['retained'])for r in subset}=={24,48},'Matched subspace sizes')
            for r in subset:
                v=float(p['point_um_N']);u=float(p['mbc_um_N']);g=float(r['energy'])
                need(all(r[k]==p[k]for k in ('k_kNm','d_kNsm','Omega','sector','omega'))and
                     float(r['nodal'])==u and float(r['rotating'])==v and
                     eb.close(float(r['nodal_ppm']),1.e6*(u/v-1.))and
                     eb.close(float(r['energy_ppm']),1.e6*(g/v-1.))and
                     eb.close(float(r['damping_ppm']),1.e6*(float(r['damping_gain'])/g-1.)) and
                     max(float(r['residual']),float(r['static_error']))<1.e-10,'Projection')
    return [dict(case=label,route=str(i),k_kNm=str(pt[0]),d_kNsm=str(pt[1]),initial_ppm=str(first),
             reduction_ppm=str(delta),pass_ppm=str(highest),fixed_out_ppm=str(fixed)if fixed else'',
             domain_out_ppm=str(stop)if stop else'',u=t['u'],v=t['v'],unique=t['strict'],
             gain_low=t['low'],gain_high=t['high'],lower_pct=t['lower_pct'],upper_pct=t['upper_pct'],
             vertices=str(len(tr)),scans_checked=str(len(live)),ambiguous=str(sum(r['decision']=='open'for r in hist)))
            for i,t in enumerate(hist[-2:])]
def align(w,label):
    out=analyze(w,label)
    need(out==read(w/'reserve_results'/label/'comparison.csv'),'Allowance report')
    return out
def verify(w):
    align(w,'pilot')
    rows=[r for label in FORMAL for r in align(w,label)]
    need(rows==read(w/'reserve_results/cases.csv'),'Allowance cases')
    print('Allowances',[(r['pass_ppm'],r['fixed_out_ppm'],r['domain_out_ppm'])for r in rows[::2]])
if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'reserve')

