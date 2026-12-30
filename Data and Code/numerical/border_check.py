from reserve_check import (F,sys,read,write,need,Q,stamp,FORMAL,disp,mc,CORNERS,
                           COLS,product,SPEEDS,inputs,validate_points,realized,winner)
import numpy as np
def intersect(a,b):
    q=max(a[0],b[0]),min(a[1],b[1])
    need(0<q[0]<=q[1],'Disjoint valid bounds')
    return q
def unit():
    need(intersect((1,3),(2,5))==(2,3),'Intervals')
    need(intersect((1,3),(3,4))==(3,3),'Contact')
    try:intersect((1,2),(3,4))
    except ValueError:pass
    else:raise ArithmeticError('Disjoint intervals accepted')
    print('Reference intersection and inconsistency detection checked',flush=True)
def select(w,label):
    source=w/'reserve_results'/label
    trials=read(source/'trials.csv')
    uncertain=[t for t in trials if t['decision']=='open']
    need(len(uncertain)<=1,'Unexpected earlier results')
    chosen=uncertain[0]if uncertain else trials[-2]
    need(chosen['route']=='0' and (uncertain or chosen['decision']=='pass'),'Control path')
    return source,int(chosen['ppm']),chosen
def solve(w,label):
    import peak_budget as api
    root=w/'border_results'/label;root.mkdir(parents=True,exist_ok=True)
    fine,pt,original,stop,ref,inc=inputs(w,label)
    src,ppm,old=select(w,label)
    z,dev=mc.build(w,label,root)
    rotor=z.rotor
    seed=mc.parameters(read(fine/'optimum.csv')[0])
    rotor.tol=2.e-8;rotor.cut_tol=8.e-8
    rotor.bound(0,seed)
    mc.export_reference(rotor,root)
    fresh=read(root/'optimum.csv')[0]
    narrow=intersect(ref,(F(fresh['lower']),F(fresh['upper'])))
    print(stamp(),'Refined reference',list(map(float,narrow)),ppm,flush=True)
    for i in (0,1):
        rotor.estimates[i]=tuple(map(float,narrow))
        for idx,key in enumerate(CORNERS):
            rotor.register(600+idx,2,i,realized(pt,key,ppm))
            row=rotor.records[-1];row[10]=100*(row[6]/float(narrow[1])-1)
        print(stamp(),'Checked all four vertices',i,flush=True)
    write(root/'bands.csv',rotor.bands)
    write(root/'transfer.csv',[dict(zip(COLS,r,strict=True))for r in rotor.records])
    api.periodic(rotor,root,1,1,z.model.alternative)


    validate_points(z,dev,fine,root,read(root/'transfer.csv'),include_original=False)
    write(root/'comparison.csv',analyze(w,label))

def analyze(w,label):
    import error_box as eb
    import reserve_check
    prior=reserve_check.align(w,label)
    fine,pt,original,stop,ref,inc=inputs(w,label)
    src,ppm,old=select(w,label)
    root=w/'border_results'/label
    for file in ['geometry','device','reassembled','spectrum']:
        need(read(root/(file+'.csv'))==read(fine/(file+'.csv')),'Frozen model '+file)
    opt,=read(root/'optimum.csv');last=read(root/'boxes.csv')[-1]
    need(last['final']=='1'and opt['owner']=='0' and
         all(opt[k]==last[k]for k in ['lower','upper','area'])and
         abs(float(last['area'])-260000.)<1.e-6 and float(last['lower'])>=float(last['threshold'])and
         float(last['tolerance'])<=6.4e-7 and
         abs(float(last['upper'])/(1+float(last['tolerance']))-float(last['threshold']))<1.e-11,'Reference cover')
    low,high=intersect(ref,(F(opt['lower']),F(opt['upper'])))
    witness=read(root/'witness_points.csv')
    need(len(witness)==int(last['anchors'])==len(read(root/'iterations.csv')) and
        all(int(x['route'])==0 and max(float(x['residual']),float(x['symmetry']))<1.e-10 and
        float(x['lower'])-1.e-8<=float(x['complete'])<=float(x['upper'])+1.e-8 for x in witness),'Anchors')
    before=read(src/'transfer.csv')
    refined=read(root/'transfer.csv')
    bands=read(root/'bands.csv')
    phase=[r for r in read(root/'periodic.csv')if r['accepted']=='1']
    energy=read(root/'enriched.csv')
    need(len(refined)==len({x['scan']for x in refined})==8 and len(phase)==24 and len(energy)==16,'Row counts')
    need(len(bands)==9*len({r['run']for r in bands}),'Scan counts')
    def values(sid,i,theta):
        sel=[x for x in bands if x['run']==sid]
        need(len(sel)==9 and {(float(x['Omega']),int(x['sector']))for x in sel}==set(product(SPEEDS,(1,2,3))) and
             all(int(x['route'])==i and mc.parameters(x)==theta and float(x['left'])==5.
                 and float(x['right'])==9. and float(x['gap'])==0. for x in sel),'Frequency range')
        return max(F(x['lo'])for x in sel),max(F(x['hi'])for x in sel)
    selected=next(r for r in bands if mc.parameters(r)==mc.parameters(opt)and r['route']=='0')
    upper=values(selected['run'],0,mc.parameters(opt))[1]
    need(abs(float(upper-F(opt['upper'])))<1.e-10,'Reference peak')
    out=[];repeats=0
    for i in (0,1):
        box={}
        for j,key in enumerate(CORNERS):
            theta=realized(pt,key,ppm)
            r,=[x for x in refined if int(x['receiver'])==i and int(x['method'])==600+j]
            need(mc.parameters(r)==theta and float(low)==float(r['common_low']) and
                  float(high)==float(r['common_high']),'Printed command and reference')
            p=values(r['scan'],i,theta)
            need(p==(F(r['gain_low']),F(r['gain_high'])) and 0<p[0]<=p[1]<p[0]*F('1.000000021'),'Peak width')
            shared=[x for x in before if int(x['receiver'])==i and mc.parameters(x)==theta]
            need(len(shared)<=1,'Duplicate transfer')
            for q in shared:
                p=intersect(p,(F(q['gain_low']),F(q['gain_high'])))
                repeats+=1
            box[key]=p
            def same(y):return y['method']==r['method']
            a=[x for x in phase if same(x)and int(x['receiver'])==i]
            need(len(a)==3 and {float(x['Omega'])for x in a}==set(SPEEDS)and
                 all(mc.parameters(x)==theta and 0<float(x['rho'])<1-float(x['mode_change'])-float(x['step_change'])for x in a),'Multiplier')
            x,=[x for x in a if x['frequency_checked']=='1']
            need(all(x[k]==r[k]for k in ('omega','Omega','sector'))and
                 float(r['gain_low'])-1.e-8<=float(x['point_um_N'])<=float(r['gain_high'])+1.e-8 and
                 eb.close(abs(float(x['mbc_um_N'])/float(x['point_um_N'])-1.),float(x['relative_difference']))
                 and float(x['relative_difference'])<=2.e-5,'Second formulation')
            tests=[q for q in energy if same(q)and int(q['route'])==i]
            need({int(q['retained'])for q in tests}=={24,48},'Projection sizes')
            for q in tests:
                need(all(q[k]==x[k]for k in ('omega','Omega','sector','k_kNm','d_kNsm'))and
                      float(q['rotating'])==float(x['point_um_N'])and float(q['nodal'])==float(x['mbc_um_N'])and
                      eb.close(float(q['energy_ppm']),1.e6*(float(q['energy'])/float(q['rotating'])-1.))and
                      max(float(q['residual']),float(q['static_error']))<1.e-10,'Projected comparison')
        lead,gap,ok,cap=winner(box,inc[i])
        lo=box[lead][0]
        out.append(dict(case=label,route=str(i),k_kNm=str(pt[0]),d_kNsm=str(pt[1]),initial_ppm=str(original),
               ppm=str(ppm),u=str(lead[0]),v=str(lead[1]),strict=str(int(ok)),gap=disp(gap),four_remainders=disp(4*inc[i]),
               coarse_reference_low=disp(ref[0]),coarse_reference_high=disp(ref[1]),
               reference_low=disp(low),reference_high=disp(high),
               earlier_P_low_pct=old['lower_pct'],earlier_P_high_pct=old['upper_pct'],earlier_P=old['decision'],
               low=disp(lo),high=disp(cap),lower_pct=disp(100*(lo/high-1)),upper_pct=disp(100*(cap/low-1)),
               decision=mc.test(lo,cap,low,high)))
    decisions={v['decision']for v in out}
    left=int(prior[0]['pass_ppm']);right=int(prior[0]['fixed_out_ppm'])
    if decisions=={'pass'}:left=max(ppm,left)
    if 'exceeds'in decisions:right=min(ppm,right)
    need(repeats==int(old['vertices'])*(2 if old['level']=='box'else 1)and
         left<right and left<=original,'Nested test')
    for i,r in enumerate(out):
        r.update(pass_ppm=str(left),fixed_out_ppm=str(right),domain_out_ppm=prior[i]['domain_out_ppm'],
                 effective_high_pct=r['upper_pct']if ppm==left else prior[i]['upper_pct'],rechecks=str(repeats))
    return out
def align(w,label):
    out=analyze(w,label)
    need(out==read(w/'border_results'/label/'comparison.csv'),'Integer report')
    return out
def verify(w):
    align(w,'pilot')
    rows=[r for label in FORMAL for r in align(w,label)]
    need(rows==read(w/'border_results/cases.csv'),'Refinement cases')
    print('Integer radii',[(r['ppm'],r['earlier_P'],r['decision'],r['pass_ppm'],r['fixed_out_ppm'])for r in rows[::2]])
if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'border')

