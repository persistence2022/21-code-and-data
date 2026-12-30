from setpoint_check import read,write,stamp,need,disp,FORMAL,decision,ratios
from setting_limits import Mapped,replay
from fractions import Fraction as F
import numpy as np
import sys

THRESHOLDS=(F('0.0000005'),F('0.0000008'))
def target(upper,t):
    return float(np.nextafter(float(upper/(1+t)),np.inf))
def unit():
    for x in (F('137.452'),F('136.943')):
        p,q=[target(x,t)for t in THRESHOLDS]
        need(x>p>q>x/F('1.000001'),'Ordered bounds')
        for t in THRESHOLDS:need(F(target(x,t))>x/(1+t),'Rounding')
    p=(F(2002),F(2002))
    q=(F(1800),F(1800))
    left=(F(1998),F(2001))
    right=(F(1600),F(1600))
    need(decision(*ratios(p,q,left,right,F(1,2)))=='open','Before')
    need(decision(*ratios(p,q,(F(2000),left[1]),right,F(1,2)))=='pass','After')
    print('Checked precision targets, monotonicity and endpoint test')

def path_dir(w,label):
    return w/'balance_results'/label.replace('load','T') if label in FORMAL[1:]else w/'peak_results'/label

def solve(w,label):
    import peak_budget as api
    import bandcover as bc
    import limits
    from operator_check import iterative
    from model import ports_at
    root=w/'sharpen_results'/label
    root.mkdir(parents=True,exist_ok=True)
    old=w/'peak_results'/label
    plan=api.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    z=api.build(w/'run',w,root,plan).rotor
    refs=read(old/'denominators.csv')
    src=path_dir(w,label)
    archive=read(src/'bands.csv')
    entries=[];log=[];checks=[]
    for r in refs:
        i=int(r['path']);hi=F(r['high']);lo=F(r['low'])
        z.estimates[i]=float(lo),float(hi)
        base=tuple(float(r[m])for m in ('k_kNm','d_kNsm'))
        bands=[v for v in archive if int(v['route'])==i and
               tuple(float(v[m]) for m in ('k_kNm','d_kNsm'))==base]
        need(len(bands)==9 and abs(max(float(v['hi'])for v in bands)-float(hi))<1e-8,'Existing optimum')
        g0=len(entries)
        used=set();cuts=[];cached={};active=[]
        def add(point,sweeps,source,near):
            for v in sorted(sweeps,key=lambda q:-float(q['lo'])):
                if float(v['lo'])<float(hi)*near:continue
                om,omega=float(v['Omega']),float(v['omega'])
                j=int(v['sector'])-1
                if (om,omega,j)in used:continue
                used.add((om,omega,j))
                y=z.system[i][om]
                if (om,omega)not in cached:cached[om,omega]=iterative(y,omega,8)
                U,res,skew,n=cached[om,omega]
                op=limits.Point(y,z.sets[i],U,omega,j,1.,api.mm.rv,1.,1.)
                tip=ports_at(y,omega,j,z.sets[i],U,*point).gain
                g=float(op.gain(np.array([point]))[0])
                rel=abs(g/tip-1.)
                need(max(res,skew,rel)<1.e-10 and float(v['lo'])-1.e-8<=tip<=float(v['hi'])+1.e-8,
                    label+" gain")
                cuts.append(api.mm.Anchor(op,1.))
                active.append((om,omega,j))
                entries.append(dict(route=i,number=len(cuts),source=source,Omega=om,omega=omega,sector=j+1,
                    k_kNm=point[0],d_kNsm=point[1],lo=v['lo'],hi=v['hi'],gain=g,
                    residual=res,symmetry=skew,relative=rel,iterations=n))
        add(base,bands,'original',.998)
        for t in THRESHOLDS:
            level=target(hi,t)
            for step in range(7):
                done,pt,info=api.mm.eb.cover(cuts,level)
                row=dict(route=i,relative_gap=disp(t),step=step,cuts=len(cuts),value=level,complete=int(done),
                         k_kNm=''if done else float(pt[0]),d_kNsm=''if done else float(pt[1]),
                         **dict(zip(('minimum','area','leaves','depth','boxes','evaluations'),info)))
                log.append(row)
                print(stamp(),label,'Target',row,flush=True)
                if done:
                    need(info[0]>=level and abs(info[1]-260000)<1.e-6,'Area')
                    break
                if step==6:break
                pt=tuple(map(float,pt))
                x,y,lines,sid=z.scan(i,pt)
                if x<=level:break
                count=len(cuts)
                add(pt,lines,'remaining',.998)
                if count==len(cuts):break
            if not done:continue
            mapped=[]
            direct={}
            for h,(om,omega,j)in enumerate(active):
                y=z.system[i][om]
                if (om,omega)not in direct:direct[om,omega]=bc._direct(y,omega)
                U,res,skew=direct[om,omega]
                op=limits.Point(y,z.sets[i],U,omega,j,1.,api.mm.rv,1.,1.)
                mapped.append(Mapped(op,np.ones(2),1.))
                row=entries[g0+h]
                gain=float(op.gain(np.array([[row['k_kNm'],row['d_kNsm']]]))[0])
                rel=abs(gain/row['gain']-1)
                need(max(res,skew,rel)<1.e-10,'Independent pointwise check')
                row.update(direct=gain,difference=rel,direct_residual=res,direct_symmetry=skew)
            info=replay(mapped,level)
            need(info[0]>=level and abs(info[1]-260000)<1.e-6,'Replay area')
            checks.append(dict(route=i,level=level,
                        **dict(zip(('minimum','area','leaves','depth','boxes','evaluations'),info))))
            print(stamp(),label,'Second partition',i,info,flush=True)
            break
        if not done:
            for row in entries[g0:]:row.update(direct='',difference='',direct_residual='',direct_symmetry='')
    write(root/'constraints.csv',entries)
    write(root/'covers.csv',log)
    if checks:write(root/'replay.csv',checks)
    elif (root/'replay.csv').exists():raise RuntimeError('Select a clean working directory')
    out=analyze(w,label)
    write(root/'comparison.csv',out)
    print(stamp(),label,'Four places',out[0]['before'],out[0]['after'],flush=True)

def analyze(w,label):
    dest=w/'sharpen_results'/label
    old=w/'peak_results'/label
    for a,b in zip(read(old/'geometry.csv'),read(dest/'geometry.csv'),strict=True):
        for k in ('profile','x_m','e_m'):need(float(a[k])==float(b[k]),label+' geometry')
    den=read(old/'denominators.csv')
    source,=[r for r in read(w/'setpoint_results'/label/'comparison.csv')if
             r['source_method']=='23'and r['operation']=='q4']
    share=F(source['feasible_share'])
    p,q=[tuple(F(source[c+'_'+k])for k in ('low','high'))for c in ('P','Q')]
    before=[(F(x['low']),F(x['high']))for x in den]
    after=[];result=dict(case=label,share=disp(share),k_kNm=source['k_kNm'],d_kNsm=source['d_kNsm'])
    for i,ax in enumerate(('P','Q')):
        need(int(den[i]['path'])==i,label+' reference order')
        lo,hi=before[i]
        ops=[x for x in read(dest/'constraints.csv')if int(x['route'])==i]
        log=[x for x in read(dest/'covers.csv')if int(x['route'])==i]
        passed=log[-1]['complete']=='1'
        need(len(ops)==int(log[-1]['cuts'])and all(r['complete']=='0'for r in log[:-1]),label+' point count')
        need(len(set((r['Omega'],r['omega'],r['sector'])for r in ops))==len(ops),label+' repeated point')
        t=0
        for n,r in enumerate(log):
            if n and r['step']=='0':t+=1
            need(F(r['relative_gap'])==THRESHOLDS[t]and target(hi,THRESHOLDS[t])==float(r['value']),'Tolerance')
            need(1<=int(r['cuts'])<=len(ops) and r['complete']in ('0','1'),'Cover flags')
        need(passed or t==1,'Both attempts')
        for k,r in enumerate(ops,1):
            need(int(r['number'])==k and float(r['lo'])-1.e-8<=float(r['gain'])<=float(r['hi'])+1.e-8,'Point')
            need(all(abs(float(r[a]))<1.e-10 for a in ('residual','symmetry','relative')),'Iteration')
            need(.75<=float(r['Omega'])<=1.27 and 5<=float(r['omega'])<=9 and int(r['sector'])in (1,2,3),'Channel')
            if passed:
                need(all(abs(float(r[a]))<1.e-10 for a in ('difference','direct_residual','direct_symmetry'))
                     and abs(F(r['direct'])/F(r['gain'])-1)<F('1.e-10'),'Direct solve')
        floor=lo
        if passed:
            c,=[x for x in read(dest/'replay.csv')if int(x['route'])==i]
            need(float(c['level'])==float(log[-1]['value']),'Matched lower target')
            for v in (c,log[-1]):
                need(2*int(v['leaves'])-1==int(v['boxes'])and abs(F(v['area'])-260000)<F('1e-6')
                     and F(v['minimum'])>=F(c['level']),'Coverage')

            floor=max(lo,hi/(1+THRESHOLDS[t]))
        need(lo<=floor<hi,'Interval')
        after.append((floor,hi))
        result[ax+'_previous']=disp(lo);result[ax+'_revised']=disp(floor);result[ax+'_high']=disp(hi)
        result[ax+'_cuts']=str(len(ops));result[ax+'_improved']=str(int(floor>lo))
    for name,ref in [('before',before),('after',after)]:
        a,b=ratios(p,q,*ref,share)
        result[name]=decision(a,b)
        result[name+'_low_pct']=disp(100*(a-1));result[name+'_high_pct']=disp(100*(b-1))
    for key in ('_decision','_low_pct','_high_pct'):
        need(source['transition'+key]==result['before'+(''if key=='_decision'else key)],label+' initial bracket')
    need(result['before_low_pct']==result['after_low_pct'] and
         F(result['after_high_pct'])<=F(result['before_high_pct']),label+' nesting')
    return [result]

def align(w,label):
    comp=analyze(w,label)
    need(read(w/'sharpen_results'/label/'comparison.csv')==comp,label+' exact totals')
    return comp
def verify(w):
    align(w,'pilot')
    out=[v for name in FORMAL for v in align(w,name)]
    need(out==read(w/'sharpen_results/cases.csv'),"Aggregated settings")
    print('Reference checks',len(out),'cases',[(x['before'],x['after'])for x in out])

if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'sharpen')
