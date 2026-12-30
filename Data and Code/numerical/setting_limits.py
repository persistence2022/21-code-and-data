from itertools import product
from fractions import Fraction as F
from decimal import Decimal as D
from setpoint_check import read,write,stamp,need,disp,Q,decision,FORMAL,COLUMNS
import sys,math
import numpy as np

STATES=tuple(product((-1,0,1),repeat=2))
PROOF=float(Q)+3e-10

def scale(u,v):
    return np.array([(1000+u)/1000.,(1000+v)/1000.])
def refs(w,label):
    d=w/'peak_results'/label
    R={int(r["path"]):r for r in read(d/"denominators.csv")}
    need(F(R[0]['low'])>F(R[1]['high']) and len(R)==2,label+' reference')
    return R,F(R[0]['low']),F(R[0]['high'])
def state_map(w,label):
    src=w/"setpoint_results"/label
    settings=read(src/"requested.csv")
    use={(int(x['perturb_k_permille']),int(x['perturb_d_permille'])):int(x['setting'])
            for x in settings if x['source_method']=='22' and x['operation']in ('q4','offset')}
    need(set(use)==set(STATES),'Missing error cases')
    pts={(int(x['method']),int(x['receiver'])):x for x in read(src/'transfer.csv')}
    return {(u,v,i):pts[use[u,v],i] for u,v in STATES for i in (0,1)}
def initial(case):
    lead=[(-1,1,0),(1,-1,1)]
    return lead+[k for k in sorted(case,key=lambda k:-float(case[k]['gain_low']))if k not in lead]
def nominal_points(den):
    return [(i,j,u,v,tuple(float(D(den[i][k])*D(1000+s)/1000)for s,k in zip((u,v),('k_kNm','d_kNsm'))))
               for i in (0,1) for j,(u,v)in enumerate(STATES)]
def metrics(rows,low,high):
    a=max(F(x['gain_low'])for x in rows)/high
    b=max(F(x['gain_high'])for x in rows)/low
    return dict(low_pct=disp(100*(a-1)),high_pct=disp(100*(b-1)),status=decision(a,b))

class Mapped:

    def __init__(self,point,sc,cap):
        self.point=point;self.sc=np.tile(sc,2);self.cap=cap
    def lower(self,x):
        y=x*self.sc

        y[:,2:]=np.nextafter(y[:,2:]+16*np.spacing(np.maximum(1.,abs(y[:,:2]))),np.inf)
        low,center=self.point.lower(y)
        return low/self.cap,center/self.cap

def replay(anchors,limit):

    boxes=np.array([[1000.,145.,1000.,65.]])
    lows=[];area=[];leaves=0;count=0;trials=0
    for level in range(64):
        need(len(boxes)<=1000000,'Box limit')
        count+=len(boxes);bound=np.zeros(len(boxes))
        for op in reversed(anchors):
            sel=np.flatnonzero(bound<limit)
            for start in range(0,len(sel),384):
                ix=sel[start:start+384]
                y,_=op.lower(boxes[ix])
                need(np.isfinite(y).all(),'Non-finite lower estimate')
                trials+=len(ix);bound[ix]=np.maximum(bound[ix],y)
        ok=bound>=limit
        if ok.any():
            area.append(math.fsum(4*boxes[ok,2]*boxes[ok,3]))
            lows.append(float(bound[ok].min()))
            leaves+=int(sum(ok))
        if ok.all():
            return [min(lows),math.fsum(area),leaves,level,count,trials]
        remaining=boxes[~ok].copy()
        by_k=remaining[:,2]>6.1*remaining[:,3]
        delta=np.zeros_like(remaining)
        for mask,i in ((by_k,0),(~by_k,1)):
            remaining[mask,i+2]*=.5
            delta[mask,i]=remaining[mask,i+2]
        boxes=np.concatenate((remaining+delta,remaining-delta))
    raise ArithmeticError('Independent cover did not close')

def unit():
    class Shape:
        def lower(self,x):

            g=3000-0.1*x[:,0]+.25*x[:,1]
            return g-.1*x[:,2]-.25*x[:,3],g
    for u,v in STATES:
        q=scale(u,v);box=np.array([[500.,100.,250.,13.]])
        low,_=Mapped(Shape(),q,1).lower(box)
        exact=min(3000-.1*q[0]*k+.25*q[1]*d for k,d in product((250.,750.),(87.,113.)))
        need(abs(low[0]-exact)<2e-11,"Corner scale")
    c=replay([Mapped(Shape(),scale(-1,1),1)],2700)
    need(c[1]==260000 and c[0]>2700,'Area')
    class Hinge:
        def __init__(self,s):self.s=s
        def lower(self,x):
            g=1.1+self.s*(x[:,0]-652.)/500
            return g-x[:,2]/500,g
    trial=replay([Hinge(-1),Hinge(1)],1.08)
    need(trial[2]>2 and trial[1]==260000 and 1.08<=trial[0]<=1.1,'Two affine pieces')
    print('Verified nine coordinate scalings, affine minima and full coverage of a two-piece example')

def solve(w,label):
    import peak_budget as api
    import bandcover as bc
    import limits
    from operator_check import iterative
    from model import ports_at
    src=w/'setpoint_results'/label
    phase=api.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    d=w/'implementation_results'/label
    d.mkdir(parents=True,exist_ok=True)
    obj=api.build(w/'run',w,d,phase);z=obj.rotor
    data=state_map(w,label);den,a,b=refs(w,label)
    cap=np.nextafter(float(b),np.inf)
    for i in (0,1):
        z.estimates[i]=tuple(float(den[i][key])for key in ('low','high'))
    cuts=[];used=[];audit=[];record=[];direct=[];cache={}
    def insert(key,row,source):
        u,v,i=key
        omega,om=(float(row[g])for g in ('omega','Omega'))
        j=int(row['sector'])-1;point=np.array([float(row[n])for n in ['k_kNm','d_kNsm']])
        g=(u,v,i,omega,om,j)
        if g in used:return
        y=z.system[i][om]
        k=(i,omega,om)
        if k not in cache:cache[k]=iterative(y,omega,8)
        U,res,skew,its=cache[k]
        sc=scale(u,v)
        obj0=limits.Point(y,z.sets[i],U,omega,j,1.,api.mm.rv,*sc)
        tip=ports_at(y,omega,j,z.sets[i],U,*point).gain
        gain=float(obj0.gain((point/sc)[None,:])[0])
        rel=abs(gain/tip-1)
        need(max(res,skew,rel)<1.e-10 and float(row['gain_low'])-1.e-8<=tip<=float(row['gain_high'])+1.e-8,
             label+" transferred point")
        used.append(g);cuts.append(api.mm.Anchor(obj0,cap))
        audit.append(dict(number=len(cuts),origin=source,k_permille=u,d_permille=v,route=i,omega=omega,Omega=om,
            sector=j+1,k_actual=point[0],d_actual=point[1],gain=tip,denominator=cap,
            res=res,skew=skew,relative=rel,iterations=its))
    def bound():
        ok,pos,info=api.mm.eb.cover(cuts,PROOF)
        h=dict(attempt=len(record),anchors=len(cuts),complete=int(ok),required=PROOF,
               minimum=info[0],area=info[1],leaves=info[2],depth=info[3],boxes=info[4],evaluations=info[5],
               k_kNm=None if ok else pos[0],d_kNsm=None if ok else pos[1])
        record.append(h)
        print(stamp(),label,h,flush=True)
        if ok:need(info[0]>float(Q) and abs(info[1]-260000.)<1.e-6,label+" coverage")
        return ok,pos
    keys=initial(data)
    for k in keys[:2]:insert(k,data[k],'opposite')
    done,candidate=bound()
    if not done:
        for k in keys[2:]:insert(k,data[k],'other states')
        done,candidate=bound()




    for attempt in range(8):
        if done:break
        start=len(cuts)
        for u,v,i in keys:
            r=tuple(candidate*scale(u,v))
            lo,hi,lines,sid=z.scan(i,r)
            b0=lines[0]
            add=dict(omega=b0['omega'],Omega=b0['Omega'],sector=b0['sector'],k_kNm=r[0],d_kNsm=r[1],
                     gain_low=lo,gain_high=hi)
            if lo>cap*PROOF:insert((u,v,i),add,'remaining centre '+str(attempt))
        if len(cuts)==start:break
        done,candidate=bound()
    write(d/'constraints.csv',audit);write(d/'covers.csv',record)
    if done:


        cap_hi=max(F(r['gain_high'])for r in data.values())/a
        low=PROOF;high=float(cap_hi)
        history=[]
        for step in range(1,6):
            test=(low+high)/2
            ok,pos,inf=api.mm.eb.cover(cuts,test)
            history.append(dict(step=step,target=test,complete=int(ok),minimum=inf[0],area=inf[1],
                    leaves=inf[2],depth=inf[3],boxes=inf[4],evaluations=inf[5]))
            if ok:
                need(inf[0]>=test and abs(inf[1]-260000.)<1.e-6,'Area of lower proof')
                low=test
            else:high=test
        write(d/'tightening.csv',history)
        print(stamp(),label,'Improved lower test',low,flush=True)


        mapped=[];direct_load={}
        for g,r in zip(used,audit,strict=True):
            u,v,i,omega,om,j=g
            y=z.system[i][om];k=i,omega,om
            if k not in direct_load:direct_load[k]=bc._direct(y,omega)
            U,res,skew=direct_load[k]
            raw=limits.Point(y,z.sets[i],U,omega,j,1.,api.mm.rv,1.,1.)
            sc=scale(u,v);mapped.append(Mapped(raw,sc,cap))
            pt=np.array([r['k_actual'],r['d_actual']])
            gain=float(raw.gain(pt[None,:])[0]);rel=abs(gain/r['gain']-1.)
            need(max(rel,res,skew)<1.e-10,label+" direct crosscheck")
            direct.append(dict(number=r['number'],gain=gain,relative=rel,residual=res,symmetry=skew))
            print(stamp(),label,'Direct',len(direct),rel,flush=True)
        stats=replay(mapped,low)
        need(stats[0]>float(Q)and abs(stats[1]-260000.)<1.e-6,label+' crosscheck')
        write(d/'direct.csv',direct)
        write(d/'replay.csv',[dict(target=low,**dict(zip(('minimum','area','leaves','depth','boxes','evaluations'),stats)))])
        print(stamp(),label,'Replayed',stats,flush=True)


    for i,j,u,v,point in nominal_points(den):
        need(0<=point[0]<=2000 and 80<=point[1]<=210,"Parameter bounds")
        z.register(200+j,i,i,point)
        print(stamp(),label,'Known route',i,u,v,point,flush=True)
    write(d/'transfer.csv',[dict(zip(COLUMNS,r,strict=True))for r in z.records])
    write(d/'bands.csv',z.bands)
    write(d/'device.csv',[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*api.mm.rv)for i,p in enumerate(z.sets)])
    api.periodic(z,d,1,1,obj.model.alternative)
    out=analyze(w,label)
    write(d/'comparison.csv',out)
    print(stamp(),label,'Final',len(out),'scenario groups')

def analyze(w,label):
    src=w/'setpoint_results'/label;folder=w/'implementation_results'/label
    den,lo,hi=refs(w,label)
    shared=state_map(w,label)
    for name,cols in [('geometry','profile node x_m e_m'),('device','role kc_Nm mc_kg mi_kg')]:
        for x,y in zip(read(src/(name+'.csv')),read(folder/(name+'.csv')),strict=True):
            for field in cols.split():
                need(float(x[field])==float(y[field]),name+' geometry')
    covers=read(folder/'covers.csv');cuts=read(folder/'constraints.csv')
    need(len(cuts)==int(covers[-1]['anchors']) and len(cuts)>=2,'Cut count')
    for row in cuts:
        need(max(float(row[k])for k in ['res','skew','relative'])<1.e-10,label+' cut check')
        need(F(str(row['denominator']))>=hi,label+' denominator')
    for row,flag in zip(cuts[:2],[(-1,1,0),(1,-1,1)]):
        need(tuple(int(row[t]) for t in ('k_permille','d_permille','route'))==flag,'Signs')
        expected=shared[flag]
        for key in ['omega','Omega','sector']:need(float(row[key])==float(expected[key]),'Witness')
        need(float(expected['gain_low'])-1e-8<=float(row['gain'])<=float(expected['gain_high'])+1e-8,'Peak point')
    closed=covers[-1]['complete']=='1'
    if closed:
        replay_row,=read(folder/'replay.csv')
        for r in (covers[-1],replay_row):
            need(F(r['minimum'])>Q and abs(F(r['area'])-260000)<F('1e-6') and
                 2*int(r['leaves'])-1==int(r['boxes']),"Complete design cover")
        stage=read(folder/'tightening.csv')
        need(len(stage)==5,'Five bisections')
        x=float(covers[-1]['required']);hi0=max(F(r['gain_high'])for r in shared.values())/lo
        y=float(hi0)
        for i,r in enumerate(stage,1):
            target=float(r['target'])
            need(x<target<y and (x+y)/2==target and int(r['step'])==i,label+' midpoint')
            if r['complete']=='1':
                x=target
                need(float(r['minimum'])>=x and abs(float(r['area'])-260000.)<1e-6 and
                      2*int(r['leaves'])-1==int(r['boxes']),label+' lower proof')
            else:y=target
        best=max([covers[-1]]+[v for v in stage if v['complete']=='1'],key=lambda v:float(v['minimum']))
        need(float(replay_row['target'])==x and float(replay_row['minimum'])>=x,label+' direct repeat')
        certified=min(F(best['minimum']),F(replay_row['minimum']))
        need(Q<certified<=hi0,label+' global bracket')
        direct=read(folder/'direct.csv')
        for p,q in zip(cuts,direct,strict=True):
            need(p['number']==q['number'] and abs(F(p['gain'])/F(q['gain'])-1)<F('1e-10')and
                 all(F(q[j])<F('1e-10')for j in ('residual','symmetry','relative')),label+' direct values')
    tests=read(folder/'transfer.csv');b=read(folder/'bands.csv')
    period=[r for r in read(folder/'periodic.csv')if r['accepted']=='1']
    need(len(tests)==18 and len(period)==54,label+' checks')
    need(len({r['scan']for r in tests})==len(tests) and len(b)%9==0,label+' sweeps')
    known={}
    for i,j,u,v,point in nominal_points(den):
        r,=[x for x in tests if int(x['owner'])==i and int(x['method'])==200+j]
        need(int(r['receiver'])==i and tuple(float(r[k]) for k in ('k_kNm','d_kNsm'))==point,'Implemented values')
        known[u,v,i]=r
        sub=[x for x in period if int(x['owner'])==i and int(x['method'])==200+j]
        for row in sub:
            need(int(row['receiver'])==i and all(float(row[k])==float(r[k])for k in ['k_kNm','d_kNsm']),'Period reference')
            rho,m,t=[float(row[k])for k in ['rho','mode_change','step_change']]
            need(t<=.00005 and m<=.0005 and rho+m+t<1.,'Multiplier/stability')
        need(len(sub)==3 and {float(x['Omega'])for x in sub}=={.75,1.,1.27},'Speeds')
        check,=[x for x in sub if x['frequency_checked']=='1']
        need(all(float(check[k])==float(r[k])for k in ('Omega','omega','sector')),label+' frequency')
        need(abs(F(check['mbc_um_N'])/F(check['point_um_N'])-1)<=F('2e-5')and
             F(r['gain_low'])-F('1e-8')<=F(check['point_um_N'])<=F(r['gain_high'])+F('1e-8'),'Nodal response')
        sub=[x for x in b if x['run']==r['scan']]
        need(len(sub)==9 and {(float(x['Omega']),int(x['sector'])) for x in sub}==
             set(product((.75,1.,1.27),(1,2,3))),'Channels')
        need(all(int(x['route'])==i and float(x['left'])==5 and float(x['right'])==9 and
             all(float(x[k])==float(r[k]) for k in ['k_kNm','d_kNsm']) for x in sub),'Frequency limits')
        need(abs(F(r['gain_low'])-max(F(x['lo'])for x in sub))<F('1e-8')and
             abs(F(r['gain_high'])-max(F(x['hi'])for x in sub))<F('1e-8'),'Rebuilt gain')
    items=[]
    for mode,records in [('common',shared),('known',known)]:
        for group,members in [
            ('centre',[(0,0)]),('stiffness',[(-1,0),(1,0)]),('damping',[(0,-1),(0,1)]),
            ('same',[(-1,-1),(1,1)]),('opposite',[(-1,1),(1,-1)]),('all',STATES)]:
            for i in [0,1,2]:
                keys=[(u,v,m)for u,v in members for m in (0,1)if i==2 or i==m]
                u,v,m=max(keys,key=lambda k:F(records[k]['gain_high']))
                tip=records[u,v,m]
                row=dict(case=label,command=mode,group=group,role=str(i),states=str(len(keys)),
                    control_u=str(u),control_v=str(v),control_route=str(m),Omega=tip['Omega'],omega=tip['omega'],sector=tip['sector'])
                row.update(metrics([records[k]for k in keys],lo,hi))
                row.update(cover_complete=str(int(closed)),cuts=str(len(cuts)),
                        robust_lower_pct=disp(100*(certified-1))if closed else '',
                        robust_upper_pct=disp(100*(hi0-1)) if closed else '')
                items.append(row)
    return items


def align(w,label):
    comp=analyze(w,label)
    need(read(w/'implementation_results'/label/'comparison.csv')==comp,label+' exact totals')
    return comp
def verify(w):
    align(w,'pilot')
    out=[v for name in FORMAL for v in align(w,name)]
    need(out==read(w/'implementation_results/cases.csv'),"Aggregated settings")
    print('Verified',len(out),'diagnostic rows. Joint exclusion',sum(r['cover_complete']=='1'for r in out))

if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'implementation')
