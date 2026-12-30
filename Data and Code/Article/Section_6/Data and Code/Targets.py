from Records import *
from fractions import Fraction
from decimal import ROUND_FLOOR, ROUND_CEILING

def probability_free_ratio(f):
    r=Fraction(f)
    return D(r.numerator)/D(r.denominator)

def model():
    results=[]
    cuts=[]
    table=data(14,'limits')
    cases=data(14,'scenarios')
    selected=read(DATA/'Decision_bounds.csv')
    for a in data(14,'sources'):
        n=a['branch']
        L=D(a['low_ratio'])
        U=probability_free_ratio(a['upper_fraction'])
        B=probability_free_ratio(a['own_fraction'])
        require(L<=U and B>=1,'Normalized ratios')
        gain=((L/B).sqrt()-1)/((L/B).sqrt()+1)
        for row in subset(table,branch=n):
            tau=D(row['target_pct'])/100
            T=1+tau
            decision='excluded' if L>T else 'feasible' if U<=T else 'open'
            require(decision==row['common_at_zero'],'Nominal decision')
            dc=(L-T)/(L+T) if L>T else (T-U)/(T+U) if U<=T else None
            db=(T-B)/(T+B)
            if dc is not None:near(100*dc,row['common_cut_pct'],1.e-15)
            if db>=0:near(100*db,row['own_cut_pct'],1.e-15)
            if n=='anchor_results/locked/refined':
                cuts.append(dict(criterion_pct=100*tau,action=decision,
                    inequality='<' if L>T else '<=',joint_boundary_pct=dc*100,
                    saving_strict_pct=gain*100,individual_closed_pct=db*100))
        for row in subset(cases,branch=n):
            e=D(row['setting_error_pct'])/100
            k=(1+e)/(1-e)
            ub=U*k
            lb=max(D(1),L/k)
            own=B*k
            for v,label in [(ub,'retained_common_upper_pct'),(lb,'common_min_lower_pct'),(own,'retained_own_upper_pct')]:
                near((v-1)*100,row[label],1.e-13)
            near((lb-own)*100,row['signed_gain_floor_pp'],1.e-13)
            t=1+D(row['target_pct'])/100
            require(('excluded' if lb>t else 'feasible' if ub<=t else 'open')==row['common'],'Common status')
            require(('feasible' if own<=t else 'open')==row['own'],'Separate status')
            if n=='anchor_results/locked/refined' and t in (D('1.001'),D('1.0025')):
                results.append(dict(criterion_pct=row['target_pct'],model_error_pct=e*100,joint_lower_pct=(lb-1)*100,
                   joint_upper_pct=(ub-1)*100,individual_upper_pct=(own-1)*100,saving_lower_pp=(lb-own)*100,common=row['common']))
    emit('Gain_margins',cuts)
    emit('Perturbation',results)
    require(len(table)==204 and len(cases)==1836,'Model checks')
    near(cuts[0]['saving_strict_pct'],one(selected,source='anchor_results/locked/refined')['positive_saving_strict_limit_pct'])
    for id in ('0760','0770'):
        r=one(selected,source='focus/n576_a'+id)
        L,U,T=D(r['lower']),D(r['retained_common']),D('1.001')
        q=(L-T)/(L+T) if L>T else (T-U)/(T+U)
        near(100*q,r['common_error_limit_pct'],1.e-14)
        print('Boundary in ppm',id,q*1000000)

def rematch():
    cases=data(15,'cases')
    guide=data(15,'guides')
    comp=data(15,'contrasts')
    y=[]
    out=[]
    for r in cases:
        near(max(D(r[x+'_touch']) for x in ['beta','Caa','Cta']),r['touch'],1.e-17)
        require(D(r['joint_lo'])<=D(r['joint_hi']),'Lower and upper')
    for u in [100,500]:
        def item(g,t,n=576):
            return one(cases,n_el=n,H=10 if n==768 else 8,shape_micro=g,micro=t)
        origin,held,moved,matched,fine=item(0,0),item(0,u),item(u,0),item(u,u),item(u,u,768)
        t=D(held['tension_N'])
        observed=read(DATA/f'reassembled_{u}.csv')
        fitted=read(DATA/f'observations_{u}.csv')
        geo=read(DATA/f'geometry_{u}.csv')
        old=data(15,'newton_'+str(u))[0]
        for field in ['beta','Caa','Cta']:
            a,b=[D(q[field])for q in observed]
            near(abs(a-b)/(a+b),matched[field+'_touch'],5.e-18)
            for fitted_row,assembled in zip(fitted,observed,strict=True):
                require(abs(D(fitted_row[field])/D(assembled[field])-1)<D('1e-11'),'Reassembly')
        shifts=[]
        for j,k in enumerate('PQ'):
            cable=subset(geo,profile=j)
            vs=[]
            for q0,q1 in zip(cable,cable[1:]):
                dx=D(q1['x_m'])-D(q0['x_m'])
                dh=D(q1['e_m'])-D(q0['e_m'])
                vs.append(dh/(dh*dh+dx*dx).sqrt())
            for i in range(1,7):
                force=(vs[i]-vs[i-1])*t
                row=one(guide,n_el=576,micro=u,node=i)
                near(force,row[k+'_N'],2.e-8)
                if 2<=i<=5:
                    b=D(old['height_m'])+D('1.2')*D(old['u'+str(i-1)])*(1-2*j)
                    shifts.append(abs(D(cable[i]['e_m'])-b)*1000)
        g5=one(guide,n_el=576,micro=u,node=5)
        require(D(g5['P_N'])<0<D(g5['Q_N']),'Transverse reaction')
        require(D(matched['joint_lo'])>D('.1') and D(fine['joint_lo'])>D('.1'),'Joint criterion')
        for later,earlier,kind in [(held,origin,'force_initial'),(matched,held,'offsets_loaded'),(matched,origin,'combined')]:
            p=one(comp,micro=u,metric='joint',contrast=kind)
            lo=D(later['joint_lo'])-D(earlier['joint_hi'])
            hi=D(later['joint_hi'])-D(earlier['joint_lo'])
            near(lo,p['lo'])
            near(hi,p['hi'])
            out.append(dict(tension_kN=t/1000,step=kind,lower_ppm=lo*10000,upper_ppm=hi*10000))
        z=data(15,'transfer_'+str(u))
        keep=subset(z,method=1)
        for field,tag in [('loss_low_pct','retained_lo'),('loss_high_pct','retained_hi')]:
            near(max(D(q[field])for q in keep),matched[tag])
        y.append(dict(tension_kN=t/1000,maximum_move_mm=max(shifts),initial_contact_ppm=D(held['touch'])*1000000,
            fitted_contact_ppm=D(matched['touch'])*1000000,transferred_contact_ppm=D(fine['touch'])*1000000,
            own_lower_pct=matched['joint_lo'],own_upper_pct=matched['joint_hi'],retained_lower_pct=matched['retained_lo'],
            retained_upper_pct=matched['retained_hi'],force_P_kN=D(g5['P_N'])/1000,force_Q_kN=D(g5['Q_N'])/1000))
    emit('Rematched_paths',y)
    emit('Incremental_changes',out)

def cap():
    t=D('1.001')
    x=data(16,'comparison')
    require(all(D(r['P_low'])>D(r['Q_high'])and D(r['P_raw_high_pct'])<=D('.1') for r in x),'Larger optimum')
    flips=[r for r in x if D(r['individual_low_pct'])>D('.1')]
    require(len(flips)==15 and [int(r['amplitude_mm']) for r in flips if r['group']=='amplitude']==[900,1050,1200],'Contrasting decisions')
    decisions=[]
    for r,a in zip(data(16,'summary'),read(DATA/'Gain_factors.csv'),strict=True):
        require(r['micro']==a['micro'],'Pairing')
        mh,ml,qh,ql=[D(a[k]) for k in ('P_high','P_low','Q_high','Q_low')]
        left,right=D(r['share_low']),D(r['share_high'])
        allowance_lo=t*left*(ml-qh)
        allowance_hi=t*right*(mh-ql)
        near(allowance_lo,a['delta_Q_low'])
        near(allowance_hi,a['delta_Q_high'])
        require(D(r['absolute_high_pct'])<D('.1')<D(r['individual_low_pct']),'Target choice')
        x0,x1,x2,x3=[D(a[k])for k in ('switch_left_feasible','switch_left_excluded','switch_right_excluded','switch_right_feasible')]
        require(1<x0<x1<D('1.0025')<x2<x3<D('1.005'),'Relative gain calibration')
        decisions.append(dict(tension_kN=TENSIONS[len(decisions)],share_excluded_pct=left*100,share_feasible_pct=right*100,
                  extra_lower_um_N=allowance_lo,extra_upper_um_N=allowance_hi,scale_left_feasible=x0,
                  scale_left_excluded=x1,scale_right_excluded=x2,scale_right_feasible=x3))
    emit('Common_share',decisions)
    p=data(16,'transfer_0')
    d=[]
    for m in range(20,25):
        a,b=[one(p,method=m,receiver=j) for j in range(2)]
        individual=[100*(D(x['gain_high'])/D(x['best_lo'])-1)for x in (a,b)]
        for j,o in enumerate((a,b)):near(individual[j],o['loss_high_pct'])
        common=100*(max(D(x['gain_high'])for x in (a,b))/D(a['best_lo'])-1)
        d.append(dict(setting=['individual cap','half share','common cap','first feasible endpoint','P optimum'][m-20],
                   excess_P_pct=individual[0],excess_Q_pct=individual[1],maximum_own_pct=max(individual),common_upper_pct=common))
    emit('Applied_settings',d)

if __name__=='__main__':
    model()
    rematch()
    cap()
