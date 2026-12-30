from Records import *
from decimal import ROUND_CEILING
from fractions import Fraction
from collections import defaultdict
from itertools import product

refs=data(17,'references')
settings=data(17,'settings')
commands=data(17,'commands')
channels=read(DATA/'Channel_changes.csv')
bounds=read(DATA/'Full_square.csv')
main=data(18,'original_grid')
fine=data(18,'finer_grid')
fixed=data(18,'same_commands')
common=data(18,'common_commands')
corners=data(18,'corners')
exchange=data(18,'exchange')
rows=read(TAB/'Table_6.csv')
cap=D('0.1')
target=D('1.001')
M=D(10)**6

def maximum(items,k):return max(D(x[k]) for x in items)
def minimum(items,k):return min(D(x[k]) for x in items)
def label(lo,hi,cut):
    require(lo<=hi,'inverted bounds')
    return 'pass' if hi<=cut else 'exceeds' if lo>cut else 'open'

def verify_printed(index,load,policy,command,a,b,hi):
    require(int(b)==int(a)+1 and 0<int(a)<1000 and hi<=cap,policy)
    f=list(rows[index].values())
    require(f[1]==policy and len(f)==7,'table order')
    expect=[D(v)for v in (load,command['k_kNm'],command['d_kNsm'],a,b)]
    require([D(f[j]) for j in (0,2,3,4,5)]==expect,'command')
    require(D(f[6])==hi.quantize(D('0.000001'),rounding=ROUND_CEILING),'round outward')

def cover(w,x):
    action=x['policy']
    def get(q):return read(DATA/'Coverage'/f'{w}_{action}_{q}.csv')
    sub=get('leaves')
    doc,=get('domains')
    require(len(sub)==int(x['leaves'])==int(doc['leaves']),'count')
    require(doc['pending']=='0' and doc['excluded']=='1','coverage')
    require(doc['ppm']==x['excluded_ppm'] and x['integer_resolved']=='1','radius')
    require(max(int(r['level'])for r in sub)==int(doc['max_depth']),'levels')
    cut=D(doc['threshold'])
    require(cut==target+D(doc['guard_ppm'])/M,'guard')

    start=Fraction(0)
    for r in sorted(sub,key=lambda a:Fraction(int(a['key']),4**int(a['level']))):
        scale=4**int(r['level'])
        k=int(r['key'])
        require(start==Fraction(k,scale) and 0<=k<scale,'partition')
        start=Fraction(k+1,scale)
        require(0<=D(r['weight'])<=1 and D(r['minimum'])>cut,'local exclusion')
    low=minimum(sub,'minimum')
    require(start==1 and low==D(doc['minimum']),'coverage or minimum')
    margin=(low-target)*M
    near(margin,x['least_lower_minus_cap_ppm'],2.e-9)
    pts=get('witnesses')
    require(len(pts)==2,'witness count')
    for j in (0,1):
        r=one(pts,route=j)
        require(r['mesh']==x['PQ'[j]+'_grid']and r['ppm']==doc['ppm'],'mesh')
        require((int(r['u']),int(r['v']))==((-1,1),(1,-1))[j],'signs')
        require((float(r['Omega']),int(r['sector']))==((1.27,3),(.75,1))[j],'channel')
        for key in ('mixed','condensed'):
            near(D(r[key])/D(r['direct']),1.,3.e-11)
    groups=subset(corners,case=x['case'],policy=action)
    grids={'coarse':'C','fine':'F','joint':'CF'}[action]
    require(len(groups)==2*len(grids),'path counts')
    for grid in grids:
        scans=get(grid)
        require(len(scans)==8,'corners')
        for j in (0,1):
            r=one(groups,grid=grid,route=j)
            require(all(r[k]==x[k]for k in ('k_kNm','d_kNsm')),'command differs')
            require(r['ppm']==x['feasible_ppm'],'endpoint')
            radius=D(r['ppm'])/M
            values=subset(scans,receiver=j)
            ok={}
            for q in values:
                digits=[]
                for key in ('k_kNm','d_kNsm'):
                    z=(D(q[key])/D(x[key])-1)/radius
                    t=int(round(z))
                    require(abs(t)==1,'corner signs')
                    near(z,t,2.e-8)
                    digits.append(t)
                ok[tuple(digits)]=q
            require(len(ok)==4,'unique corners')
            q=ok.pop((int(r['u']),int(r['v'])))
            near(q['gain_high'],r['gain_high'])
            gap=D(q['gain_low'])-maximum(ok.values(),'gain_high')
            near(gap,r['gap'],5.e-9)
            require(gap>D(r['four_remainders'])>0 and r['strict']=='1','interior')
            near((D(q['gain_high'])/D(q['common_low'])-target)*M,r['upper_ppm'],3.e-8)
            require(D(r['upper_ppm'])<0,'attainment')
    safe=-maximum(groups,'upper_ppm')
    near(-safe,x['upper_minus_cap_ppm'],1.e-10)
    return dict(case=x['case'],policy=action,pass_ppm=x['feasible_ppm'],excluded_ppm=doc['ppm'],
                below_cap_ppm=safe,above_cap_ppm=margin,guard_ppm=doc['guard_ppm'],
                cells=len(sub),cover_fraction=str(start),corners=8*len(grids),
                P_mesh=x['P_grid'],Q_mesh=x['Q_grid'])

def slab_summary(i,kind):
    def get(name):return read(DATA/'Envelopes'/f'{i}_{kind}_{name}.csv')
    slabs=get('slabs')
    forms=get('metric')
    groups=defaultdict(list)
    for x in slabs:
        groups[tuple(x.get(k,'') for k in ('policy','route','Omega','sector'))].append(x)
    for blocks in groups.values():
        a=D(5)
        for r in sorted(blocks,key=lambda t:D(t['left'])):
            require(a==D(r['left'])<D(r['right']),'frequency coverage')
            a=D(r['right'])
        require(a==9,'upper endpoint')
    require(len(groups)==(36 if kind=='radius' else 18),'channels')
    require(maximum(slabs,'gamma')<1 and minimum(slabs,'schur')>0 and maximum(slabs,'h_norm')<1,'regularity')
    require(minimum(forms,'metric_low')>0 and minimum(forms,'decay')>0,'quadratic form')
    require({(x['retained'],x['additional']) for x in forms}=={('24','3'),('48','3')},'modes')
    change=max(abs(D(x['rho128'])-D(x['rho256'])) for x in forms)
    require(maximum(forms,'rho_ceiling')<1 and change<D('2.174e-11'),'stability')
    return dict(load_index=i,analysis=kind,slabs=len(slabs),bands=len(groups),forms=len(forms),
                largest_gamma=maximum(slabs,'gamma'),smallest_schur=minimum(slabs,'schur'),
                maximum_H=maximum(slabs,'h_norm'),metric_low=minimum(forms,'metric_low'),
                decay=minimum(forms,'decay'),rho_upper=maximum(forms,'rho_ceiling'),doubling=change)

def compute(j,case):
    i=case.split('load')[-1]
    load=TENSIONS[j]
    a=one(refs,case=case)
    z=subset(settings,case=case)
    require(len(z)==20,'report rows')
    for stem in ('before','after'):
        require(label(D(a[stem+'_low_pct']),D(a[stem+'_high_pct']),cap)==a[stem],stem)
    require(a['after']=='pass' and one(z,criterion='transition',operation='q1')['transition_decision']=='exceeds','rounding')
    for key in ('k_kNm','d_kNsm'):
        require(D(one(z,criterion='transition',operation='q4')[key])==D(a[key]),'refined setting')
    zz=[x for x in z if x['criterion']=='common' and x['operation']in ('offset','q4')]
    require(len(zz)==9,'nine states')
    for p,q in product([-1,0,1],repeat=2):
        x=one(zz,perturb_k_permille=p,perturb_d_permille=q)
        decision=label(D(x['common_low_pct']),D(x['common_high_pct']),cap)
        require(decision==x['common_decision']==('exceeds' if p*q==-1 else 'pass'),'signs')
    joint=one(commands,case=case,command='common',role=2,group='all')
    known=one(commands,case=case,command='known',role=2,group='all')
    require(joint['states']==known['states']=='18' and joint['cover_complete']=='1','states')
    require(D(known['high_pct'])<cap<D(joint['robust_lower_pct']),'observation')
    con=read(DATA/'Envelopes'/f'{i}_implementation_constraints.csv')
    replay,=read(DATA/'Envelopes'/f'{i}_implementation_replay.csv')
    require(D(replay['minimum'])>=D(replay['target'])>target and D(replay['area'])==260000,'replay')
    require((D(replay['minimum'])-1)*100==D(joint['robust_lower_pct']),'achieved lower bound')
    for id0,(u,v)in enumerate([(-1,1),(1,-1)]):
        x=one(con,route=id0)
        require(int(x['k_permille'])==u and int(x['d_permille'])==v,'critical sign pair')
        r=one(channels,case=case,route=id0,u=u,v=v)
        require(r['base']==r['both']==r['stiffness']==r['damping'],'adverse carrier')
    w=subset(channels,case=case)
    require(len(w)==8,'mixed differences')
    for x in w:
        changed=x['base']!=x['both']
        require(changed==(x['route']=='0'and x['u']=='1'),'switch')
        if not changed:require(D(x['switch_low_ppm'])==D(x['switch_high_ppm'])==0,'no switch')
    c0=subset(main,case=case)
    c1=subset(fine,case=case)
    c2=subset(fixed,case=case)
    require(len(c0)==6 and len(c1)==len(c2)==2,'endpoints')
    for r in c0+c1+c2:
        require(D(r['gap'])>D(r['four_remainders'])>0,'corner proof')
    vals=[D(x['gap'])/D(x['four_remainders'])for x in c0]
    orig=subset(c0,policy='nominal')
    sep=subset(c0,policy='separate')
    ret=subset(c0,policy='retuned')
    require(min(vals)>18 and maximum(orig,'lower_pct')>cap>=maximum(sep,'upper_pct'),'square')
    require(maximum(ret,'upper_pct')<cap<maximum(orig,'old_at_feasible_min_pct'),'new command')
    require(maximum(subset(bounds,case=case),'upper_pct')<cap,'independent upper')
    require(D(one(c1,route=0)['lower_pct'])>cap>D(one(c1,route=1)['upper_pct']),'transfer')
    h=one(c2,route=0)
    bnd=maximum(c2,'effective_high_pct')
    pass0,fail0=int(h['pass_ppm']),int(h['fixed_out_ppm'])
    if int(h['initial_ppm'])==fail0:failrow=one(c1,route=0)
    else:failrow=one(read(DATA/'Envelopes'/f'{i}_reserve_trials.csv'),route=0,ppm=fail0)
    require(D(failrow['lower_pct'])>cap,'fixed failure')
    verify_printed(j*4,load,'Fixed',h,pass0,fail0,bnd)
    verified=[]
    for t,(kind,label0) in enumerate([('coarse','576'),('fine','768'),('joint','Joint')],1):
        r=one(common,case=case,policy=kind)
        entry=cover(i,r)
        verify_printed(j*4+t,load,label0,r,r['feasible_ppm'],r['excluded_ppm'],cap-entry['below_cap_ppm']/10000)
        verified.append(entry)
    ca,fi,jo=(int(x['pass_ppm'])for x in verified)
    require(pass0<=jo<=min(ca,fi),'feasible-set nesting')
    prop=data(18,'proposal_'+str(j))
    item=dict(tension_kN=load,transition_before=a['before'],transition_after=a['after'],transition_upper_pct=a['after_high_pct'],
              adverse_P_upper_ppm=D(one(zz,perturb_k_permille=-1,perturb_d_permille=1)['common_high_pct'])*10000,
              adverse_Q_upper_ppm=D(one(zz,perturb_k_permille=1,perturb_d_permille=-1)['common_high_pct'])*10000,
              shared_lower_pct=joint['robust_lower_pct'],shared_upper_pct=joint['robust_upper_pct'],known_upper_pct=known['high_pct'],
              minimum_corner_factor=min(vals),stationary_mismatch_ppm=max(abs(D(r['after_search_ppm'])) for r in subset(prop,step=3)),
              initial_ppm=h['initial_ppm'],original_lower_pct=maximum(orig,'old_at_feasible_min_pct'),retuned_upper_pct=maximum(ret,'upper_pct'),
              fine_P_lower_pct=one(c1,route=0)['lower_pct'],fine_Q_upper_pct=one(c1,route=1)['upper_pct'],
              fixed_ppm=pass0,fixed_upper_pct=bnd,fixed_out_lower_pct=failrow['lower_pct'],
              grid_C=ca,grid_F=fi,joint=jo,loss_from_intersection=min(ca,fi)-jo,retuning_gain=jo-pass0)
    return item,verified

def update_test():
    require(len(exchange)==54,'fixed carriers')
    tests=[('receiver_gain_source_ref','hold_reference'),('source_gain_receiver_ref','change_reference_alone'),('receiver','receiver_check')]
    matrix=[]
    for prefix,key in tests:
        tp=tn=fp=fn=0
        for r in exchange:
            dec=label(D(r[prefix+'_ppm_lo']),D(r[prefix+'_ppm_hi']),0)
            require(dec!='open'and r[key]==('exceeds'if dec=='exceeds'else 'below or equal'),'classification')
            pos=dec=='exceeds'
            true=r['receiver_check']=='exceeds'
            tp+=int(pos and true)
            tn+=int(not pos and not true)
            fp+=int(pos and not true)
            fn+=int(not pos and true)
        matrix.append(dict(update=prefix,detected=tp,correctly_below=tn,false_positive=fp,missed=fn))
    return matrix

if __name__=='__main__':
    cv=[]
    a=[]
    for j,case in enumerate(CASES):
        row,boxes=compute(j,case)
        a.append(row)
        cv+=boxes
    sl=[slab_summary(i,k)for i in (0,100,500)for k in ('error','radius','mesh')]
    require(sum(r['slabs'] for r in sl)==7943 and sum(r['forms']for r in sl)==144,'totals')
    emit('Delivery',a)
    emit('Design_rectangle',cv)
    emit('Frequency_and_stability',sl)
    emit('Fixed_carrier_comparisons',update_test())
