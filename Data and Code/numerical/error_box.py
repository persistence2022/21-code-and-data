from fractions import Fraction as F
from itertools import product
from math import isfinite,isclose,pi,exp
import sys
from setpoint_check import need,read,write,stamp,disp,FORMAL

SPEEDS=(.75,1.,1.27)
MODES=(24,48)
VERTICES=(200,202,206,208)

def unit():
    import error_metric,error_gain
    error_gain.unit()
    error_metric.unit()
def inputs(w,label):
    parent=w/'implementation_results'/label
    d=read(w/'peak_results'/label/'denominators.csv')
    need([r['path'] for r in d]==['0','1']and F(d[0]['low'])>F(d[1]['high']),'Path order')
    dev=read(parent/'device.csv')
    need([r['role']for r in dev]==['0','1'],'Device order')
    tr=read(parent/'transfer.csv')
    need(len(tr)==18,'Prior states')
    return parent,d,dev,tr,read(parent/'bands.csv')
def prior(i,d,tr,bands):
    selected=[r for r in tr if int(r['owner'])==i]
    need(sorted(int(r['method'])for r in selected)==list(range(200,209)),'All nine states')
    for r in selected:
        u,v=divmod(int(r['method'])-200,3)
        need(int(r['receiver'])==i,'Route-specific fixed command')
        for k,j in [('k_kNm',u),('d_kNsm',v)]:
            need(isclose(float(r[k]),float(d[i][k])*(1+.001*(j-1)),rel_tol=2.e-15),'Corner settings')
    corners=[r for r in selected if int(r['method']) in VERTICES]
    v={r['scan']:r for r in corners}
    sub=[r for r in bands if r['run']in v]
    need(len(v)==4 and len(sub)==36,'Coverage at four vertices')
    for a in sub:
        need(int(a['route'])==i and all(a[k]==v[a['run']][k]for k in ('k_kNm','d_kNsm')),'State map')
        need(float(a['left'])==5. and float(a['right'])==9. and float(a['gap'])==0.,'Frequency support')
    need(max(F(x['hi'])for x in sub)==max(F(x['gain_high'])for x in corners),'Vertex ceiling')
    return corners,sub
def pick(bands,om,j):
    rows=[r for r in bands if float(r['Omega'])==om and int(r['sector'])==j]
    need(len(rows)==4 and len({x['run']for x in rows})==4,'Four vertices for every channel')
    return float(max(rows,key=lambda r:F(r['lo']))['omega'])

def solve(w,label):
    import peak_budget as api
    import limits,error_gain as g,error_metric as m
    root=w/'error_results'/label
    root.mkdir(parents=True,exist_ok=True)
    spec=api.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    z=api.build(w/'run',w,root,spec)
    parent,den,dev,tr,bands=inputs(w,label)
    rows=[];control=[];quadratic=[];harmonics=[]
    allowance=float(den[0]['low'])*g.REFINE_PPM*1.e-6
    for i in (0,1):
        k,d=(float(den[i][a])for a in ('k_kNm','d_kNsm'))
        _,sub=prior(i,den,tr,bands)
        p=z.rotor.sets[i]
        need(float(dev[i]['kc_Nm'])==p.kc,'Device units')
        for om in SPEEDS:
            y=z.rotor.system[i][om]
            key=dict(route=i,Omega=om,k_kNm=k,d_kNsm=d)
            for j in range(1,4):
                s=limits.System(y,p,1.,api.mm.rv,k,d,j-1)
                slabs=g.cover(s,k,d,p.kc,allowance)
                rows.extend(dict(**key,sector=j,**r)for r in slabs)
                omega=pick(sub,om,j)
                cover=next(r for r in slabs if r['left']<=omega<=r['right'])
                check=g.interior(y,p,s,k,d,omega,j,cover)
                control.append(dict(**key,sector=j,**check))
            for keep in MODES:
                r,coefs=m.solve(z,i,om,k,d,dev[i],keep)
                quadratic.append(dict(**key,**r))
                harmonics.extend(dict(**key,retained=keep,**t)for t in coefs)
            print(stamp(),label,i,om,'slabs to date',len(rows),'last metric margin',r['metric_low'],flush=True)
    write(root/'slabs.csv',rows)
    write(root/'interior.csv',control)
    write(root/'metric.csv',quadratic)
    write(root/'fourier.csv',harmonics)
    write(root/'comparison.csv',analyze(w,label))

def close(x,y):
    return isclose(x,y,rel_tol=1.e-12,abs_tol=1.e-14)
def check_metric(q,details,prior_values,methods=tuple(range(200,209))):
    t={k:float(x)for k,x in q.items()}
    need(all(map(isfinite,t.values())),'Finite metric')
    need(t['additional']==3 and t['dim']==2*(3*(t['retained']+4)+1),'Space dimensions')
    need(t['metric_low']>0 and close(t['metric_low'],t['lam_min']-t['harmonic'])
        and close(t['metric_high'],t['lam_max']+t['harmonic'])and t['metric_low']<=t['metric_high'],'Metric margin')
    need({(int(x['u']),int(x['v']))for x in details}==set(product((-1,1),repeat=2)) and len(details)==4,'Endpoint signs')
    for r in details:
        need(close(float(r['decay']),float(r['constant'])-float(r['first'])-float(r['second']))
             and min(float(r[c])for c in ('first','second','phase_error'))>=0,'Fourier decomposition')
    need(0<t['decay']==min(float(x['decay'])for x in details) and
       t['phase_error']==max(float(x['phase_error'])for x in details)<1.e-6 and
       t['frozen_min']==min(float(x['frozen_phase_zero'])for x in details),'Dissipation')
    need(max(t['lyapunov_residual'],t['sylvester_residual'])<1.e-4 and
       t['affine_error']<1.e-9 and t['static_error']<1.e-8,'Quadratic residuals')
    need((t['u_inside'],t['v_inside'])==(.37,-.19),'Interior multiplier setting')
    cap=exp(-pi*t['decay']/(t['Omega']*t['metric_high']))
    need(close(cap,t['rho_ceiling'])and 0<t['rho256']<cap<1 and abs(t['rho128']-t['rho256'])<=1.e-6,'Full revolution')
    if t['retained']==24:
        need(sorted(int(r['method'])for r in prior_values)==sorted(methods)
             and all(0<float(x['rho'])<cap and int(x['retained'])==24 for x in prior_values),'Prior period checks')
def check_coverage(rows,control,omega,reference):
    need(len(rows)>=16 and len(control)==1,'Missing channel')
    need(float(rows[0]['left'])==5. and float(rows[-1]['right'])==9.
         and all(x['right']==y['left']for x,y in zip(rows,rows[1:])),'Carrier gaps')
    for row in rows:
        r={k:float(x)for k,x in row.items()}
        need(all(map(isfinite,r.values()))and 0<=int(row['depth'])<=24 and
            r['right']-r['left']==.25/2**int(row['depth']),'Slab length')
        a=r['h_norm']
        need(0<a<1 and 0<r['gamma']<.95 and r['schur']>0 and 0<r['input_norm']<=r['z_norm']
             and 0<=r['tail_h']+r['high_h']<=a and 0<=r['tail_z']+r['high_z']<=r['z_norm']
             and 0<=r['tail_z']+r['high_input']<=r['input_norm'],'Transfer margins')
        need(close(r['increment'],1.e6*a*r['z_norm']*r['input_norm']/(1-a)**3)
             and 0<r['increment']<=1.5e-6*reference,'Remainder')
    t={k:float(x)for k,x in control[0].items()}
    l=next(r for r in rows if float(r['left'])<=omega<=float(r['right']))
    need(all(map(isfinite,t.values())) and (t['u'],t['v'],t['omega'])==(.37,-.19,omega)
        and t['bound']==float(l['increment']),'Interior state')
    need(0<=t['actual_remainder']<=t['bound']+1.e-10 and t['iterated_gain']<=t['corner_gain']+t['actual_remainder']+1.e-10
         and abs(t['iterated_gain']-t['projected'])<=t['projected_error']+1.e-10*t['iterated_gain']
         and max(t['diagonal'],t['symmetry'],t['residual'])<1.e-9,'Interior response')
def analyze(w,label):
    root=w/'error_results'/label
    parent,den,dev,tr,bands=inputs(w,label)
    for a,b in zip(read(root/'geometry.csv'),read(parent/'geometry.csv'),strict=True):
        need(all(float(a[k])==float(b[k])for k in ('profile','x_m','e_m')),'Same paths')
    low=F(den[0]['low']);high=F(den[0]['high'])
    joint,=[r for r in read(parent/'comparison.csv')if r['command']=='known'and r['group']=='all'and r['role']=='2']
    need(joint['cover_complete']=='1'and joint['cuts']=='2','Shared lower bound')
    lower=F(joint['robust_lower_pct'])
    phases=read(parent/'periodic.csv')
    slabs=read(root/'slabs.csv');check=read(root/'interior.csv')
    metric=read(root/'metric.csv');harm=read(root/'fourier.csv')
    need((len(check),len(metric),len(harm))==(18,12,48),'Counts')
    for row in [*metric,*harm,*slabs,*check]:
        need(row['route']in ('0','1')and float(row['Omega'])in SPEEDS and
          all(float(row[k])==float(den[int(row['route'])][k]) for k in ('k_kNm','d_kNsm')),'Nominal command')
    need(all(int(x['sector'])in (1,2,3) for x in [*slabs,*check]),'Sector grid')
    out=[]
    for i in (0,1):
        corners,sub=prior(i,den,tr,bands)
        def route(xs):return [r for r in xs if int(r['route'])==i]
        for om in SPEEDS:
            def same(xs):return [r for r in route(xs)if float(r['Omega'])==om]
            old=[r for r in phases if int(r['receiver'])==i and float(r['Omega'])==om and r['accepted']=='1']
            for j in range(1,4):
                def ch(xs):return [r for r in same(xs)if int(r['sector'])==j]
                check_coverage(ch(slabs),ch(check),pick(sub,om,j),float(low))
            for keep in MODES:
                def mode(xs):return [r for r in same(xs)if int(r['retained'])==keep]
                q,=mode(metric)
                check_metric(q,mode(harm),old)
            rates={int(r['retained']):float(r['rho256'])for r in same(metric)}
            need(abs(rates[48]-rates[24])<=1.e-6,'Mode sensitivity')
        vertex=max(F(x['gain_high'])for x in corners)
        witness=max(F(x['gain_low'])for x in corners)
        inc=max(F(x['increment'])for x in route(slabs))
        need(max(F(x['corner_gain'])for x in route(check))<=vertex+F('1e-8'),'Vertex response')
        ceiling=vertex+inc;cost=100*(ceiling/low-1)
        out.append(dict(case=label,route=str(i),k_kNm=den[i]['k_kNm'],d_kNsm=den[i]['d_kNsm'],
            reference_low=disp(low),reference_high=disp(high),vertex_low=disp(witness),vertex_high=disp(vertex),
            increment=disp(inc),increment_ppm=disp(1_000_000*inc/low),ceiling=disp(ceiling),
            upper_pct=disp(cost),shared_lower_pct=disp(lower),separation_ppm=disp(10_000*(lower-cost)),
            slabs=str(len(route(slabs))),metric_low=str(min(float(x['metric_low'])for x in route(metric))),
            decay=str(min(float(x['decay'])for x in route(metric))),
            rho_ceiling=str(max(float(x['rho_ceiling'])for x in route(metric))),
            state='pass'if cost<=F(1,10)<lower else 'open'))
    return out
def align(w,label):
    out=analyze(w,label)
    need(out==read(w/'error_results'/label/'comparison.csv'),'Combined ceilings')
    return out
def verify(w):
    align(w,'pilot')
    out=[r for m in FORMAL for r in align(w,m)]
    need(out==read(w/'error_results/cases.csv'),'Pooled error rectangles')
    print('Checked 54 channels, 36 periodic metrics, 144 corners and',sum(int(x['slabs'])for x in out),
          'carrier slabs. Decisions',[r['state']for r in out])
if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'error')


