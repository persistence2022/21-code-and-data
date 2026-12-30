from pathlib import Path
from collections import defaultdict
from itertools import product
import math,csv,sys,hashlib
import numpy as np
from review_checks import require_file,table,check,close,val,digest
from decision_window import triples,F,window
from balance_jobs import name,PLAN,PILOT
ROOT=Path(__file__).resolve().parent
beta=.021262533924445978

def eq(a,b,tag='',atol=1e-12,rtol=1e-10):
    check(math.isclose(float(a),float(b),rel_tol=rtol,abs_tol=atol),(tag,a,b))
def vec(data,k):
    return np.array([float(t[k])for t in data])
def read_pair(d,n,h,m):
    geom=require_file(d,'geometry',16)
    p,q=geom[:8],geom[8:]
    x=vec(p,'x_m')
    check(np.all(np.diff(x)>0)and np.all(x==vec(q,'x_m')),'fixed stations')
    for j in (0,7):
        for k in ('e_m','fx','fy','M_m'):eq(p[j][k],q[j][k],k,1e-11,0.)
    ep=vec(p,'e_m');em=vec(q,'e_m')
    eq(np.linalg.norm(ep-em),2.4,'reflection',1.e-10)
    L=np.hypot(np.diff(x),np.diff(ep))
    check(max(abs(L-np.hypot(np.diff(x),np.diff(em))))<=1.e-11,'lengths')
    check(min(ep.min(),em.min())>0 and max(np.maximum(ep,em)/vec(p,'chord_m'))<.5,'arm')
    r=require_file(d,'match',1)[0]
    eq(r['length_m'],sum(L));eq(r['n_el'],48*n);eq(r['micro'],m)
    eq(r['tension_N'],263893782.9015426*m*1.e-6)
    check(val(r,'max_angle_deg')<15 and val(r,'max_fraction')<.5,'bounds')
    check(val(r,'max_H')<1.e-9 and val(r,'max_independent')<1.e-9 and val(r,'min_stiffness')>0.,'tangent')
    check(val(r,'scaled_residual')<=1.e-10 and val(r,'jacobian_min')>1.e-10,'matching')
    for row in require_file(d,'jacobian',2):
        check(max(val(row,v)for v in ('geometry_error','scaled_tension_error','zero_error'))<=2.e-6,'derivatives')
    for row in require_file(d,'length_checks',6):
        check(val(row,'scaled_error')<=2.e-7 and val(row,'first_error')<1.e-8,'length')
    path=require_file(d,'newton')
    eq(path[-1]['residual'],r['scaled_residual'])
    def shape(row):
        v=np.zeros(8)
        v[2:6]=[float(row['u%d'%i])for i in range(1,5)]
        mean=np.r_[np.full(7,val(row,'height_m')),.3]
        return np.array([mean+1.2*v,mean-1.2*v])
    eq(np.max(abs(shape(path[0])-shape(path[-1]))),r['shift_m'])
    check(np.max(abs(shape(path[-1])-np.array([ep,em])))<1.e-11,'retained pair')
    obs=require_file(d,'observations',2)
    rebuilt=require_file(d,'reassembled',2)
    for i in (0,1):
        eq(obs[i]['beta'],beta,'beta')
        eq(obs[i]['frequency'],rebuilt[i]['rest_frequency'])
        eq(r['tension_N'],rebuilt[i]['tension_N'])
        check(max(val(obs[i],s)for s in ('first_error','adjoint_error'))<1.e-10,'eigenderivative')
        for s in ['Caa','Cta','beta']:
            eq(obs[i][s],rebuilt[i][s],s,0.,1.e-9)
    for s in ['Caa','Cta','beta']:
        for key,old in [('matched_',''),('frozen_','pre_adjustment_')]:
            a,b=vec(obs,old+s)
            eq(abs(a/b-1.),r[key+s])
        check(val(r,'matched_'+s)<=1e-9,'pair equality')
    return r

def peak(v,m):


    c=np.correlate(v,v,'full')
    degree=len(v)-1
    poly=c*np.arange(-degree,degree+1)
    roots=np.roots(poly[::-1])
    t=np.r_[0.,np.angle(roots[abs(abs(roots)-1)<1.e-5])]
    vals=np.exp(1j*np.outer(t,m))@v
    return max(abs(vals))/np.sqrt(3.)

def label(row):return tuple(int(row[k])for k in ('method','owner','receiver'))
def force(d,tr,H):
    rows=require_file(d,'spring',8)
    check(set(map(label,rows))==set(tr),'elastic reactions')
    device=require_file(d,'device',2)
    for k in ('mc_kg','mi_kg','kc_Nm'):eq(device[0][k],device[1][k])
    data=defaultdict(list)
    for z in require_file(d,'harmonics',8*(2*H+1)):data[label(z)].append(z)
    for r in rows:
        k=label(r);group=data[k];v=tr[k]
        for key in ('omega','Omega','sector','k_kNm','d_kNsm'):eq(v[key],r[key])
        check(val(v,'gain_low')-1.e-8<=val(r,'gain_um_per_N')<=val(v,'gain_high')+1.e-8,'witness')
        m=vec(group,'order')
        check(np.array_equal(m,np.arange(-H,H+1)),'orders')
        for key in ('omega','Omega','k_kNm','d_kNsm'):check(max(abs(vec(group,key)-val(r,key)))<1e-11,key)
        a=vec(group,'elastic_Re')+1j*vec(group,'elastic_Im')
        b=vec(group,'u_Re')+1j*vec(group,'u_Im')
        kc,mc,mi=[val(device[k[2]],key)for key in ('kc_Nm','mc_kg','mi_kg')]
        w=val(r,'omega')+val(r,'Omega')*m
        expected=kc*b*(1000*val(r,'k_kNm')+1j*1000*val(r,'d_kNsm')*w-(mi+3*mc)*w**2)/(kc+mc*w**2)
        check(np.linalg.norm(expected-a)<1.e-9*np.linalg.norm(a),'spring')
        check(val(r,'reaction_error')<1.e-9,'coupling')
        eq(abs(a[H])/np.linalg.norm(a),r['carrier_fraction'])
        eq(sum(abs(a))/np.sqrt(3.),r['triangle_N_per_N'])
        for v,low,hi in [(a,'spring_low_N_per_N','spring_high_N_per_N'),
                            (b*1.e6,'stroke_low_um_per_N','stroke_high_um_per_N')]:
            q=peak(v,m)
            check(0<val(r,low)<=val(r,hi) and val(r,low)-1.e-10<=q<=val(r,hi)+1.e-10,('phase peak',q,low))
    return [r for r in rows if label(r)[:2]==(0,2)]

def dynamic(d,n,h,m,home,known=None):
    r=read_pair(d,n,h,m) if known is None else known
    v=require_file(d,'result',1)[0]
    check(all(v[k]==r[k]for k in r),d)
    eq(v['H'],h)
    spec=require_file(d,'spectrum',6)
    nod=require_file(d,'nodal',6)
    for z in spec+nod:check(val(z,'mu_min')>0,'mass')
    for z in spec:
        check(max(val(z,k)for k in ('energy_defect','mass_defect','port_defect','orthogonality'))<1e-10,'spectral residuals')
    prev=require_file(home/'anchor_results/locked/refined','transfer')
    frozen=[r for r in prev if r['method']=='0'and r['owner']=='2'][0]
    trials=require_file(d,'transfer',8)
    tr={label(r):r for r in trials}
    check(set(tr)==set(product([0],[0,1,2],[0,1]))|set(product([1],[2],[0,1])),'index')
    check(len({t['owner']for t in require_file(d,'boxes')if t['final']=='1'})==3,'owner')
    for z in require_file(d,'boxes'):
        if z['final']=='1':eq(z['area'],260000,'rectangle')
    for j in [0,1]:
        for key in ['k_kNm','d_kNsm']:
            eq(frozen[key],tr[1,2,j][key])
            eq(v[key],tr[0,2,j][key])
    L,U,B=triples(d)
    from decimal import localcontext
    with localcontext()as ctx:
        ctx.prec=65
        test=window(L,U,B,F(1001,1000))
    eq(v['low_pct'],float((L-1)*100))
    eq(v['high_pct'],float((U-1)*100))
    check(v['status']=={'excluded':'excluded','open':'open','feasible':'admitted'}[test['rule']],'status')
    for ky in ('low_pct','high_pct'):eq(max(val(tr[1,2,j],'loss_'+ky)for j in [0,1]),v['retained_'+ky])
    channels=defaultdict(list)
    for w in require_file(d,'bands',9*int(v['scans'])):
        check(val(w,'left')==5 and val(w,'right')==9 and val(w,'gap')==0,'remaining gap')
        channels[w['run']].append(w)
    check(len(channels)==int(v['scans']),'scan count')
    for group in channels.values():
        check({(val(y,'Omega'),int(y['sector']))for y in group}==set(product((.75,1.,1.27),(1,2,3))),'channels')
    for y in trials:
        block=channels[y['scan']]
        for z in block:
            check(y['receiver']==z['route'],'receiver')
            for field in ('k_kNm','d_kNsm'):eq(y[field],z[field])
        eq(y['gain_low'],max(val(z,'lo')for z in block))
        eq(y['gain_high'],max(val(z,'hi')for z in block))
        eq(y['loss_low_pct'],100*max(0.,val(y,'gain_low')/val(y,'best_hi')-1.))
        eq(y['loss_high_pct'],100*(val(y,'gain_high')/val(y,'best_lo')-1.))
    joints=force(d,tr,h)
    eq(max(val(z,'spring_high_N_per_N')for z in joints),v['max_joint_spring'])
    eq(max(val(z,'stroke_high_um_per_N')for z in joints),v['max_joint_stroke'])
    test=[q for q in require_file(d,'periodic')if q['accepted']=='1']
    check(len(test)==24 and {(label(z),val(z,'Omega'))for z in test}==set(product(tr,[.75,1.,1.27])),'periodic')
    points=[z for z in test if int(z['frequency_checked'])]
    check(len(points)==8 and set(map(label,points))==set(tr),'point')
    for z in test:
        dr,dh=val(z,'step_change'),val(z,'mode_change')
        check(0<=dr<=5.e-5 and 0<=dh<=.0005 and val(z,'rho')+dr+dh<1.,'Floquet')
        if int(z['frequency_checked']):
            err=abs(val(z,'mbc_um_N')/val(z,'point_um_N')-1.)
            eq(z['relative_difference'],err)
            check(err<=.00002,'gain check')
    eq(v['rho_max'],max(val(z,'rho')for z in test))
    eq(v['point_relative'],max(val(z,'relative_difference')for z in points))
    print(d.name,'checks passed',v['low_pct'],v['high_pct'],v['status'])
    return v

def audit(base):
    home=base/'run' if (base/'run/anchor_results/locked/refined/transfer.csv').exists() else ROOT
    out=base/'balance_results'
    for f in out.rglob('*.csv'):
        v=table(f)
        check(v and all(y is not None and y.lower()not in ('inf','nan','-inf')for r in v for y in r.values()),f)
    read_pair(out/'unit',2,3,500)
    check(max(val(r,'error')for r in require_file(out/'unit','checks',18))<1.e-9,'test')
    dynamic(out/'pilot',*PILOT,home)
    for row,t in zip(require_file(out,'summary',len(PLAN)),PLAN,strict=True):
        check(dynamic(out/name(t),*t,home)==row,'summary')
    for m,r in zip([100,500],require_file(out,'drift',2),strict=True):
        w=out/('drift%d'%m)
        check(r==require_file(w,'mesh_change',1)[0],'fixed')
        eq(r['micro'],m);eq(r['source_el'],576);eq(r['target_el'],768)
        a,b=require_file(w,'transfer_static',2)
        for key in ('beta','Cta','Caa'):
            eq(r[key+'_relative'],abs(val(a,key)/val(b,key)-1.))
            eq(a[key],r[key+'_P']);eq(b[key],r[key+'_Q'])
    return {p.relative_to(out).as_posix():digest(p)for p in out.rglob('*.csv')}

if __name__=='__main__':
    x=[audit(Path(f).resolve())for f in sys.argv[1:]]
    if not x:x=[audit(ROOT)]
    for y in x[1:]:
        check(x[0]==y,sorted(k for k in set(x[0])|set(y)if x[0].get(k)!=y.get(k)))
    print('Force-specific static and dynamic archives checked.',len(x[0]),'tables.',len(x),'archive(s).')
