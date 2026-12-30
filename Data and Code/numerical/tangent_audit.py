from pathlib import Path
from itertools import product
from decimal import Decimal as D,localcontext
import csv,sys,io
import numpy as np
from fractions import Fraction as F
from balance_checks import eq,check,val,vec,dynamic,require_file,table,label,digest
from decision_window import window,triples
from balance_jobs import name as matched,PLAN as pairs
from tangent_controls import name,PLAN,PILOT,source
ROOT=Path(__file__).resolve().parent

def stat(w,d,spec):
    n,H,g,t=spec
    src=source(w/'balance_results',spec)
    ref=require_file(src,'geometry',16)
    acts=require_file(d,'geometry',16)
    check(np.array_equal(vec(ref,'x_m'),vec(acts,'x_m')),'stations')
    if g==0:
        z=table(src/'newton.csv')[0]
        y0=val(z,'height_m')
        values=np.array([0.,0.,val(z,'u1'),val(z,'u2'),val(z,'u3'),val(z,'u4'),0.,0.])
        x0=np.r_[np.full(7,y0),.3]
        expect=np.r_[x0+1.2*values,x0-1.2*values]
    else:
        expect=vec(ref,'e_m')
    check(max(abs(vec(acts,'e_m')-expect))<1e-13,'geometry')
    obs=require_file(d,'reassembled',2)
    r=require_file(d,'configuration',1)[0]
    eq(r['n_el'],n*48);eq(r['H'],H);eq(r['shape_micro'],g);eq(r['micro'],t)
    eq(r['tension_N'],263893782.9015426*t*1.e-6)
    check(val(r,'min_stiffness')>0,'tangent')
    drift=None
    if n==16:drift=table(w/'balance_results'/('drift%d'%t)/'transfer_static.csv')
    for k in ('beta','Cta','Caa'):
        a,b=vec(obs,k)
        eq(abs(a-b)/(a+b),r[k+'_touch'],k)
        eq(abs(a/b-1),r[k+'_relative'],k)
        if not g and t>0:


            same=src if n==4 else w/'balance_results'/('n576_H8_T%d'%t)
            check(table(src/'newton.csv')[0]==table(same/'newton.csv')[0],'unloaded source')
            ref_obs=vec(table(same/'observations.csv'),'pre_adjustment_'+k)
            check(max(abs(np.array([a,b])/ref_obs-1))<=1.e-9,'unadjusted')
        if drift:
            for u,v in zip(obs,drift,strict=True):eq(u[k],v[k],k,1.e-18,1.e-12)
    eq(r['touch'],max(val(r,k+'_touch')for k in ('beta','Cta','Caa')))
    return r

def fmt(f):
    if isinstance(f,F):
        return format(D(f.numerator)/D(f.denominator),'.21g')
    return f
def output(dest,filename,records,make):
    t=io.StringIO(newline='')
    w=csv.DictWriter(t,fieldnames=list(records[0]),lineterminator='\n')
    w.writeheader()
    w.writerows({k:fmt(v)for k,v in r.items()}for r in records)
    b=t.getvalue().encode('utf8')
    path=dest/(filename+'.csv')
    if make:
        tmp=path.with_suffix('.part')
        tmp.write_bytes(b);tmp.replace(path)
    else:
        check(path.read_bytes()==b,path)
def row(d,shape):
    v=table(d/'result.csv')[0]
    o=table(d/'reassembled.csv')
    x=table(d/'transfer.csv')
    opt=table(d/'optimum.csv')
    low,up,b=triples(d)
    value=window(low,up,b,F(1001,1000))
    y=dict(case=d.name,n_el=v['n_el'],H=v['H'],shape_micro=shape,micro=v['micro'],tension_N=v['tension_N'],
           k_kNm=v['k_kNm'],d_kNsm=v['d_kNsm'],min_stiffness=v['min_stiffness'])
    for k in ('beta','Caa','Cta'):
        p,q=[F(r[k])for r in o]
        y[k+'_touch']=abs(p-q)/(p+q)
    y['touch']=max(y[k+'_touch']for k in ('beta','Caa','Cta'))
    for k,kk in enumerate(['P','Q']):
        a=next(z for z in opt if int(z['owner'])==k)
        for z in ('lower','upper'):y['best_'+kk+'_'+z]=a[z]
    y.update(joint_lo=100*(low-1),joint_hi=100*(up-1))
    for code,method in [('joint',0),('retained',1)]:
        sel=[r for r in x if r['owner']=='2'and int(r['method'])==method]
        check(len(sel)==2,'settings')
        for r in sel:
            suffix=['P','Q'][int(r['receiver'])]
            for k in ('Omega','sector','omega'):y[code+'_'+suffix+'_'+k]=r[k]
        for j,s in [('lo','low'),('hi','high')]:
            y[code+'_gain_'+j]=max(F(r['gain_'+s]) for r in sel)
        if method==1:
            y['retained_lo']=max(100*(F(r['gain_low'])/F(r['best_hi'])-1.) for r in sel)
            y['retained_hi']=max(100*(F(r['gain_high'])/F(r['best_lo'])-1.) for r in sel)
    eq(y['retained_lo'],v['retained_low_pct'])
    eq(y['retained_hi'],v['retained_high_pct'])
    y.update(rule=value['rule'],error_limit_pct=value['common_error_limit_pct'],
             positive_saving_limit_pct=value['positive_saving_strict_limit_pct'],
             saving_lo_pp=value['saving_lower_pp'],joint_spring_hi=v['max_joint_spring'],
             joint_stroke_hi=v['max_joint_stroke'],rho_max=v['rho_max'],point_relative=v['point_relative'])
    return y

def effects(grid):
    records=[]
    for t in (100,500):
        x,y,z,v=[grid[12,8,g,f]for g,f in [(0,0),(0,t),(t,0),(t,t)]]
        for field in ['joint','retained','joint_gain','retained_gain']:
            values={}
            for key,signs in [
              ('force_initial',[-1,1,0,0]),('force_matched',[0,0,-1,1]),
              ('offsets_zero',[-1,0,1,0]),('offsets_loaded',[0,-1,0,1]),
              ('combined',[-1,0,0,1]),('interaction',[1,-1,-1,1])]:
                def difference(end):
                    return sum(k*a[field+('_lo'if k*end>0 else '_hi')]for a,k in zip([x,y,z,v],signs)if k)
                a,b=difference(1),difference(-1)
                check(a<=b,'interval')
                low=F(0)if a<=0<=b else min(abs(a),abs(b))
                high=max(abs(a),abs(b))
                values[key]=(low,high)
                records.append(dict(micro=t,metric=field,unit='um/N'if field.endswith('gain')else 'percentage_points',
                    contrast=key,lo=a,hi=b,direction='positive'if a>0 else 'negative'if b<0 else 'unresolved',
                    abs_lo=low,abs_hi=high))

            c,d=values['combined']
            f1,f2=values['force_initial']
            o1,o2=values['offsets_loaded']
            check(d<=f2+o2 and c>=max(0,f1-o2,o1-f2),'crossed contributions')
    return records

def sensors(d):
    p=table(d/'geometry.csv')
    r=table(d/'result.csv')[0]
    T=F(r['tension_N'])
    Q=[]
    for group in [p[:8],p[8:]]:
        ux=np.diff(vec(group,'x_m'));uy=np.diff(vec(group,'e_m'))
        ell=np.hypot(ux,uy)
        f=np.diff(np.r_[0.,uy/ell,0.])
        a=np.diff(np.r_[0.,ux/ell,0.])
        check(max(abs(f-vec(group,'fy')))<1.e-12,'force')
        check(max(abs(a-vec(group,'fx')))<1.e-12,'axial force')
        check(max(abs(np.sum(f)),abs(np.sum(a)))<1.e-12,'resultant')
        check(abs(np.dot(vec(group,'x_m'),f)-np.dot(vec(group,'e_m'),a))<1e-10,'moment')
        Q.append([F(z['fy'])*T for z in group])
    records=[]
    for j in range(8):
        a,b=Q[0][j],Q[1][j]
        err=abs(a-b)/2
        check(min(a,b)+err==max(a,b)-err,'closed contact')
        records.append(dict(case=d.name,n_el=r['n_el'],micro=r['micro'],tension_N=r['tension_N'],
                 node=j,x_m=p[j]['x_m'],P_N=a,Q_N=b,opposite=int(a*b<0),half_N=err))
    order=sorted(records[1:-1],key=lambda q:q['half_N'],reverse=True)
    for v in records:v.update(rank=order.index(v)+1 if v in order else 0)
    return records

def audit(root,make=False,pilot=False):
    anchor=root/'run/anchor_results/locked/refined'
    home=ROOT if root==ROOT or not (root/'run/anchor_results').exists() else root/'run'
    if home!=ROOT:
        for table_name in ('optimum.csv','transfer.csv'):
            if not (anchor/table_name).is_file():
                raise FileNotFoundError(anchor/table_name)
    dest=root/'tangent_results'
    matched_root=root/'balance_results'
    for f in dest.rglob('*.csv'):
        data=table(f)
        check(data and all(y is not None and y.lower()not in ('inf','nan','-inf')for r in data for y in r.values()),f)
    p=dest/'unit'
    check(max(val(q,'relative_error') for q in require_file(p,'check',6))<1e-9,'predictor')
    stat(root,p,PILOT)
    d=dest/'pilot'
    dynamic(d,PILOT[0],PILOT[1],PILOT[3],home,stat(root,d,PILOT))
    if pilot:return
    with localcontext()as ctx:
        ctx.prec=65
        cells={};guides=[]
        for spec in pairs:
            n,h,t=spec
            folder=matched_root/matched(spec)
            cells[n,h,t,t]=row(folder,t)
            guides+=sensors(folder)
        for spec in PLAN:
            n,h,g,t=spec
            folder=dest/name(spec)
            dynamic(folder,n,h,t,home,stat(root,folder,spec))
            cells[spec]=row(folder,g)
        output(dest,'cases',list(cells.values()),make)
        output(dest,'contrasts',effects(cells),make)
        output(dest,'guides',guides,make)
    return {p.relative_to(dest).as_posix():digest(p)for p in dest.rglob('*.csv')}
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Do not disable assertions')
    action=sys.argv[1]
    if action not in ('make','test','audit','compare'):raise ValueError(action)
    paths=[Path(p).resolve()for p in sys.argv[2:]]
    if action=='make'and (len(paths)!=1 or paths[0].is_relative_to(ROOT)):
        raise ValueError('Use a separate work directory')
    if action=='compare'and not paths:raise ValueError('Expected a rebuilt run')
    if action=='compare'or not paths:paths=[ROOT]+paths
    data=[audit(path,action=='make',action=='test')for path in paths]
    if action!='test':
        for b in data[1:]:
            check(data[0]==b,sorted(k for k in set(data[0])|set(b)if data[0].get(k)!=b.get(k)))
        print('Tangent transfers and contrasts verified.',len(data[0]),'tables in each of',len(paths),'archive(s).')

