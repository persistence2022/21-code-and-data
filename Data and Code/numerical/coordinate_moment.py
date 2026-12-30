from coordinate_check import (Path,ROOT,sys,NS,require,np,spectrum,enrich,norm,beam,
                              modes,records,save,folder,cases,dyn)
from scipy.linalg import cho_solve
import argparse
from collections import Counter
ALL=['T','C','B']
VARIANTS={'M12':(12,'','plain_12'),'M24':(24,'','plain_24'),'M25':(25,'','err_B25'),
          'M26':(26,'','err_B26'),'M27':(27,'','err_B27'),'M48':(48,'','plain_48'),
          'T':(24,'T','err_T'),'C':(24,'C','err_A'),'B':(24,'B','err_H'),
          'TC':(24,'TC','err_TA'),'TB':(24,'TB','err_TH'),'CB':(24,'CB','err_AH'),
          'TCB':(24,'TCB','relative_24'),'L12':(12,'TCB','relative_12'),'L48':(48,'TCB','enriched_48')}
def compare(s,loads,n,tag):
    ids=[j for j,x in enumerate(ALL)if x in tag]
    if ids:
        V,_,_=enrich(s,loads[:,ids],n)
    else:
        V=s.vectors[:,:n]
    M,K=s.mass,s.stiff
    X=cho_solve((s.L,True),loads)
    Kr=V.T@(K@V); Mr=V.T@(M@V); Pr=V.T@loads
    Z=np.linalg.solve(Kr,Pr)
    Xv=V@Z
    H=loads.T@X; J=X.T@(M@X)
    H0=Pr.T@Z; J0=Z.T@(Mr@Z)
    E=X-Xv
    scale0=np.sqrt(np.outer(H.diagonal(),H.diagonal()))
    scale1=np.sqrt(np.outer(J.diagonal(),J.diagonal()))
    D=(H-H0)/scale0; R=(J-J0)/scale1
    defect=max(abs(D-E.T@(K@E)/scale0).ravel())
    slope_defect=np.max(abs((J0-Xv.T@(M@Xv))/scale1))
    row=np.max(abs(D[ids])) if ids else None
    sub=np.max(abs(R[np.ix_(ids,ids)])) if ids else None
    require(max(defect,slope_defect,row or 0.,sub or 0.)<1e-10,'projection identity')
    r=dict(modes=n,directions=tag or 'none',width=V.shape[1],static_identity=defect,moment_identity=slope_defect,
           protected_static_row=row,protected_moment_block=sub)
    for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
        g=ALL[i]+ALL[j]
        r['static_'+g]=D[i,j];r['moment_'+g]=R[i,j]
    require(V.shape[1]==n+len(tag),'dimension')
    return r
def tests():


    M=np.diag([9.,7.,5.,4.,3.,1.]);K=np.eye(6)
    S=spectrum(M,K,3);P=np.array([[2,1,0],[0,2,1],[1,2,1],[2,1,1],[0,0,3],[1,0,2]],float)
    a=compare(S,P,2,'');b=compare(S,P,2,'C');c=compare(S,P,2,'TC');d=compare(S,P,2,'TCB')
    expected=4./np.sqrt(10.*10.)
    require(abs(a['static_TC']-expected)<1e-12,'exact truncated cross entry')
    require(abs(b['static_TC'])<1e-12 and abs(b['moment_TC'])>1.e-4,'one column')
    require(abs(c['moment_TC'])<1e-12 and abs(c['static_BB'])>1.e-3,'two columns')
    require(max(abs(d[t])for t in ['static_BB','moment_BB','moment_TC'])<1.e-12,'three columns')
    print('Module, unit stiffness cross entry',a['static_TC'],b['static_TC'],b['moment_TC'],c['moment_TC'])
    return [a,b,c,d]
def listing(work,small):
    return records(work/('coordinate_results/pilot/points.csv' if small else 'coordinate_results/points.csv'))
def pool(work,small):
    return list(dict.fromkeys((v['case'],int(v['receiver']),float(v['Omega']))for v in listing(work,small)))
def direct(work,small):
    out=[]
    for case,i,om in pool(work,small):
        wt,div=dyn.torque(folder(work,case),i)
        b=beam(div);T=b.a['T']
        P=np.column_stack([T[-2,:],T.T@wt,T.T@b.b['H']])
        s=modes(div,om)
        for key,(n,tag,_)in VARIANTS.items():
            r=compare(s,P,n,tag)
            out.append(dict(case=case,receiver=i,Omega=om,variant=key,**r))
    return out
def summary(rows,points):
    result=[]
    def largest(z,key):
        return max(abs(float(r[key])) for r in z)
    seen=set();unique=[]
    for p in points:
        key=tuple(p[n]for n in ['case','receiver','k_kNm','d_kNsm','Omega','omega','sector'])
        if key not in seen:unique.append(p)
        seen.add(key)
    for k,(n,tag,col)in VARIANTS.items():
        z=[v for v in rows if v['variant']==k]
        same='err_B'+str(24+len(tag)) if n==24 and tag else None
        def sign(p):
            v=float(p[same])-float(p[col])
            return 1 if v>1.e-11 else (-1 if v< -1.e-11 else 0)
        counts=Counter(sign(p)for p in points)if same else None
        unique_counts=Counter(sign(p)for p in unique)if same else None
        result.append(dict(variant=k,modes=n,directions=tag or 'none',width=n+len(tag),state_records=len(z),
            point_records=len(points),distinct_witnesses=len(unique),max_point_error=largest(points,col),
            min_point_error=min(float(p[col])for p in points),max_static_CC=largest(z,'static_CC'),
            max_static_TC=largest(z,'static_TC'),max_moment_TC=largest(z,'moment_TC'),
            max_moment_CC=largest(z,'moment_CC'),matched_pure_modes=n+len(tag)if same else None,
            lower=counts[1]if same else None,higher=counts[-1]if same else None,ties=counts[0]if same else None,
            unique_lower=unique_counts[1]if same else None,unique_higher=unique_counts[-1]if same else None))
    return result
def destination(home,small):
    return home/'moment_results'/('pilot' if small else 'full')
def compute(home,small):
    d=destination(home,small)
    raw=direct(home,small)
    save(d,'moments',raw)
    save(d,'summary',summary(raw,listing(home,small)))
    print(d.name,len(raw),'projection matrices',len(listing(home,small)),'point records',flush=True)
def audit(home,small):
    d=destination(home,small)
    raw=records(d/'moments.csv');pts=listing(home,small)
    require(len(pts)==(8 if small else 88),'source count')
    expected={(k,i,om,v)for k,i,om in pool(home,small)for v in VARIANTS}
    actual={(r['case'],int(r['receiver']),float(r['Omega']),r['variant'])for r in raw}
    require(expected==actual and len(raw)==len(expected),'scope')
    for r in raw:
        n,t,_=VARIANTS[r['variant']]
        require(n==int(r['modes']) and n+len(t)==int(r['width']) and r['directions']==(t or 'none'),'labels')
        require(max(float(r[k]or 0.)for k in ['static_identity','moment_identity','protected_static_row','protected_moment_block'])<1e-10,'identity')
        for g in ['TT','CC','BB','TC','TB','CB']:
            if set(t).intersection(g):
                require(abs(float(r['static_'+g]))<1e-10,'protected static')
            if set(g)<=set(t):
                require(abs(float(r['moment_'+g]))<1e-10,'protected first moment')
        require(np.isfinite([float(r['static_TC']),float(r['moment_TC'])]).all(),'finite values')
    def normrow(row):
        return {k:(''if v is None else str(v))for k,v in row.items()}
    require([normrow(r)for r in summary(raw,pts)]==records(d/'summary.csv'),'rebuild summary')
    print('Checked',len(raw),'projections for',d.name)
def checkdata(work,second=None):
    t=records(work/'moment_results/modules.csv')
    require(len(t)==4 and abs(float(t[0]['static_TC'])-.4)<1e-12,'module output')
    for small in (True,False):
        audit(work,small)
        if second:
            for a,b in zip(records(destination(work,small)/'moments.csv'),records(destination(second,small)/'moments.csv'),strict=True):
                for k in a:
                    if k in ('case','variant','directions')or not a[k]:require(a[k]==b[k],k)
                    else:require(np.isclose(float(a[k]),float(b[k]),rtol=1.e-9,atol=1.e-10),k)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['test','run','audit'])
    parser.add_argument('work',type=Path)
    parser.add_argument('--compare',type=Path)
    opt=parser.parse_args()
    if opt.action=='test':tests()
    if opt.action=='run':
        save(opt.work/'moment_results','modules',tests())
        for sml in (True,False):
            compute(opt.work,sml);audit(opt.work,sml)
    if opt.action=='audit':checkdata(opt.work,opt.compare)

