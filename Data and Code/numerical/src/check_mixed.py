import sys
import csv
from pathlib import Path
import numpy as np
from cycle_check import BASE,independent_projection,cycle,direct

def run(folder):
    f=Path(folder)
    p=independent_projection()
    rows=list(csv.DictReader((f/'mixed_fine.csv').open(encoding='utf-8')))
    out=[]
    for typ in [1,2]:
        for ratio in [.95,1,1.07,1.14]:
            pool=[v for v in rows if int(v['pattern'])==typ and float(v['ratio'])==ratio]
            best=lambda metric:min(range(1,65),key=lambda idx:max(float(r[metric]) for r in pool if int(r['id'])==idx))
            ref,diag=best('operator'),best('diagonal')
            old={.95:61,1:60,1.07:19,1.14:44}[ratio]
            for idx in sorted({ref,diag,old}):
                for v in [q for q in pool if int(q['id'])==idx]:
                    om,mi,k,d,w,r=(float(v[s]) for s in ('Omega','inertance','k','d','omega_operator','operator'))
                    change=np.array([float(v['delta'+str(j)]) for j in range(1,4)])
                    q=direct(p,om,mi,k,d,w,N=8,hetero=change,matrix=True)
                    _,sv,Vh=np.linalg.svd(q,full_matrices=False)
                    b=Vh[0].conj()
                    u=b*np.exp(-1j*np.angle(b[0]))
                    a=cycle(p,om,mi,k,d,w,0,change=change,direction=u)
                    out.append([typ,ratio,idx,om,w,r,sv[0],*a[:5],abs(a[0]/r-1),abs(sv[0]/r-1),*abs(u),*np.angle(u,deg=True)])
    np.savetxt(f/'mixed_time.csv',out,fmt='%.17g',delimiter=',',comments='',header='pattern,ratio,id,Omega,omega,matlab,direct,time_gain,radius,condition,closure,tail8,time_error,svd_error,abs1,abs2,abs3,phase1_deg,phase2_deg,phase3_deg')
    a=np.array(out)
    print('mixed',a.shape,'max radius, error',a[:,8].max(),a[:,12:14].max(axis=0))
    assert a[:,8].max()<1 and a[:,12:14].max()<1e-4

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE/'results')
