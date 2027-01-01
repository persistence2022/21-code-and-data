from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from collections import defaultdict
from itertools import chain
import os,sys,csv
import numpy as np
from numpy.linalg import norm

C=Path(__file__).resolve().parents[1]
N=C/'numerical'
B=C/'design/results'
sys.path.insert(0,str(C/'operating'))
sys.path.insert(0,str(C/'checks'))
from curvature_study import configuration,beam,basis,response,damping,tab
from joint import need,unloaded,solve_physical

grids={576:8,768:10,960:12,1152:14}
peaks={('C',.75),('U',1.27)}
def write(path,records):
    with path.open('w',encoding='utf-8-sig',newline='')as stream:
        out=csv.DictWriter(stream,fieldnames=list(records[0]))
        out.writeheader()
        out.writerows(records)

def points(n,mass):
    def point(test,label,b,path,sector,frequency,carrier,k,d,mi,q,z,t=0.,ex=0.,ey=0.):
        return dict(n=n,H=grids[n],group=test,policy=label,b=b,path=path,sector=sector,
                    Omega=float(frequency),omega=float(carrier),k=float(k),d=float(d),m=float(mi),
                    lo=float(q),hi=float(z),centre=float(t),ek=float(ex),ed=float(ey))
    main=n in (576,768)
    data=[]
    if main:
        folder=N/'cross_results/n576_H8_load0'/('C'if n==576 else'F')
        opt,=tab(folder/'optimum.csv')
        for v in tab(folder/'reference_bands.csv'):
            sig='CLU'[int(v['sector'])-1],float(v['Omega'])
            if v['route']=='0'and sig in peaks and all(abs(float(v[r])-float(opt[r]))<1.e-9 for r in ('k_kNm','d_kNsm')):
                data.append(point('nominal','P',0,'P',*sig,v['omega'],v['k_kNm'],v['d_kNsm'],mass,v['lo'],v['hi']))
    else:
        for v in tab(B/'transfer_nominal.csv'):
            if v['n']==str(n)and v['path']=='P'and(v['sector'],float(v['Omega']))in peaks:
                data.append(point('nominal','P',0,'P',v['sector'],v['Omega'],v['midpoint'],v['actual_k'],v['actual_d'],v['actual_m'],v['lower'],v['upper']))
    need(len(data)==2,'Nominal reference carriers')
    if main:
        ends={tuple(v[s]for s in ('policy','b','c')):v for v in tab(B/'policy_ends.csv')if v['path']!='Q'}
        for v in tab(B/'policy_cuts.csv'):
            if int(v['H'])!=grids[n]:continue
            row=ends[tuple(v[s]for s in ('policy','b','c'))]
            k,d=(float(row['proposal_'+s])*(1.+float(v['d'+s])*1.e-6) for s in 'kd')
            data.append(point('cut',v['policy'],int(v['b']),v['path'],v['sector'],v['Omega'],v['omega'],
                              k,d,mass*(1.+float(v['dm'])*1.e-6),v['gain'],v['gain'],v['c'],v['dk'],v['dd']))
    groups=defaultdict(list)
    for v in tab(B/('policy_vertices.csv' if main else 'transfer_vertices.csv')):
        if v['n']!=str(n)or (v['sector'],float(v['Omega']))not in peaks:continue
        key=(v['policy'],int(v['b']),v['path'],v['sector'],float(v['Omega']))
        groups[key].append(v)
    for key,vs in sorted(groups.items()):
        need(len(vs)==(8 if key[1]in (0,100)else 16),'Vertex set')
        v=max(vs,key=lambda r:float(r['lower']))
        data.append(point('policy',*key,v['midpoint'],v['actual_k'],v['actual_d'],v['actual_m'],v['lower'],v['upper'],
                        v['c'],v['dk'],v['dd']))
    need(len(data)==(120 if main else 58),'Selection')
    return data

def job(cfg):
    n,small=cfg
    arms,params=configuration()
    pts=points(n,params[4])
    if small:
        pts=[v for v in pts if v['group']=='nominal'or(v['b']==53 and v['policy']=='identified')]
    s=beam(n//48)
    alternative=damping(s)
    systems,P,_=unloaded(n//48,grids[n],(.75,1.27),keep=8)
    for p in P:
        need(np.max(np.abs(np.array([p.mc,p.kc,p.MT,p.KT,p.CT])/np.array([*params[2:4],*params[5:]])-1))<1.e-11,'Device and tower units')
    for v in pts:
        x='PQ'.index(v['path'])
        y=systems[x,v['Omega']]
        signal,_,_,err=solve_physical(y,P[x],v['m'],v['k']*1000.,v['d']*1000.,'CLU'.index(v['sector']),v['omega'],external=0)
        exact=norm(signal[0])
        need(v['lo']-2.e-7<=exact<=v['hi']+2.e-7 and max(err)<1.e-9,('Direct',v,exact,err))
        v.update(alpha=y.alpha,alpha_curvature=alternative,direct=exact,residual=max(err))
    for modes in (48,96):
        blocks=basis(s,arms,modes)
        for v in pts:
            inp=(v['k']*1000.,v['d']*1000.,params[2],params[3],v['m'],*params[5:])
            def at(alpha):
                return response(blocks,inp,alpha,v['H'],v['Omega'],v['omega'],1+'CLU'.index(v['sector']))['PQ'.index(v['path'])]
            v['matched_'+str(modes)]=at(v['alpha'])
            if modes==96:
                delta=abs(v['matched_96']/v['direct']-1.)
                need(delta<1.e-8,('Assembly',delta,v))
                v.update(recalibrated=at(alternative),relative=delta)
                v.update(gain_shift_ppm=(v['recalibrated']/v['matched_96']-1.)*1.e6)
    subset=[q for q in pts if q['group']=='nominal']
    for v in pts:
        for col in ('matched_96','recalibrated'):
            v['ratio_'+col]=v[col]/max(q[col]for q in subset)
        v['ratio_shift_ppm']=(v['ratio_recalibrated']-v['ratio_matched_96'])*1.e6
    print(n,len(pts),max(v['relative']for v in pts),max(abs(v['gain_shift_ppm'])for v in pts),
          max(abs(v['ratio_shift_ppm'])for v in pts),flush=True)
    return pts

def run(out,small=False):
    if out.is_relative_to(C.parent)or (out.exists()and any(out.iterdir())):raise ValueError('Use a separate, empty location')
    out.mkdir(exist_ok=True,parents=True)
    with ProcessPoolExecutor(max_workers=min(len(grids),max(1,int(os.getenv('BLADE_WORKERS','2')))))as pool:
        result=list(chain.from_iterable(pool.map(job,[(n,small)for n in grids])))
    write(out/'peak_reassembly.csv',result)
    if not small:
        need(len(result)==356,'Total')
if __name__=='__main__':run(Path(sys.argv[1]).resolve(),'--small'in sys.argv[2:])
