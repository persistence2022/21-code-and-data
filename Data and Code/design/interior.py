from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from uncertainty import *
def probe(cfg):
    grid,i,src=cfg
    collection=load(src/'joint.csv')
    cases={'separate_joint','separate_unknown','common_tight','measured','separate_tight','common_unknown'}
    grid_rows=[r for r in collection if r['id']in cases and int(r['n'])==grid and r['path']=='PQ'[i]]
    box=[r for r in load(src/'joint_slabs.csv')if r['id']in cases and int(r['n'])==grid and r['path']=='PQ'[i]]
    m=geometry(grid//48)
    p=m.p[i];m0=p.mi*mm.rv
    out=[]
    for index,r in enumerate(grid_rows):
        limits=np.array([float(r['spring_radius']),float(r['spring_radius']),float(r['mass_radius']),float(r['calibration'])])
        limits=limits[limits!=0]
        k,d=float(r['k']),float(r['d'])
        for t,(om,j,w0)in enumerate([(.75,0,6.528724),(1.27,2,7.327291),(1.,1,8.816357)]):
            y=m.y[i,om]
            slab,=[a for a in box if a['id']==r['id']and float(a['Omega'])==om and a['sector']==sectorname(j)and float(a['left'])<=w0<float(a['right'])]
            def solve(v):
                dk,dd,mass,hat=np.pad(v*limits,(0,4-len(v)))
                k1=k*1.e3+m0*49.*hat*1.e-6
                resp,_,_,err=solve_physical(y,p,m0*(1+(hat+mass)*1.e-6),k1*(1+dk*1.e-6),d*1.e3*(1+dd*1.e-6),j,w0,external=0)
                return resp[0],max(err)
            corners=list(product([-1.,1.],repeat=len(limits)))
            cs=np.array(corners)
            outputs,errors=zip(*(solve(v)for v in cs))
            for slot,interior in enumerate([[0.,0.,0.,0.],[.73,-.91,-.80,.63],[-.96,.87,.95,-.99],[.31,.46,-.52,-.71]]):
                a=np.array(interior[:len(limits)])
                u=np.prod((1.+cs*a)/2.,axis=1)
                z,err=solve(a)
                remainder=norm(z-np.einsum('i,i...->...',u,outputs))
                estimate=float(slab['increment'])*min(1.,4.*(1-u.max()))
                balance=max(err,*errors)
                need(abs(sum(u)-1)<1.e-14 and norm(u@cs-a)<1.e-14 and balance<1.e-9,'Interpolation weights')
                need(remainder<estimate+1.e-10 and norm(z)<=float(r['hi'])+1.e-9,'Interior response')
                out.append(dict(id=r['id'],path=r['path'],n=grid,Omega=om,sector=sectorname(j),omega=w0,u=a[0],v=a[1],mass=a[2],estimate=a[3]if len(a)==4 else 0.,
                           peak=norm(z),remainder=remainder,bound=estimate,fraction=remainder/estimate,weight=u.max(),balance=balance))
    return out
def run(root):
    cases=list(product((576,768),(0,1),[root]))
    with ProcessPoolExecutor(max_workers=min(jobs(),4))as pool:
        records=list(itertools.chain.from_iterable(pool.map(probe,cases)))
    need(len(records)==288,'Interior sample count')
    save('interior.csv',records)
    print('Interior responses',len(records),max(r['fraction']for r in records),max(r['balance']for r in records),flush=True)
if __name__=='__main__':run(Path(sys.argv[1]).resolve())