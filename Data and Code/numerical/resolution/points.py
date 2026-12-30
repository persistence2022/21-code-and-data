from model import *
from operator_check import iterative
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from scipy.linalg import eigh
from copy import copy

def ident(row):
    return tuple(int(row[v])for v in ('method','owner','receiver'))

def prepare(home,post,small):
    data=defaultdict(list)
    for row in records(post/'periodic/full/checks.csv'):
        if int(row['controlling']):data[row['branch']].append(row)
    for f in sorted((home/'anchor_results').rglob('checks.csv')):
        branch=f.parent.relative_to(home).as_posix()
        if any(t in f.parts for t in ['tests','pilot']):continue
        data[branch]=[row for row in records(f)if int(row['controlling'])]
    assert len(data)==56
    tasks=defaultdict(list)
    for branch,checks in sorted(data.items()):
        folder=dyn.resolve(home,branch)
        original=records(home/branch/'transfer.csv')
        transfer={ident(r):r for r in original}
        assert len(transfer)==len(original)==len(checks) and set(transfer)=={ident(r)for r in checks}
        if small and branch not in ('anchor_results/locked/refined','guided_routes/length/turn'):continue
        dev={int(r['role']):r for r in records(folder/'device.csv')}
        for t in checks:
            m,o,i=ident(t)
            if small and (m!=0 or o!=2):continue
            r=transfer[m,o,i]
            for key in ('omega','Omega','sector','k_kNm','d_kNsm'):assert float(r[key])==float(t[key])
            assert float(t['reference_um_N'])==float(r['gain_low'])
            div=int(t['div']);om=float(t['Omega'])
            tasks[div,om].append((branch,folder.relative_to(home).as_posix(),t,r,dev[i]))
    assert sum(map(len,tasks.values()))==(4 if small else 948)
    return [(home,key,rows)for key,rows in sorted(tasks.items())]

def base(div,om):
    s=basis(5,div)
    H={8:6,12:8}[div]
    B=s.a
    mu,V=eigh(B['M'],np.eye(len(s.U))+om**2*B['S'],driver='gvd')
    mu=mu[::-1];V=V[:,::-1]
    G=V.T@(B['G']@V)
    y=NS(b=s.b,om=om,N=H,L=2*H+1,orders=np.arange(-H,H+1),
         full_mu=mu,full_G=(G+G.T)*.5,full_P=V.T@B['Q'],alpha=s.b['alpha'])
    return s,y,V

def process(task):
    home,(div,om),rows=task
    start=tic()
    s,core,V=base(div,om);p0=sr.params(home,5)
    calculated={};routes={};outputs=[]
    for branch,geo,t,r,device in rows:
        m,o,i=ident(t)
        if (geo,i)not in routes:
            g,dv=dyn.torque(home/geo,i)
            assert dv==div
            y=copy(core);y.full_P=core.full_P.copy()
            q=s.U.T@g
            y.full_P[:,1]=V.T@q
            signature=hashlib.sha256(g.tobytes()).hexdigest()
            routes[geo,i]=(y,signature)
        y,sig=routes[geo,i]
        p=p0.copy()
        p.kc=float(device['kc_Nm']);p.mc=float(device['mc_kg']);p.mi=float(device['mi_kg'])/mm.rv
        w=float(r['omega']);j=int(r['sector'])-1
        k=float(r['k_kNm']);d=float(r['d_kNsm'])
        key=(sig,w)
        new=key not in calculated
        if new:calculated[key]=iterative(y,w,r=8)
        U,err,defect,num=calculated[key]
        point=ports_at(y,w,j,p,U,k,d)
        lower=float(r['gain_low']);upper=float(r['gain_high'])
        mbc=float(t['mbc_um_N']);fg=point.gain
        rel=abs(mbc/fg-1.);old=abs(mbc/lower-1.)
        assert abs(old-float(t['rel_gain_change']))<1e-14
        if not lower-1.e-8<=fg<=upper+1.e-8:raise ArithmeticError((branch,i,lower,fg,upper))
        recorded=int(t['retained'])
        outputs.append(dict(branch=branch,geometry=geo,div=div,H=core.N,method=m,owner=o,receiver=i,
                k_kNm=k,d_kNsm=d,Omega=om,omega=w,sector=j+1,retained=recorded,low_um_N=lower,
                high_um_N=upper,same_point_um_N=fg,mbc_um_N=mbc,rel_to_low=old,rel_to_point=rel,
                rel_low_to_point=abs(lower/fg-1.),signed_rel_to_point=mbc/fg-1.,pass_point=int(rel<=dyn.PROTOCOL['relative_gain_limit']),
                residual=err,symmetry=defect,two_condensations=point.discrepancy,iterations=num,
                new_operator=int(new),load_digest=sig))
    print(div,om,'checks',len(rows),'operators',len(calculated),'elapsed',round(tic()-start,2),flush=True)
    return outputs

def run(home,post,dest,small,workers):
    jobs=prepare(home,post,small)
    if workers==1:rows=sum(map(process,jobs),[])
    else:
        with ProcessPoolExecutor(max_workers=min(workers,len(jobs)))as pool:
            rows=sum(pool.map(process,jobs),[])
    rows.sort(key=lambda r:(r['branch'],ident(r)))
    save(dest,'witness_check',rows)
    summary=[]
    for group in ['all','previous','ends']:
        arr=[r for r in rows if group=='all' or r['branch'].startswith('anchor_results')==(group=='ends')]
        m=max(arr,key=lambda r:r['rel_to_point'])
        summary.append(dict(group=group,branches=len({r['branch']for r in arr}),instances=len(arr),
            failed=sum(1-r['pass_point']for r in arr),max_rel_low=max(r['rel_to_low']for r in arr),
            max_rel_point=m['rel_to_point'],max_lower_bias=max(r['rel_low_to_point']for r in arr),
            mean_rel_point=np.mean([r['rel_to_point']for r in arr]),max_residual=max(r['residual']for r in arr),
            max_symmetry=max(r['symmetry']for r in arr),max_discrepancy=max(r['two_condensations']for r in arr),
            worst_branch=m['branch'],worst_method=m['method'],worst_owner=m['owner'],worst_receiver=m['receiver']))
    save(dest,'witness_summary',summary)
    print(summary[0],flush=True)
    if summary[0]['failed']:raise ArithmeticError('Increase modes before accepting any discrepancy outside tolerance.')
if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]),'--small'in sys.argv,int(sys.argv[4]))

