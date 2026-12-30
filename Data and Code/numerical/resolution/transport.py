from switches import *

def target(args):
    home,source,dest,name,chosen,div,h=args
    tic0=tic()
    p=sr.params(home,5)
    g,t=int(name[1]),int(name[3])
    geom=toggle(locked(home,div),g,t)
    z=Design(p,geom,h,4)
    opts=records(source/name/'optimum.csv')
    z.estimates={int(r['owner']):tuple(float(r[k])for k in ('lower','upper'))for r in opts}
    for idx,origin in enumerate(chosen):
        design=records(source/origin/'decision.csv')[0]
        assert int(design['div'])==div and int(design['H'])==h
        setting=tuple(float(design[v])for v in ['k_kNm','d_kNsm'])
        for i in (0,1):z.register(idx,2,i,setting)
    out=dest/name
    out.mkdir(parents=True,exist_ok=True)
    dump(out,'bands',z.bands)
    dump(out,'transfer',z.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    save(out,'device',[dict(role=i,kc_Nm=q.kc,mc_kg=q.mc,mi_kg=q.mi*mm.rv)for i,q in enumerate(z.sets)])
    rho,err=periodic(z,out,g,t)
    rows=[]
    for m,origin in enumerate(chosen):
        r=[a for a in records(out/'transfer.csv')if int(a['method'])==m]
        lo,hi=[max(float(q['loss_'+k+'_pct'])for q in r)for k in ('low','high')]
        clo,chi=[100.*(v-1)for v in z.estimates[2]]
        if origin==name:assert lo<=chi+1e-7 and hi>=clo-1e-7
        assert hi>=clo-1e-7 and lo<=hi
        rows.append(dict(source=origin,target=name,method=m,k_kNm=r[0]['k_kNm'],d_kNsm=r[0]['d_kNsm'],
                low_pct=lo,high_pct=hi,optimum_low_pct=clo,optimum_high_pct=chi,
                extra_low_pp=max(0.,lo-chi),extra_high_pp=max(0.,hi-clo),
                rho_max_in_target=rho,point_error_in_target=err))
    print(name,'seconds',round(tic()-tic0,3),flush=True)
    return rows

def run(home,source,dest,small,workers):
    chosen=['G0T0']if small else ['G0T0','G0T1','G1T0','G1T1']
    div,h=(8,6)if small else (12,8)
    tasks=[(home,source,dest,name,chosen,div,h)for name in chosen]
    if small or workers==1:rows=sum(map(target,tasks),[])
    else:
        with ProcessPoolExecutor(max_workers=min(4,workers)) as pool:rows=sum(pool.map(target,tasks),[])
    save(dest,'matrix',rows)
    for r in rows:
        if r['target']=='G1T1' or small:print(r['source'],r['target'],r['low_pct'],r['high_pct'],r['extra_low_pp'],r['extra_high_pp'])
if __name__=='__main__':run(*map(Path,sys.argv[1:4]),'--small'in sys.argv,int(sys.argv[4]))

