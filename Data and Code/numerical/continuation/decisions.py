from branch import *
from switches import Design,shared_configuration,design_input,periodic,dump_analysis,sr,tic

def calculate(home,dest,n,span,tight,projection=4):
    a=span/1000.


    model=Family(home,n,True)
    geom,q=model.assemble(a)
    h={8:6,12:8}[n]
    p=sr.params(home,5);shared_configuration(p)
    seeds,frozen,ref=design_input(home,n)
    save(dest,'state',[q.stat]);save(dest,'geometry',[r for u in geom.paths for r in u['points']])
    save(dest,'static',[u['record']for u in geom.paths])
    save(dest,'starts',[dict(owner=i,k_kNm=k,d_kNsm=d)for i,(k,d)in seeds.items()])
    z=Design(p,geom,h,projection)
    if tight:
        z.tol=8.e-8;z.cut_tol=1.e-6
    for i in range(3):
        z.bound(i,seeds[i])
        if span==1200:
            lo,hi=z.estimates[i]
            assert max(lo,float(ref[i]['lower']))<=min(hi,float(ref[i]['upper']))+1.e-10
    for i in range(3):
        for u in (0,1):z.register(0,i,u,z.winners[i])
    for u in (0,1):z.register(1,2,u,frozen[2])
    dump_analysis(z,dest)
    rho,err=periodic(z,dest,1,1)
    lo,hi=z.estimates[2]
    rows=records(dest/'transfer.csv')
    fixed=[r for r in rows if int(r['method'])==1]
    flo,fhi=[max(float(r[k])for r in fixed)for k in ('loss_low_pct','loss_high_pct')]
    assert flo<=fhi and fhi+1e-8>=100*(lo-1.)
    out=dict(**q.stat,H=h,projection=projection,k_kNm=z.winners[2][0],d_kNsm=z.winners[2][1],
         lower_pct=100*(lo-1.),upper_pct=100*(hi-1.),tight=int(tight),
         fixed_k_kNm=frozen[2][0],fixed_d_kNsm=frozen[2][1],fixed_lower_pct=flo,fixed_upper_pct=fhi,
         p_low=z.estimates[0][0],p_high=z.estimates[0][1],q_low=z.estimates[1][0],q_high=z.estimates[1][1],
         rho_max=rho,max_point_error=err,scans=len(z.scans),operator_calls=len(z.count))
    for key,src,tar in [('P_on_Q',0,1),('Q_on_P',1,0),('shared_on_P',2,0),('shared_on_Q',2,1)]:
        r=next(u for u in rows if int(u['method'])==0 and int(u['owner'])==src and int(u['receiver'])==tar)
        for k in ('loss_low_pct','loss_high_pct','omega','Omega','sector'):
            out[key+'_'+k]=float(r[k])
    save(dest,'decision',[out]);return out

def run(home,dest,n,span):
    t=tic()
    out=calculate(home,dest/'original',n,span,False)
    if out['lower_pct']<=.1<out['upper_pct']:
        before=out
        out=calculate(home,dest/'tight',n,span,True,projection=6)
        assert max(out['lower_pct'],before['lower_pct'])<=min(out['upper_pct'],before['upper_pct'])+1.e-9
    save(dest,'decision',[out])
    print('Done',n,span,out['lower_pct'],out['upper_pct'],out['fixed_lower_pct'],out['fixed_upper_pct'],out['tight'],'seconds',round(tic()-t,2),flush=True)

if __name__=='__main__':
    if sys.flags.optimize:raise ValueError('Assertions must remain enabled')
    home=Path(sys.argv[1]).resolve();dest=Path(sys.argv[2]).resolve()
    if dest.is_relative_to(ROOT):raise ValueError('Use an external destination')
    run(home,dest,int(sys.argv[3]),int(sys.argv[4]))
