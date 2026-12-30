from pathlib import Path
import csv,sys,time
from types import SimpleNamespace
from geometry import np, cfg, cases, pair, rv, routes, sr, beta, segments, product, interpolate, wide, bc
from minimax import peak, setup, eb, limits, Anchor, dump, test_points, co, sb

def read(f):
    with f.open(encoding='utf-8-sig',newline='') as fp:return list(csv.DictReader(fp))
def refined(home,run,key,dest):
    dest=Path(dest);dest.mkdir(exist_ok=True,parents=True)
    data=Path(run)/'formal'/key
    p=sr.params(home,5)
    opt=read(data/'optimum.csv');decs=read(data/'transfer.csv')
    cert=read(data/'witnesses.csv')
    pt=[(float(t['k_kNm']),float(t['d_kNsm']))for t in opt]
    def entry(i,j):return next(u for u in decs if int(u['method'])==0 and int(u['owner'])==i and int(u['receiver'])==j)
    main=pair(key,cfg['primary_divisions']);fine=pair(key,cfg['check_divisions'])
    frozen=pair(key,cfg['check_divisions'],main)



    geom=pair(key,cfg['primary_divisions'])
    t=geom.te;mix=geom.paths[1]
    root=geom.paths[0]['record']
    L=geom.x[-1];beta0=root['beta']
    linear=beta*(L-geom.x)
    const=(mix['arm']-(1-geom.tm)*linear)/geom.tm
    arm=interpolate([linear,const],t)
    load=segments(geom.x,arm)(geom.b)
    mix['load']=load;mix['arm']=arm
    g=mix['base']['T'].T@load
    mix['base']['Q'][:,1]=g
    exact=product(geom.x,arm,arm,routes.EI(geom.x))
    assert abs(exact/root['Caa_integral']-1)<1e-11


    independent=test_points(p,pair(key,4))
    dump(dest,'nodal',independent,'route omega Omega sector nodal curvature rel_error corner_margin residual symmetry')
    old=read(home/'tables'/'port_results.csv')
    matches=[v for v in old if int(v['kind'])=={'late':2,'chord':3}[key]]
    assert len(matches)==12
    assert float(matches[0]['opt_lower'])<=float(opt[0]['upper'])
    assert float(matches[0]['opt_upper'])>=float(opt[0]['lower'])
    known=[]
    previous=pair(key,4)
    first_path=[co.Ports(previous.b,previous.paths[0]["base"],om,1) for om in wide.conf["speeds"]]
    system0=setup(main,p,cfg["harmonic_halfwidth"])[0]
    for model in (7,11):
        x=next(v for v in decs if int(v['method'])==model and v['owner']==v['receiver']=='0')
        a=next(v for v in matches if int(v['model'])==model)
        dx=abs(float(a['k_kNm'])-float(x['k_kNm']))
        dd=abs(float(a['d_kNsm'])-float(x['d_kNsm']))
        gap=max(float(a['gain_lower']),float(x['gain_low']))-min(float(a['gain_upper']),float(x['gain_high']))


        for f in first_path:f.model=model
        objective=sb.solver(first_path,p,7,cfg['proposal_samples'])
        replay,trace=wide.search(objective,rv)
        dxe=abs(float(a['k_kNm'])-replay[1]);dde=abs(float(a['d_kNsm'])-replay[2])
        lower,upper,_=peak(system0,p,[float(a['k_kNm']),float(a['d_kNsm'])],cfg['full_band_rel_tol'])
        gap0=max(float(a['gain_lower']),lower)-min(float(a['gain_upper']),upper)
        known.append([model,dx,dd,gap,int(dx<.005 and dd<.005 and gap<.001),
                      dxe,dde,gap0,lower,upper,sum(r[-1] for r in trace)])
        assert dxe<.005 and dde<.005 and gap0<1.e-8,(key,model,dxe,dde,gap0)
    dump(dest,'prior',known,'method mesh_dk_kNm mesh_dd_kNsm mixed_gap initial_rule equal_mesh_dk equal_mesh_dd common_gain_gap old_setting_low old_setting_high calls')
    rows=[];corners=[];checks=[];rest=[]
    def scenario(case,a,N):
        start=time.perf_counter()
        ys=setup(a,p,N);inc=[];cs=[];upper=[]
        for j,route in enumerate(a.paths):
            q=route['base']['Q']
            vv=route['arm'];G=routes.EI(a.x)
            rest.append([case,j,a.div,N,q[:,1]@q[:,1],q[:,1]@q[:,0],product(a.x,vv,vv,G),
                         product(a.x,vv,L-a.x,G),max(vv/routes.chord(a.x))])
            for i in [j,2]:
                k,d=pt[i]
                lo,hi,lines=peak(ys[j],p,(k,d),cfg['full_band_rel_tol'])
                v=entry(i,j);oldlo=float(v['gain_low']);oldhi=float(v['gain_high'])
                dev=max(abs(hi/oldlo-1),abs(lo/oldhi-1))
                rows.append([case,a.div,N,i,j,k,d,lo,hi,oldlo,oldhi,dev])
                if i==j:inc.append(hi)
                else:upper.append(hi)
        if case in ('fine_rematch','analytic_match'):



            initial=[]
            for j in (0,1):
                v=entry(2,j)
                initial.append((j,float(v['Omega']),int(v['sector']),float(v['omega'])))
            others=[(int(o['route']),float(o['Omega']),int(o['sector']),float(o['omega'])) for o in cert]
            tested=set()
            for j,om,sector,w in initial+list(reversed(others)):
                if (j,om,sector,w) in tested:continue
                tested.add((j,om,sector,w))
                y=ys[j][om];W,er,df=bc.complete(y,w)
                z=limits.Point(y,p,W,w,sector-1,1,rv,1.,1.)
                f=Anchor(z,inc[j]);cs.append(f)
                value=f.value(np.asarray(pt[2]))
                assert value*inc[j]<=upper[j]+1.e-7
                checks.append([case,j,om,sector,w,value,er,df,inc[j]])
                if len(cs)<2:continue
                ok,pos,info=eb.cover(cs,1+cfg['threshold_pct']/100)
                corners.append([case,len(cs),int(ok),*info])
                if ok:break
                if len(cs)==8:break
            if ok:
                assert abs(info[1]-260000)<1e-6 and info[0]>=1+cfg['threshold_pct']/100
            print(key,case,'whole design box at reference level',ok,'witness count',len(cs),flush=True)
        print(key,case,'peak correspondence',max(r[-1]for r in rows if r[0]==case),round(time.perf_counter()-start,2),flush=True)
    scenario('harmonic',main,cfg['harmonic_check'])
    scenario('fixed_path',frozen,cfg['harmonic_halfwidth'])
    scenario('fine_rematch',fine,cfg['harmonic_check'])
    scenario('analytic_match',geom,cfg['harmonic_halfwidth'])
    dump(dest,'refined',rows,'case div N owner receiver k_kNm d_kNsm lo hi baseline_lo baseline_hi deviation')
    dump(dest,'static',rest,'case route div N Caa Cta Caa_exact Cta_exact max_reach')
    dump(dest,'probes',checks,'case route Omega sector omega feasible_ratio residual asymmetry known_upper')
    dump(dest,'domain',corners,'case cuts covered lower area leaves depth boxes trials')
    dump(dest,'mixture',[[main.tm,main.te,fine.tm,fine.te]],'primary_FE primary_integral fine_FE fine_integral')
if __name__=='__main__':
    home,run,n=sys.argv[1:4];refined(Path(home),Path(run),n,Path(run)/'check'/n)

