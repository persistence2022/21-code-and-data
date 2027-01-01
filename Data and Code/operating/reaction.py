from port_basis import *
import blade_solver as bs
def mechanics():
    rng=np.random.default_rng(215021)
    rec=[]
    for H in (1,2,4):
        n,phi,cm=bs.kinematics(H)
        m=5
        t=rng.standard_normal(m)
        a=rng.standard_normal(m)*7.e-4
        h=rng.standard_normal(m)*.09
        gg=rng.standard_normal((m,m))
        y=SimpleNamespace(N=H,om=1.27,full_mu=np.linspace(.04,.0002,m),alpha=.04,
              full_G=(gg+gg.T)*.003,full_P=np.array([t,a,h]).T)
        p=SimpleNamespace(kc=4.e5,mc=.7,MT=7.,KT=410.,CT=3.)
        for s in range(4):
            val=bs.drive(phi,s)if s<3 else rng.normal(size=3)+1j*rng.normal(size=3)
            val/=norm(val)
            if s<3:
                projected=np.zeros(len(n))
                if s:projected[H-(0,1,-1)[s]]=np.sqrt(.75)
                need(norm(cm[:,:,H].T@val-projected)<2e-15,'Tower order')
            for b in (0,1):
                work=0.
                for psi in np.linspace(0,2*np.pi,37):
                    du=rng.normal(size=3)
                    dx=rng.normal()
                    cos=np.cos(phi+psi)
                    L=val@(du+dx*cos)-(1-b)*dx*(val@cos)
                    R=val@du+b*dx*(val@cos)
                    work=max(work,float(abs(L-R)))
                for w in (2.15,6.87):
                    args=(y,p,13.,4.5e4,7.2e3,0,w)
                    ref=bs.dense(*args,external=b,amplitudes=val)
                    sol=bs.solve_physical(*args,external=b,amplitudes=val,state=True)
                    rel=max(norm(u-v)/max(1.e-11,norm(v),norm(ref[0])*1.e-3)for u,v in zip(sol,ref))
                    need(rel<1.e-9 and work<5.e-15,'Dense system or virtual work')
                    rec.append(dict(H=H,sector='CLUM'[s],external=b,carrier=w,work=work,relative=rel))
    save('force_test.csv',rec)
    print('Force checks',len(rec),max(r['relative']for r in rec),max(r['work']for r in rec),flush=True)
def fixed(item):
    div,H,om,src=item
    yy,params,pt=unloaded(div,H,[om])
    res=[]
    for i,p in enumerate(params):
        y=yy[i,om]
        obs=Trial(y,p,mm.rv,*pt,nm=10)
        for j in range(3):
            lo,hi=np.nan,np.nan
            if src:
                a=next(v for v in src if int(v['route'])==i and int(v['sector'])==j+1)
                lo,hi=float(a['low']),float(a['high'])
                need(np.allclose(np.array(pt),[float(a[q])for q in ('k_kNm','d_kNsm')],rtol=0,atol=1.e-10),'Settings')
            peaks=obs.scan(j,81)
            for b in (0,1):
                g,w=peaks[b]
                z,_,_,err=solve_physical(y,p,p.mi*mm.rv,pt[0]*1000,pt[1]*1000,j,w,external=b)
                gn=norm(z[0])
                if b==0 or j!=0:
                    low,high,count,w0=peak_bounds(y,p,*pt,j,b)
                diff=abs(gn/g-1.)
                need(max(err)<1e-10 and diff<1.e-8,'Full equations')
                need(low*(1-1e-9)<=gn<=high*(1+1e-9),'Peak bracket')
                if src and not b:need(lo-1e-8<=gn<=hi+1e-8,'Relative input')
                res.append(dict(n=48*div,H=H,route='PQ'[i],Omega=om,sector=sectorname(j),external=b,
                   k_kNm=pt[0],d_kNsm=pt[1],carrier=w,tip_um_N=gn,lower=low,upper=high,
                   segments=count,centre=w0,relative=diff,balance=max(err)))
    return res
def transitions(rows):
    keys=sorted({(r['n'],r['H'],r['Omega'],r['external'])for r in rows})
    result=[]
    for n,H,om,b in keys:
        item=dict(n=n,H=H,Omega=om,external=b)
        for i in 'PQ':
            rr={r['sector']:r for r in rows if (r['n'],r['H'],r['Omega'],r['external'],r['route'])==(n,H,om,b,i)}
            j=max(rr,key=lambda q:rr[q]['lower'])
            sep=rr[j]['lower']-max(rr[q]['upper']for q in rr if q!=j)
            need(sep>0,'Unresolved sector')
            item.update({i:j,i+'_margin':sep,i+'_contrast':rr['U']['tip_um_N']-rr['C']['tip_um_N'],
              i+'_contrast_low':rr['U']['lower']-rr['C']['upper'],i+'_contrast_high':rr['U']['upper']-rr['C']['lower']})
        result.append(item)
    return result
def run(tiny=False):
    a=[r for r in load(N/'resolution_results/speed/channels.csv')if r['owner']=='2' and r['H']=='8'and r['div']=='12']
    oms=sorted({float(r['speed'])for r in a})
    need(len(oms)==66,'Speed count')
    cfg=[(12,8,o,[r for r in a if float(r['speed'])==o])for o in oms]
    cfg.extend((16,10,o,[])for o in oms if 1.03<o<1.11 or o in (.75,1.,1.27))
    if tiny:cfg=cfg[:1]
    rows=[]
    with ProcessPoolExecutor(max_workers=min(jobs(),len(cfg)))as pool:
        for j,rr in enumerate(pool.map(fixed,cfg)):
            rows+=rr
            if j%5==0:print('Speed',j+1,'of',len(cfg),flush=True)
    outcome=transitions(rows)
    save('loads.csv',rows)
    save('governing.csv',outcome)
    print('Contrasts',[(r['n'],r['external'],r['Omega'])for r in outcome if r['P']!=r['Q']],flush=True)
if __name__=='__main__':
    mechanics()
    run('--small'in sys.argv)
