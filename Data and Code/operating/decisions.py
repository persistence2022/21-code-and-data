from tuning import *
import time,copy
SPEEDS=(.75,1.,1.27)
def cases_at(yy,pars,theta,nm=10,count=81):
    return [Case([Speed(Trial(yy[i,om],pars[i],mm.rv,*theta,nm=nm),s)for om in SPEEDS for s in range(3)],count)for i in (0,1)]
def fixed_cover(yy,pars,theta,rows,ratio,mode,gap=2.e-7,other=None):
    cuts=[];proof=[]
    for i,om,j,w,ek,ed,em,den in rows:
        use=other is not None and len(proof)==1
        y=other.y[i,om]if use else yy[i,om]
        p=other.p[i]if use else pars[i]
        U,e,s,it=iterative(y,w,8)
        r=mm.rv*(1+em*1.e-6)
        port=Port(y,p,U,w,j,r,mode)
        mult=np.array([1.+ek*1.e-6,1.+ed*1.e-6])
        kd=np.array(theta)*mult
        gg=port.gain(kd[None,:])[0]
        g,_,_,err=solve_physical(y,p,p.mi*r,1000*kd[0],1000*kd[1],j,w,external=mode)
        rel=abs(gg/norm(g[0])-1)
        need(rel<1.e-9 and max(e,s,*err)<1.e-9,'Frequency cut')
        cuts.append(Mapped(port,mult,np.nextafter(den,np.inf)))
        proof.append(dict(H=y.N,path='PQ'[i],Omega=om,sector=sectorname(j),omega=w,dk=ek,dd=ed,dm=em,
                          reference=den,gain=gg,relative=rel,residual=max(e,s,*err)))
    attempt=ratio*(1-gap)
    lower,area,total,depth,count,trials=replay(cuts,attempt)
    need(abs(area-260000.)<1.e-6 and lower>=attempt,'Parameter domain')
    return dict(lower=lower,area=area,leaves=total,depth=depth,visited=count,tests=trials),proof
def band(yy,pars,i,kd,mode,e=(0,0,0),tol=2.e-7):
    ek,ed,em=e
    p=copy.copy(pars[i])
    k,d=kd[0]*(1.+ek*1.e-6),kd[1]*(1.+ed*1.e-6)
    p.mi*=1.+em*1.e-6
    out=[]
    for om in SPEEDS:
        y=yy[i,om]
        for j in range(3):
            a,b,n,w=peak_bounds(y,p,k,d,j,mode,tol)
            out.append(dict(path='PQ'[i],Omega=om,sector=sectorname(j),lower=a,upper=b,segments=n,midpoint=w,
                   dk=ek,dd=ed,dm=em,actual_k=k,actual_d=d,actual_m=p.mi*mm.rv))
    lead=max(out,key=lambda z:z['lower'])
    mid=lead['midpoint']
    y=yy[i,lead['Omega']]
    j='CLU'.index(lead['sector'])
    g,_,_,err=solve_physical(y,p,p.mi*mm.rv,k*1000,d*1000,j,mid,external=mode)
    val=norm(g[0])
    need(lead['lower']-1.e-7<=val<=lead['upper']+1.e-7 and max(err)<1.e-9,'Reconstructed witness')
    report=dict(route='PQ'[i],Omega=y.om,sector=lead['sector'],omega=mid,low=lead['lower'],high=max(x['upper']for x in out),
              direct=val,residual=max(err),dk=ek,dd=ed,dm=em)
    return report,out
def search_job(cfg):
    b,nm,count=cfg
    yy,pars,pt=unloaded(12,8,SPEEDS)
    cases=cases_at(yy,pars,pt,nm,count)
    reports=[]
    proofs=[]
    bands=[]
    candidates=[]
    for u,ini in enumerate([pt,(575.,117.)]):
        den=[];ints=[]
        labels=('P','Q','relative','common')
        for lab in labels:
            indices=[0,1]if lab not in ('P','Q')else ['PQ'.index(lab)]
            ref=[137.]if len(indices)==1 else (den if lab=='relative'else [max(den)]*2)
            x,ratio,outc,gap,steps=optimise([cases[t]for t in indices],ref,b,ini,lab)
            head=dict(external=b,objective=lab)
            candidates.append(dict(**head,modes=nm,grid=count,start_k=ini[0],start_d=ini[1],k=x[0],d=x[1],peak1=outc[0][0][0],peak2=outc[-1][0][0],value=ratio*(137. if len(indices)==1 else 1.),residual=gap,iterations=steps))
            if len(indices)==1:den.append(outc[0][0][0])
            if nm==8 or u==1:continue
            anchors=[]
            if len(indices)==1:
                dnlo=dnhi=np.array([1.])
                goal=ratio*137.
            else:
                dnlo,dnhi=np.array(ints).T
                if lab=='common':dnlo,dnhi=np.repeat(max(dnlo),2),np.repeat(max(dnhi),2)
                goal=max(o[0][0]/du for o,du in zip(outc,dnhi))
            gmax=0.
            for i,o,dl,du in zip(indices,outc,dnlo,dnhi,strict=True):
                rec,allb=band(yy,pars,i,x,b,tol=7.e-8)
                bands.extend([{**head,**t}for t in allb])
                need(rec['low']-2.e-7<=o[0][0]<=rec['high']+2.e-7,'Reoptimised full band')
                gmax=max(gmax,rec['high']/dl)
                for g,s,w in o:
                    if g/du>=goal*(1-2.e-5):anchors.append((i,s.om,s.s,w,0,0,0,du))
            print('Cover',b,lab,round(goal,8),len(anchors),flush=True)
            pr,more=fixed_cover(yy,pars,x,anchors,goal,b,1.e-7)
            proofs.extend([{**head,**r}for r in more])
            need(pr['lower']<=gmax and gmax/pr['lower']-1<1.e-6,'Optimal bracket')
            reports.append(dict(**head,k=x[0],d=x[1],**pr,upper=gmax))
            if len(indices)==1:ints.append([pr['lower'],gmax])
    if nm!=8:
        for i in range(2):
            rec,allb=band(yy,pars,i,pt,b,tol=7.e-8)
            bands.extend([dict(external=b,objective='retained',**t)for t in allb])
    return reports,proofs,bands,candidates
def run(small=False):
    jobspec=[(1,16,161)]if small else []
    if not small:jobspec=[(b,nm,g)for b in (0,1)for nm,g in [(8,81),(16,161)]]
    with ProcessPoolExecutor(max_workers=min(len(jobspec),jobs()))as pool:
        items=list(pool.map(search_job,jobspec))
    for lab,groups in zip(('targets','cuts','target_bands','candidates'),zip(*items),strict=True):
        rows=list(itertools.chain.from_iterable(groups))
        save(lab+'.csv',rows)
        if lab=='targets':
            for r in rows:print(r,flush=True)
if __name__=='__main__':run('--small'in sys.argv)
