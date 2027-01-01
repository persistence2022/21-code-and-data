from retuning import *
import inertance_bound as eg
from collections import Counter
def reference(m):
    folder=N/'cross_results/n576_H8_load0'/('C'if m.n==576 else 'F')
    a,=load(folder/'reference.csv')
    b=load(folder/'device.csv')
    for i,p in enumerate(m.p):
        need(abs(p.mi*mm.rv/float(b[i]['mi_kg'])-1)<1.e-12 and abs(p.kc/float(b[i]['kc_Nm'])-1)<1.e-12,'Parameters')
    for a1,a2 in zip(load(folder/'geometry.csv'),load(N/'anchor_results/locked/refined/geometry.csv'),strict=True):
        need(max(abs(float(a1[k])-float(a2[k]))for k in ('x_m','e_m'))<1.e-13,'Geometric transfer')
    return np.array([float(a[k])for k in ('lower','upper')])
@lru_cache(None)
def geometry(div):
    v=Model(div,8 if div==12 else 10,keep=8)
    v.ref=reference(v)
    return v
def study(m,i,kd,e,bias,radius,prefix,tol=3.e-8,calibration=0):
    k,d=kd
    p=m.p[i];ref=reference(m)
    m0=p.mi*mm.rv
    variations=(bias-radius,bias+radius)if radius else (bias,)
    states=list(product((-e,e),(-e,e),variations))if e else [(0,0,r)for r in variations]
    details=[]
    estimates=(-calibration,calibration)if calibration else (0,)
    for (a,b,c),obs in product(states,estimates):
        adjusted=np.array([k+m0*49.*obs*1.e-9,d])
        _,br=band(m.y,m.p,i,adjusted,0,(a,b,c+obs),tol=tol)
        for r in br:
            r.update(reading=obs,residual_ppm=c-bias)
        details+=br
    outcomes=[];slabs=[]
    for om,j in product(SPEEDS,range(3)):
        y=m.y[i,om]
        channel=[a for a in details if a['Omega']==om and a['sector']==sectorname(j)]
        dtot=np.array([k*e,d*e,m0*(radius+calibration)])*1.e-6
        dtot[0]+=m0*49.*calibration*1.e-9*(1.+e*1.e-6)
        scale=m0*(1.+bias*1.e-6)
        s=limits.System(y,p,1.,scale/p.mi,k,d,j)
        want=ref[0]*2.5e-6*(1.+(radius+2*calibration)/180.)**2
        intervals=eg.cover(s,p.kc,want,radii=dtot)
        inc=max(t['increment']for t in intervals)
        state=max(channel,key=lambda a:a['lower'])
        low=state['lower']
        gap=low-max(a['upper']for a in channel if a!=state)
        upper=state['upper'] if gap>4*inc else max(a['upper']for a in channel)+inc
        local=dict(path='PQ'[i],Omega=om,sector=sectorname(j))
        outcomes.append(dict(**local,low=low,high=upper,vertex_hi=max(a['upper']for a in channel),
                          gap=gap,remainder=inc,single=int(gap>4*inc),reading=state['reading'],mass=state['dm'],spring=state['dk'],dashpot=state['dd'],
                          carrier=state['midpoint'],segments=len(intervals)))
        slabs.extend([{**local,**v}for v in intervals])
    low=max(a['low']for a in outcomes)
    high=max(a['high']for a in outcomes)
    leader=max(outcomes,key=lambda a:a['low'])
    report=dict(**prefix,path='PQ'[i],k=k,d=d,n=m.n,H=m.H,spring_radius=e,bias=bias,mass_radius=radius,calibration=calibration,lo=low,hi=high,
              ref_lo=ref[0],ref_hi=ref[1],excess_L=1.e6*(low/ref[1]-1),excess_U=1.e6*(high/ref[0]-1),
              feasible=int(high<=1.001*ref[0]),violates=int(low>1.001*ref[1]),unique_channels=sum(a['single']for a in outcomes),
              lead_Omega=leader['Omega'],lead_sector=leader['sector'],lead_m=leader['mass'],lead_k=leader['spring'],
              lead_d=leader['dashpot'],lead_w=leader['carrier'],max_remainder=max(r['remainder']for r in outcomes))
    need(not(report['feasible']and report['violates']),'Ordered bound')
    head=dict(**prefix,n=m.n,H=m.H)
    return [report],[dict(**head,**r)for r in outcomes],[dict(**head,**r)for r in details],[dict(**head,**r)for r in slabs]
