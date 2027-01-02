from loaded import Path,build,emit,load,need,mm,np,dyn,product,sys
from joint import solve_physical
from information import command

def run(results,output):
    m=build()
    commands=load(results/'commands.csv')
    vertices=load(results/'loaded_vertices.csv')
    bounds=load(results/'bounds.csv')
    rows=[]
    for i,om in product((0,1),(.75,1.,1.27)):
        path='PQ'[i]
        p=m.p[i]
        y=m.y[i,om]
        lo,hi=[np.array([float(r['k']),float(r['d'])]) for r in commands if r['path']==path]
        F=m.alternative(i,om)
        alt={n:dyn.mb.build(F,m.geom.paths[i]['load'],n)[0]for n in (24,48)}
        for j,sector in enumerate('CLU'):
            match=lambda a:a['path']==path and float(a['Omega'])==om and a['sector']==sector
            b,=filter(match,bounds)
            group=list(filter(match,vertices))
            need(len(group)==16,'Control corners')
            v=max(group,key=lambda a:float(a['lower']))
            for case in ('vertex','interior'):
                a=float(v['midpoint'])
                z,r,ek,ed=[float(v[key]) for key in ('c','residual_ppm','dk','dd')]
                if case=='interior':
                    z*=0.34
                    r*=0.64
                    ek*=0.57
                    ed*=0.82
                k,d=command(z,25,lo,hi)*(1+1.e-6*np.array([ek,ed]))
                mass=(1+(z+r)*1.e-6)*p.mi*mm.rv
                h,_,_,err=solve_physical(y,p,mass,1000*k,1000*d,j,a,external=0)
                peak=np.linalg.norm(h[0])
                if case=='vertex':
                    need(float(v['lower'])-1.e-7<=peak<=float(v['upper'])+1.e-7,'Physical corner')
                need(peak<=float(b['tight_upper'])+1.e-7 and max(err)<1.e-9,'Physical control')
                dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=mass)
                mb=[dyn.system(alt[keep],om,dev,k,d).harmonic(a,(0,1,-1)[j],4) for keep in alt]
                rows.append(dict(path=path,Omega=om,sector=sector,case=case,carrier=a,c=z,residual_ppm=r,
                    dk=ek,dd=ed,k=k,d=d,mi_kg=mass,gain=peak,residual=max(err),ceiling=float(b['tight_upper']),
                    mb24=mb[0],mb48=mb[1],rel24=abs(mb[0]/peak-1),rel48=abs(mb[1]/peak-1)))
    need(len(rows)==36,'Physical probes')
    emit(output,'responses',rows)
    print('Independent response comparisons',len(rows),[max(r[h]for r in rows)for h in ('residual','rel24','rel48')],flush=True)
    need(all(r['rel48']<1.e-5 for r in rows),'Physical coordinates')

if __name__=='__main__':
    d=Path(sys.argv[1]).resolve()
    out=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else d
    out.mkdir(exist_ok=True,parents=True)
    from gain_bounds import write
    write(d,out)
    run(d,out)
