import os
os.environ.pop('P21_OPEN_OPERATORS',None)
from balance_static import (OffsetMatch,ROOT,check_fixed,geometry,restrictions,
                            NS,np,norm,top,save,records)
from model import sr,params,shared_configuration,mm,ports_at,tic,dyn
from switches import design_input,dump_analysis,periodic,Design
from factorized import decompose,Factored
from operator_check import iterative

class Rotor(Design):

    def __init__(self,trial,H,dest):
        self.p=p=trial.parameters
        self.geom=g=trial.geom
        self.small=False
        self.sets=params(p,g,'length')
        self.tol=8.e-8;self.cut_tol=1.e-6
        self.count=[];self.scans={};self.status=[];self.points={};self.load={};self.fchecks=[];self.bands=[]
        self.estimates={};self.winners={};self.records=[];self.target=[];self.moves=[]
        self.system=[{},{}]
        s=g.s;mass=s.b['M'].toarray()
        checks=[]
        for i,t in enumerate(trial.match.sides):
            for om in mm.speeds:
                K=t.K+om**2*s.a['S']
                mu,V,stats=decompose(mass,K,s.U,s.a['M'])
                G=V.T@(s.a['G']@V)
                st=(mu,V,.5*(G+G.T),stats)
                self.system[i][om]=y=Factored(g.b,om,6,H,g.paths[i]['base'],st)
                checks.append(dict(route=i,Omega=om,port_defect=y.port_defect,orthogonality=y.gram,**stats))
        save(dest,'spectrum',checks)
        for key in ('kc','mc','mi'):
            values=[p[key] for p in self.sets]
            assert abs(values[0]/values[1]-1.)<1.e-11

def phasor(v,n):





    points=4096
    values=np.zeros(points,dtype=complex)
    values[n%points]=v/np.sqrt(3.)
    lo=top(np.fft.fft(values))
    c=np.sum(n*n*abs(v))/np.sqrt(3.)
    hi=min(lo+.5*(np.pi/points)**2*c,np.sum(abs(v))/np.sqrt(3.))
    return lo,max(hi,lo)

def check_force(y,w,p,k,d,F):





    v=w+y.om*y.orders
    s11=p.kc-2.*p.mc*v**2
    s22=p.kc+1000.*k-(mm.rv*p.mi+2.*p.mc)*v**2+1j*1000.*d*v
    s12=-(p.kc+p.mc*v**2)
    H=F.C.T[:,y.N]
    force=F.Q@H
    r=H-F.A@force
    u=-s12*r/s22
    elastic=p.kc*(r-u)
    matrix=np.block([[np.eye(y.L)+F.A*s11,F.A*s12],
                     [np.diag(s12/p.kc),np.diag(s22/p.kc)]])
    result=np.linalg.solve(matrix,np.r_[H,np.zeros(y.L)])
    r2,u2=np.split(result,2)
    ctrl=s11*r2+s12*u2
    err=max(norm(ctrl-force)/norm(force),norm(elastic-p.kc*(r2-u2))/norm(elastic),
            norm(F.H[:,y.N]-F.C@ctrl-F.closed[:,y.N])/norm(F.closed[:,y.N]))
    if not err<1.e-9:raise ArithmeticError(('force',err))
    lo,hi=phasor(elastic,y.orders)
    dl,dh=phasor(u,y.orders)
    return dict(spring_low_N_per_N=lo,spring_high_N_per_N=hi,
             stroke_low_um_per_N=1.e6*dl,stroke_high_um_per_N=1.e6*dh,
             triangle_N_per_N=sum(abs(elastic))/np.sqrt(3.),reaction_error=err,
             carrier_fraction=abs(elastic[y.N])/norm(elastic)),elastic,u

def reactions(z,dest):
    rows=[];waves=[]
    for r in records(dest/'transfer.csv'):
        i=int(r['receiver']);j=int(r['sector'])-1
        k,d,w,om=[float(r[f])for f in ('k_kNm','d_kNsm','omega','Omega')]
        y=z.system[i][om]
        U,e,dd,count=iterative(y,w,r=8)
        q=ports_at(y,w,j,z.sets[i],U,k,d)
        assert float(r['gain_low'])-1.e-8<=q.gain<=float(r['gain_high'])+1.e-8
        meta={k:r[k]for k in ('method','owner','receiver','k_kNm','d_kNsm','omega','Omega','sector')}
        val,F,u=check_force(y,w,z.sets[i],k,d,q)
        rows.append(dict(**meta,gain_um_per_N=q.gain,**val))
        for m,f,v in zip(y.orders,F,u):
            waves.append(dict(**meta,order=m,elastic_Re=f.real,elastic_Im=f.imag,u_Re=v.real,u_Im=v.imag))
    save(dest,'spring',rows);save(dest,'harmonics',waves)
    return rows

def calculate(home,dest,n,H,micro):
    start=tic()
    trial=OffsetMatch(home,n).checked(micro,dest)
    shared_configuration(trial.parameters)
    print('Matched',n,H,micro,trial.report,flush=True)
    seeds,baseline,_=design_input(home,12)
    z=Rotor(trial,H,dest)
    save(dest,'starts',[dict(owner=i,k_kNm=u[0],d_kNsm=u[1])for i,u in seeds.items()])
    for i in (0,1,2):z.bound(i,seeds[i])
    for i in (0,1,2):
        for j in (0,1):z.register(0,i,j,z.winners[i])
    for j in (0,1):z.register(1,2,j,baseline[2])
    dump_analysis(z,dest)
    rv=reactions(z,dest)
    rho,err=periodic(z,dest,1,1,trial.alternative)
    save(dest,'nodal',[dict(role=i,Omega=om,**trial.alternative(i,om).stats)
         for i in (0,1)for om in mm.speeds])
    L,U=[100.*(q-1.)for q in z.estimates[2]]
    old=[r for r in records(dest/'transfer.csv')if r['method']=='1']
    lo,hi=[max(float(t[k])for t in old)for k in ('loss_low_pct','loss_high_pct')]
    assert L<=hi+1.e-10
    q=[r for r in rv if int(r['method'])==0 and int(r['owner'])==2]
    assert len(q)==2
    out=dict(**trial.report,H=H,low_pct=L,high_pct=U,
              status='excluded' if L>.1 else 'admitted' if U<=.1 else 'open',
              k_kNm=z.winners[2][0],d_kNsm=z.winners[2][1],retained_low_pct=lo,retained_high_pct=hi,
              rho_max=rho,point_relative=err,scans=len(z.scans),
              max_joint_spring=max(v['spring_high_N_per_N']for v in q),
              max_joint_stroke=max(v['stroke_high_um_per_N']for v in q))
    save(dest,'result',[out])
    print('Joint and retained',L,U,lo,hi,'elapsed',tic()-start,flush=True)
    return out

