from pathlib import Path
import sys, csv, tempfile, os, math, itertools, argparse
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor

for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
sys.dont_write_bytecode=True
import numpy as np
BASE=Path(__file__).resolve().parents[1]
N=BASE/'numerical'
D=N/'balance_results/n576_H8_T500'
sys.path[:0]=[str(BASE/'design'),str(BASE/'operating')]
from information import R,E,get_ends,endpoints,signed,limits,eg,sectorname,band, command, fixed_cover, need, SPEEDS, mm
from joint import Model,Speed,Trial,systems,load
from stability import metric,dyn
from separation import assess

def emit(folder,name,data):
    with (folder/(name+'.csv')).open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,list(data[0]))
        writer.writeheader()
        writer.writerows(data)

class Loaded(Model):
    def __init__(self):
        with tempfile.TemporaryDirectory() as tmp:
            trial,rotor,ratio=systems(N,Path(tmp),576,500,(8,))
            g=load(Path(tmp)/'geometry.csv')
            self.observation=[]
            for a,b in zip(g,load(D/'geometry.csv'),strict=True):
                need(max(abs(float(a[t])-float(b[t])) for t in ('x_m','e_m','fy'))<1.e-9,'Geometry')
                if a['node']=='5':
                    self.observation.append(dict(path='PQ'[int(a['profile'])],x_m=float(a['x_m']),fy=float(a['fy']),
                        pretension_N=trial.report['tension_N'],reaction_kN=float(a['fy'])*trial.report['tension_N']/1000))
            self.alternative=trial.alternative
            self.geom=trial.geom
            self.loaded=trial.report
        self.div,self.n,self.H=12,576,8
        self.p=rotor.sets
        self.y={(i,om):rotor.system[i][om] for i in (0,1) for om in SPEEDS}
        from factorized import Factored
        for v,t in self.y.items():
            data=(t.full_mu,np.eye(len(t.full_mu)),t.full_G,t.stats)
            self.y[v]=Factored(t.b,t.om,8,t.N,{'Q':t.full_P},data)
        tab=load(D/'optimum.csv')
        self.sep=np.array([[float(r[k]) for k in ('k_kNm','d_kNsm')] for r in tab[:2]])
        self.com=np.array([float(tab[2][k]) for k in ('k_kNm','d_kNsm')])
        self.ref=np.array([float(tab[0][k]) for k in ('lower','upper')])
        self.pt=self.com
        self.s={(i,om,j):Speed(Trial(self.y[i,om],self.p[i],mm.rv,*self.pt,nm=10),j)
                for i in (0,1) for om in SPEEDS for j in range(3)}

@lru_cache(1)
def build():
    return Loaded()

def policy(m):
    output=[]
    for path,c in itertools.product('PQ',(-75,75)):
        theta,gain,points,r=m.propose(c,25,path)
        print(path,c,theta,gain,r,points,flush=True)
        output.append(dict(path=path,c=c,k=round(float(theta[0]),4),d=round(float(theta[1]),4)))
    return output

from itertools import product
STAB=(561.9,566.6,114.6,115.3,100)
def enclose(rows,model,i,ref):
    b=rows[0]['b']
    lo,hi=get_ends(rows,i)
    k,d=(lo+hi)*.5
    kd=np.array([k,d])
    policy=rows[0]['policy']
    head=dict(b=b,policy=policy,n=model.n,H=model.H)
    base=dict(**head,path='PQ'[i])
    vertices=[]
    for c,residual,ek,ed in product(endpoints(b),signed(b),signed(E),signed(E)):
        x=command(c,b,lo,hi)
        actual=c+residual
        need(abs(actual)<=R,'Inertance domain')
        _,bands=band(model.y,model.p,i,x,0,(ek,ed,actual),tol=1.e-8)
        for q in bands:
            vertices.append(dict(**head,**q,c=c,residual_ppm=residual,k_control=x[0],d_control=x[1]))
    p=model.p[i]
    half=abs(hi-lo)*.5
    extent=half+(kd+half)*E*1.e-6
    radii=np.r_[extent,p.mi*mm.rv*R*1.e-6]
    need(STAB[0]<=k-extent[0]<=k+extent[0]<=STAB[1] and STAB[2]<=d-extent[1]<=d+extent[1]<=STAB[3] and R<=STAB[4],'Stability envelope')
    channels=[]
    slabs=[]
    for om,j in product(SPEEDS,range(3)):
        fields=dict(**base,Omega=om,sector=sectorname(j))
        v=[z for z in vertices if z['Omega']==om and z['sector']==sectorname(j)]
        need(len(v)==(8 if b in (0,R)else 16),'Corner count')
        s=limits.System(model.y[i,om],p,1.,mm.rv,k,d,j)
        intervals=eg.cover(s,p.kc,ref[0]*1.1e-5,radii=radii)
        slabs.extend(dict(**fields,**a)for a in intervals)
        inc=max(a['increment']for a in intervals)
        winner=max(v,key=lambda a:a['lower'])
        gap=winner['lower']-max(a['upper']for a in v if a is not winner)
        unique=gap>4.*inc
        upper=winner['upper'] if unique else max(a['upper']for a in v)+inc
        channels.append(dict(**fields,lower=winner['lower'],upper=upper,gap=gap,remainder=inc,dominant=int(unique),
                              c=winner['c'],dk=winner['dk'],dd=winner['dd'],dm=winner['dm'],carrier=winner['midpoint'],slabs=len(intervals)))
    peak=max(channels,key=lambda t:t['upper'])
    val=max(t['lower']for t in channels)
    summary=dict(**base,km=lo[0],dmn=lo[1],kp=hi[0],dpl=hi[1],dk_max=radii[0],dd_max=radii[1],dm_max=radii[2],
                 ref_lo=ref[0],ref_hi=ref[1],gain_lower=val,gain_upper=peak['upper'],
                 lower_at_policy=1.e6*(val/ref[1]-1),upper_ppm=1.e6*(peak['upper']/ref[0]-1),
                 sector=peak['sector'],Omega=peak['Omega'],dominant=peak['dominant'],c=peak['c'],carrier=peak['carrier'])
    print(policy,b,summary['path'],model.n,round(summary['upper_ppm'],6),summary['dominant'],flush=True)
    return [summary],channels,vertices,slabs


def nominal(m):
    data=[];refs=[];cuts=[]
    for i,path in enumerate('PQ'):
        x,g,tgt,res=m.propose(0,0,path,0)
        e,peaks=band(m.y,m.p,i,x,0,tol=1.e-8)
        need(e['low']-1.e-6<=g<=e['high']+1.e-6,'Nominal')
        cover,details=fixed_cover(m.y,m.p,x,tgt,g,0,3.e-8)
        ref=dict(path=path,k=x[0],d=x[1],**cover,upper=e['high'],width_ppm=1.e6*(e['high']/cover['lower']-1.))
        refs.append(ref)
        cuts+=details
        data+=peaks
    need(refs[1]['upper']<refs[0]['lower'] and all(0<r['width_ppm']<0.1 for r in refs),'Nominal optima')
    need(refs[0]['lower']>=m.ref[0] and refs[0]['upper']<=m.ref[1],'Archived nominal reference')
    print('Nominal',refs,flush=True)
    return refs,data,cuts

def contrast(job):
    name,pol,b,c,den=job
    m=build()
    th,g,points,_=m.propose(c,b,pol,1000)
    pairs=[(*u[:-1],den) for u in points]
    need(all(abs(v[-2]-c)<=b and abs(v[-2])<=R for v in pairs),'Reading compatibility')
    rec,info=fixed_cover(m.y,m.p,th,pairs,g/den,0,5.e-8)
    head=dict(data=name,b=b,c=c)
    line=dict(**head,proposal_k=th[0],proposal_d=th[1],**rec,lower_ppm=1.e6*(rec['lower']-1))
    print('Exclusion or optimality bound',name,line['lower_ppm'],flush=True)
    return line,[dict(**head,**r)for r in info]

def stable(om):
    m=build()
    data=[]
    for i,keep in product((0,1),(24,48)):
        path='PQ'[i]
        f=m.alternative(i,om)
        Y,r,err=dyn.mb.build(f,m.geom.paths[i]['load'],keep)
        p=m.p[i]
        dev=dict(kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)
        rec=metric(Y,om,dev,STAB)
        need(rec['ceiling']<1. and rec['decay']>0 and rec['storage']>0,'Stability envelope')
        data.append(dict(path=path,Omega=om,modes=keep,rank=r,static=err,**rec))
        print('Stability',path,om,keep,rec['ceiling'],flush=True)
    return data

def evaluate(spec):
    rows,i,ref=spec
    return enclose(rows,build(),i,ref)

def collect(out,commands,refs,workers):
    specs=[('no_information','common',100,0),('path_only','P',100,0),
           ('inertance_only','common',0,100),('both','P',25,75)]
    reference=np.array([refs[0]['lower'],refs[0]['upper']])
    rows=[dict(**r,b=25,policy='identified')for r in commands]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        envelopes=[pool.submit(evaluate,(rows,i,reference))for i in (0,1)]
        cond=[pool.submit(contrast,(*sp,reference[1]))for sp in specs]
        storage=[pool.submit(stable,om)for om in SPEEDS]
        aa=[job.result()for job in cond]
        emit(out,'exclusions',[r[0]for r in aa])
        emit(out,'cuts',[t for r in aa for t in r[1]])
        emit(out,'stability',[s for j in storage for s in j.result()])
        values=[j.result()for j in envelopes]
        for name,group in zip(('boxes','channels','vertices','segments'),zip(*values,strict=True),strict=True):
            emit(out,'loaded_'+name,list(itertools.chain.from_iterable(group)))
    parts,_=assess(out,'loaded')
    for name,part in zip(('separations','bounds','policy'),parts,strict=True):
        emit(out,name,part)
    summary=parts[-1][0]
    print(summary,flush=True)
    need(all(a[0]['lower_ppm']>1000 for a in aa[:3]),'One observation')
    need(aa[3][0]['lower_ppm']<=summary['lower_at_policy']<=summary['upper_ppm']<1000,'Joint decision')

def launch(out,workers):
    out.mkdir(parents=True,exist_ok=True)
    m=build()
    commands=policy(m)
    emit(out,'commands',commands)
    emit(out,'observation',m.observation)
    refs,data,cuts=nominal(m)
    emit(out,'references',refs)
    emit(out,'nominal',data)
    emit(out,'support',cuts)
    collect(out,commands,refs,workers)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=4)
    args=p.parse_args()
    launch(args.output.resolve(),args.workers)
