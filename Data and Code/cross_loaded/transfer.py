from pathlib import Path
import sys, os, tempfile, csv, argparse, shutil
from functools import lru_cache
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[k]='1'
sys.dont_write_bytecode=True
HERE=Path(__file__).resolve().parent
DATA=HERE.parent
N=DATA/'numerical'
REF=N/'balance_results/n576_H8_T500'
INIT=N/'balance_results/n768_H8_T500'
sys.path[:0]=[str(DATA/f) for f in ('loaded_tuning','loaded_demand','operating','design')]
import loaded as t
from loaded import np, need, load, emit, SPEEDS, mm, Speed, Trial
from port_basis import solve_physical
from balance_rotor import OffsetMatch, Rotor, shared_configuration
from balance_static import geometry, restrictions, updates, NS
from factorized import Factored
import demands as d

H=10
NN=768
COMMANDS=DATA/'loaded_tuning/commands.csv'

def construct(which,out):
    with tempfile.TemporaryDirectory() as tmp:
        wd=Path(tmp)
        a=OffsetMatch(N,NN//48)
        src=load(REF/'match.csv')[0]
        old=load(REF/'geometry.csv')
        if which=='fixed':
            y=np.asarray([float(src[k])for k in ('height_m','u1','u2','u3','u4')])
            q=a.evaluate(y,float(src['tension_N']),False)
            g=geometry(a.f,q.e)
            par,nodes,cal,tests=updates(N,geometry(a.f,q.e),.0005)
            tr=NS(match=q,geom=g,parameters=par,alternative=nodes,report=dict(tension_N=q.T))
        elif which=='refit':
            tr=a.checked(500,wd)
            q=tr.match
            g=tr.geom
            cal=load(wd/'reassembled.csv')
        else:
            raise ValueError(which)
        geo=[r for path in g.paths for r in path['points']]
        checks=restrictions(a.f,q.e)
        delta=max(abs(float(r['e_m'])-float(s['e_m'])) for r,s in zip(geo,old,strict=True))
        need(delta<1.e-12 if which=='fixed' else delta<1.e-7,'Geometry shift')
        need(max(abs(float(r['x_m'])-float(s['x_m']))for r,s in zip(geo,old,strict=True))<1.e-12,'Stations')
        need(abs(q.T-d.TENSION)<1.e-7,'Tension')
        obs=[]
        diag=[]
        for i,path in enumerate('PQ'):
            h=g.paths[i]['points'][5]
            z=q.sides[i]
            reading=z.obs
            need(np.linalg.norm(g.paths[i]['base']['Q'][:,1]-z.g)<1.e-10*np.linalg.norm(z.g),'Untransformed cable load')
            rt=cal[i]
            error=max(abs(reading/[float(rt[k])for k in ('beta','Cta','Caa')]-1))
            need(error<1.e-9,'Stationary calibration')
            obs.append(dict(path=path,x_m=h['x_m'],fy=h['fy'],pretension_N=q.T,reaction_kN=h['fy']*q.T/1000))
            diag.append(dict(path=path,n=NN,H=H,shift_m=delta,beta=reading[0],Cta=reading[1],Caa=reading[2],
                reassembly=error,rest_rad_s=z.omega,**checks))
        need(obs[0]['reaction_kN']<-33.959 and obs[1]['reaction_kN']>33.959,'Guide sign')
        if out:
            out.mkdir(parents=True,exist_ok=True)
            for k,v in [('diagnostics',diag),('geometry',geo),('observation',obs)]:
                emit(out,k,v)
            print(which,diag,obs,flush=True)
        shared_configuration(tr.parameters)
        rotor=Rotor(tr,H,wd)
        if out:shutil.copyfile(wd/'spectrum.csv',out/'spectrum.csv')
        return tr,rotor,mm.rv

def demand(out,which,jobs,pilot):
    from concurrent.futures import ProcessPoolExecutor
    cmds=d.policy(COMMANDS)
    tr,z,rv=construct(which,out)
    tasks=[(name,om,z.system[i][om],z.sets[i],rv,cmds[name],pilot)for i,name in enumerate('PQ') for om in SPEEDS]
    if pilot:
        fresh=[d.channel_task(tasks[2])]
    else:
        with ProcessPoolExecutor(max_workers=min(6,jobs))as pool:
            fresh=list(pool.map(d.channel_task,tasks))
    root=out/'demand'
    root.mkdir(exist_ok=True)
    for j,label in enumerate(('bounds','witnesses','vertices','frequency','interpolation')):
        rows=[row for task in fresh for row in task[j]]
        emit(root,label,rows)
        if j==0:emit(root,'limits',d.setlimits(rows))

class Refined(t.Model):
    def __init__(self,which):
        tr,rotor,ratio=construct(which,None)
        self.alternative=tr.alternative
        self.geom=tr.geom
        self.loaded=tr.report
        self.div,self.n,self.H=NN//48,NN,H
        self.p=rotor.sets
        self.y={}
        for i in (0,1):
            for om in SPEEDS:
                y=rotor.system[i][om]
                data=(y.full_mu,np.eye(len(y.full_mu)),y.full_G,y.stats)
                self.y[i,om]=Factored(y.b,om,8,H,{'Q':y.full_P},data)
        tab=load(INIT/'optimum.csv')
        self.sep=np.array([[float(r[k]) for k in ('k_kNm','d_kNsm')] for r in tab[:2]])
        self.com=np.array([float(tab[2][k])for k in ('k_kNm','d_kNsm')])
        self.pt=self.com
        self.s={(i,om,j):Speed(Trial(self.y[i,om],self.p[i],mm.rv,*self.pt,nm=10),j)
                for i in (0,1) for om in SPEEDS for j in range(3)}

@lru_cache(1)
def build():
    return Refined(os.environ['ROTOR_GEOMETRY'])

t.build=build

def reference(m,out):
    refs=[]
    data=[]
    cuts=[]
    for i,path in enumerate('PQ'):
        x,g,tgt,res=m.propose(0,0,path,0)
        e,peaks=t.band(m.y,m.p,i,x,0,tol=1.e-8)
        need(e['low']-1.e-6<=g<=e['high']+1.e-6,'Nominal')
        cover,details=t.fixed_cover(m.y,m.p,x,tgt,g,0,3.e-8)
        refs.append(dict(path=path,k=x[0],d=x[1],**cover,upper=e['high'],width_ppm=1.e6*(e['high']/cover['lower']-1.)))
        data+=peaks
        cuts+=details
        print('Nominal',refs[-1],flush=True)
    need(refs[1]['upper']<refs[0]['lower'] and all(0<r['width_ppm']<0.1 for r in refs),'Nominal optima')
    emit(out,'references',refs)
    emit(out,'nominal',data)
    emit(out,'support',cuts)
    return refs

def tip(root,which,jobs):
    os.environ['ROTOR_GEOMETRY']=which
    build.cache_clear()
    m=build()
    out=root/'tip'
    out.mkdir(exist_ok=True)
    rows=[dict(path=r['path'],c=int(r['c']),k=float(r['k']),d=float(r['d']))for r in load(COMMANDS)]
    emit(out,'commands',rows)
    refs=reference(m,out)
    t.collect(out,rows,refs,jobs)

def probe(root,which,interior=True):
    import device
    from local_envelope import envelope
    dest=root/'demand'
    td=root/'tip'
    if load(td/'commands.csv')!=load(COMMANDS):raise ValueError('Command mismatch')
    model=construct(which,None)
    if interior:
        cmd=d.policy(COMMANDS)
        channels=device.inspect(dest,cmd,H)
        device.validate(cmd,channels,dest,model)
        envelope(dest,dest)
    else:
        device.replay(dest,td,dest,model)
        from itertools import product
        verification=[]
        tr,z,ratio=model
        for v in load(DATA/'loaded_demand/results/witnesses.csv'):
            j='PQ'.index(v['path'])
            family=v['family']
            y=z.system[j][float(v['Omega'])]
            p=z.sets[j]
            cmd=d.policy(COMMANDS)[v['path']]
            k,dd,dm=d.delivered(cmd,d.CORNERS[int(v['corner'])])
            amp=np.array([complex(float(v['blade%d_re'%i]),float(v['blade%d_im'%i])) for i in (1,2,3)])
            need(abs(np.linalg.norm(amp)-1)<1.e-10,'Unit input')
            resp,_,_,err=solve_physical(y,p,p.mi*ratio*(1+dm*1.e-6),1000*k,1000*dd,0,float(v['omega']),amplitudes=amp)
            force,travel=abs(resp[1:,0]@np.exp(1j*float(v['azimuth'])*y.orders))
            u=624.4 if family=='sector'else 374.6
            test=624.5 if family=='sector'else 374.8
            need(max(err)<1.e-10,'Force probe')
            verification.append(dict(path=v['path'],Omega=v['Omega'],family=family,quantity=v['quantity'],
                    omega=v['omega'],corner=v['corner'],norm=u,force_N=u*force,travel_mm=u*travel/1000,
                    test_N=test,test_force_N=test*force,residual=max(err)))
        emit(dest,'retained_loads',verification)

def verify(root,which):
    os.environ['ROTOR_GEOMETRY']=which
    build.cache_clear()
    import gain_bounds
    import nodal, equilibrium
    out=root/'tip'
    shutil.copyfile(root/'observation.csv',out/'observation.csv')
    gain_bounds.write(out,out)
    nodal.run(out,out)
    equilibrium.compare(root,which,construct)
    probe(root,which,False)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=['interior','pilot','demand','tip','verify','all'])
    p.add_argument('geometry',choices=['fixed','refit'])
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=4)
    opt=p.parse_args()
    root=opt.output.resolve()/opt.geometry
    if root.is_relative_to(DATA) or not __debug__:raise ValueError('Use an external output directory and enable assertions')
    root.mkdir(exist_ok=True,parents=True)
    os.chdir(root)
    if opt.mode in ('pilot','demand','all'):demand(root,opt.geometry,opt.workers,opt.mode=='pilot')
    if opt.mode in ('tip','all'):tip(root,opt.geometry,opt.workers)
    if opt.mode in ('interior','all'):probe(root,opt.geometry,True)
    if opt.mode in ('verify','all'):verify(root,opt.geometry)

