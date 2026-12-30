from pathlib import Path
import sys,os,json,time,datetime
import numpy as np
import wide as w
import refine
from ports import c,assemble_rotor,write
from gravity_beam import Bare,parabolic
D=Path(__file__).resolve().parent
stable=[.75,1.,1.27]
def name(om):return 'periodic_%03d'%round(om*100)
def sig(infiles):return w.key([Path(__file__).resolve(),D/'refine.py']+infiles)
def storage(home):
    root=Path(home)/'results'/'enclosure'
    logs=Path(home)/'logs'/'enclosure'
    for d in (root,logs):d.mkdir(parents=True,exist_ok=True)
    return root,logs
def checkpoint(home,tag,fn,deps,filenames,src=()):
    root,logs=storage(home)
    folder=logs/'pilot' if tag.endswith('pilot') else root
    folder.mkdir(exist_ok=True)
    code=sig(list(src)+list(deps))
    marker=logs/(tag+'.json')
    if marker.exists():
        q=json.loads(marker.read_text(encoding='utf8'))
        if q['input_code']==code and all((folder/f).exists()and w.digest(folder/f)==sha for f,sha in q['outputs'].items()):
            print('Verified enclosure checkpoint',tag,flush=True)
            return
    t0=time.perf_counter()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    fn(folder)
    t=dict(input_code=code,started=start,seconds=time.perf_counter()-t0,outputs={f:w.digest(folder/f)for f in filenames})
    tmp=marker.with_suffix('.pending');tmp.write_text(json.dumps(t,indent=2)+'\n',encoding='utf8');os.replace(tmp,marker)
    print('Saved enclosure checkpoint',tag,'seconds',round(t['seconds'],2),flush=True)

class Cached:
    tower=Bare.tower
    def __init__(self,z):
        self.om=float(z['om']);self.N=int(z['N']);self.n=np.arange(-self.N,self.N+1)
        self.ns=len(self.n);self.U=z['U'];self.omega=z['omega']
        self.b={'rest_slope':float(z['slope'])}
        self.idx={float(s):i for i,s in enumerate(self.omega)}
    def compliance(self,u):return self.U[self.idx[float(u)]]
def generate(home,folder,om,test=False):
    v=assemble_rotor(2 if test else 8)
    task=Bare(v,om,3 if test else 6)
    grid=np.linspace(5,9,81 if test else 801)
    coeff=[]
    for j,u in enumerate(grid):
        coeff.append(task.compliance(u))
        if j and j%200==0:print('Grid',om,j,flush=True)
    stem=name(om)
    np.savez(folder/(stem+'.npz'),om=om,N=task.N,omega=grid,U=np.asarray(coeff),slope=v['rest_slope'])
    with np.load(folder/(stem+'.npz'))as f:a=Cached(f)
    x=np.loadtxt(home/'results'/'path'/'joint_candidates.csv',skiprows=1,delimiter=',')
    opts=np.c_[x[:,1]*c['mi_kg'],x[:,3:5]*1000]
    z=refine.mix_response(a,grid,x[:,0],opts)
    rows=[]
    for stride in [1,2]:
        yy=z[::stride]
        hh=yy.max(axis=0);at=grid[::stride][yy.argmax(axis=0)]
        gain,pk=parabolic(grid[::stride],yy)
        for j,d in enumerate(x):
            mt=hh[j].argmax()
            rows.append([*d[:5],om,stride*(grid[1]-grid[0]),*hh[j],*at[j],mt+1,hh[j,mt],gain[j].max()])
    write(folder,stem,'fraction,ratio,method,k_kNm,d_kNsm,Omega,step,collective,lower,upper,omega_C,omega_L,omega_U,mode,raw_peak,interpolated',rows)
    if not test:
        q=home/'results'/'path'/(refine.tag(8,6,om)+'.csv')
        a=np.loadtxt(q,skiprows=1,delimiter=',')
        assert np.max(abs(np.array(rows)[:,-1]/a[:,-1]-1))<1e-10
    else:
        u=task.evaluate(grid[:3],opts[[0,-1]])
        assert np.max(abs(z[:3,0]/u[:,0,:,1]-1))<1e-9
        assert np.max(abs(z[:3,-1]/u[:,1,:,0]-1))<1e-9
def main(home):
    home=Path(home)
    cand=home/'results'/'path'/'joint_candidates.csv'
    outs=lambda om:[name(om)+'.npz',name(om)+'.csv']
    checkpoint(home,'grid_pilot',lambda d:generate(home,d,1.27,True),[cand],outs(1.27))
    for om in stable:
        q=home/'results'/'path'/(refine.tag(8,6,om)+'.csv')
        checkpoint(home,name(om),lambda d:generate(home,d,om),[cand,q],outs(om))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else w.BASE)

