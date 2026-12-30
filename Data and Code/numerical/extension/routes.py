import sys,os,time,json,datetime
from pathlib import Path
import numpy as np
import wide as w
from ports import beta,c,kc,assemble_rotor,Dynamic,write,act,band
from gravity_beam import Bare,parabolic
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.sparse import csc_matrix

D=Path(__file__).resolve().parent
r0=w.conf['path_mix_ratio']
T=np.loadtxt(w.BASE/'input'/'blade5.csv',delimiter=',',skiprows=1)
A=np.loadtxt(w.BASE/'input'/'chord5.csv',delimiter=',',skiprows=1)
L=T[-1,0]-T[0,0]
station=T[:,0]-T[0,0]
chord=lambda x:np.interp(x,A[:,0]-T[0,0],A[:,1])
EI=lambda x:np.interp(x,station,T[:,2])
onset=[0,.25,.50,.75,.80,.85,.90,.925,.95,.965,.98,.99,.995,1.,-1.]
selected=[.75,.90,.95,.98,-1.]

def interpolation(b,x):
    n=b['div']
    mesh=np.r_[(station[:-1,None]+np.diff(station)[:,None]*np.arange(n)/n).ravel(),L]
    v=np.zeros(2*len(mesh));i=np.clip(np.searchsorted(mesh,x)-1,0,len(mesh)-2)
    h=mesh[i+1]-mesh[i];t=(x-mesh[i])/h
    v[2*i:2*i+4]=[1-3*t*t+2*t**3,h*t*(1-t)**2,3*t*t-2*t**3,h*(t**3-t**2)]
    return v[2:]
def shape(s):
    if s==-1:
        p=np.r_[0,A[:,0]-T[0,0],L]
        e=chord(p)
    elif s==1:p=np.array([0,L]);e=np.array([1.,1.])
    elif s==0:p=np.array([0,L]);e=np.array([1.,0.])
    else:p=np.array([0,s*L,L]);e=np.array([1.,1.,0.])
    return p,e
def offset(b,f,s):
    x,e=shape(s)


    u=np.zeros(len(b['H']))
    u[-1]=e[-1]
    for h,i,j in zip(np.diff(e)/np.diff(x),x,x[1:]):
        u-=h*(interpolation(b,j)-interpolation(b,i))
    scale=beta*f.U[-2,0]/(f.U[:,0]@u)
    assert scale>0
    return scale*u,x,scale*e
def set_route(f,arm):
    p=np.zeros((len(arm),3))
    p[-2,0]=1;p[:,1]=arm;p[:,2]=f.b['H']
    f.L=p;f.P=f.U.T@p
    f.prod=np.einsum('ij,ik->ijk',f.P,f.P).reshape(len(f.P),9)
    f.F0=(f.prod[1:].T@(1/f.lam[1:])).reshape(3,3)
    f.F1=(f.prod[1:].T@(1/f.lam[1:]**2)).reshape(3,3)
    return f

def models(home,dest,smoke=False):
    cfg=w.conf;info=[];traces=[];runs=[];cand=[];tests=[]
    bank=np.loadtxt(home/'results'/'path'/'joint_candidates.csv',skiprows=1,delimiter=',')
    extensions=bank[(bank[:,0]==0)&np.isin(bank[:,2],[9,11,12])]
    assert len(extensions)==3
    for div in ([2,3]if smoke else [4,8]):
        b=assemble_rotor(div)
        v=Dynamic(b,0)
        M=[Dynamic(b,om)for om in cfg['speeds']]
        for s in ([0,.90,1.,-1.] if smoke else onset):
            arm,x,e=offset(b,v,s)
            set_route(v,arm)
            a=v.P[0,1]/v.P[0,0]
            qq=np.unique(np.r_[station,x,A[:,0]-T[0,0]])
            dens=lambda y:np.interp(y,x,e)**2/EI(y)
            def integrate(a,b):
                return quad(dens,a,b,points=qq[(qq>a)&(qq<b)],epsabs=1e-20,epsrel=1e-11,limit=200)[0]
            exact=integrate(0,L);last=integrate(.95*L,L)/exact
            est=v.F0[1,1]+v.P[0,1]**2/v.lam[0]
            cr=np.interp(qq,x,e)/chord(qq)
            max_chord=np.max(cr);terminal=e[-1]
            info.append([div,s,a,max(e),terminal,max_chord,qq[np.argmax(cr)]/L,exact,est,abs(est/exact-1),v.F0[1,1],v.F0[1,1]*kc,last])
            assert abs(a/beta-1)<1e-10
            for t in qq:traces.append([div,s,t,t/L,chord(t),np.interp(t,x,e),EI(t),dens(t)])
            for f in M:set_route(f,arm)
            if div==(2 if smoke else 4):
                for j in [2,3,4,5,7]:
                    obj=w.cached_response(M,cfg['search_step'],j)
                    win,allruns=w.search(obj,r0)
                    runs.extend([[s,j,*r]for r in allruns])
                    cand.append([s,j,*win[1:4]])
                cand.extend([[s,*row[2:5],np.nan]for row in extensions])
            solver=w.cached_response(M,cfg['check_step'],7)
            for k in cand:
                if k[0]==s:tests.append([div,*k[:4],solver(r0,k[2:4])])
            print('Path model',div,s,'cable load',round(kc*v.F0[1,1],6),flush=True)
    write(dest,'route_ports','subdivision,onset,beta,max_offset,terminal,chord_fraction,at_fraction,analytic,mesh,relative_error,residual,loading,tip_share',info)
    write(dest,'route_arms','subdivision,onset,x,fraction,chord,offset,EI,density',traces)
    write(dest,'route_search','onset,method,start,k_kNm,d_kNsm,gain,success,calls',runs)
    write(dest,'route_candidates','onset,method,k_kNm,d_kNsm,predicted',cand)
    write(dest,'route_no_gravity','subdivision,onset,method,k_kNm,d_kNsm,gain',tests)

class Multi(Bare):

    def __init__(self,b,om,N,maps,gravity=True):
        super().__init__(b,om,N,gravity)
        self.loads=np.column_stack([self.L[:,0],*maps,self.L[:,2]])
        self.ids=len(maps);self.np=self.ids+2
        self.port=csc_matrix(self.loads.T)
        eye=np.eye(self.ns)
        self.rhs=np.kron(self.loads,eye).reshape(self.nd*self.ns,self.np,self.ns).transpose(0,2,1).reshape(self.nd*self.ns,-1)
    def compliance(self,w):
        v=w+self.om*self.n;z=v*v-1j*self.b['alpha']*v
        P=(self.pre.reshape(2*self.bw+1,self.nd,self.ns)-self.mass.reshape(2*self.bw+1,self.nd,self.ns)*z).reshape(2*self.bw+1,-1)
        q=solve_banded((self.bw,self.bw),P,self.rhs,check_finite=False,overwrite_ab=True)
        V=(self.port@q.reshape(self.nd,-1)).reshape(self.np,self.ns,-1)
        return V.transpose(1,0,2).reshape(self.np*self.ns,-1)
    def solve(self,W,omlist,h,sample):
        idx=(np.arange(self.ns)[:,None]*self.np+[0,h+1,self.np-1]).ravel()
        V=W[:,idx,:][:,:,idx]
        q=[]
        v=omlist[:,None,None]+self.om*self.n
        mi,k,d=[item[None,:,None]for item in sample.T]
        a=act(v,mi,k,d)
        for r in [0,1,-1]:
            T=self.tower(V,omlist,r)
            col=T[:,:,3*self.N]
            M=T[:,1::3,1::3]
            rhs=a*col[:,None,1::3]
            y=np.linalg.solve(np.eye(self.ns)+a[...,None]*M[:,None],rhs[...,None])
            val=col[:,None,0::3]-(T[:,None,0::3,1::3]@y)[...,0]
            q.append(1e6*np.linalg.norm(val,axis=-1))
        return np.stack(q,axis=-1)
    def allpaths(self,w,designs):
        out=[]
        for start in range(0,len(w),12):
            v=w[start:start+12]
            a=np.stack([self.compliance(zz)for zz in v])
            out.append(np.stack([self.solve(a,v,h,designs[h])for h in range(self.ids)],axis=1))
        return np.concatenate(out,axis=0)
def evaluate(dest,om,smoke=False):
    sel=[.90,-1.] if smoke else selected
    div=2 if smoke else 4;N=3 if smoke else 4
    b=assemble_rotor(div);v=Dynamic(b,0)
    maps=[offset(b,v,s)[0]for s in sel]
    m=Multi(b,om,N,maps)
    p=np.loadtxt(dest/'route_candidates.csv',delimiter=',',skiprows=1)
    X=[p[p[:,0]==s]for s in sel]
    Z=[np.column_stack([np.full(len(q),r0*c['mi_kg']),q[:,2:4]*1000])for q in X]
    fine=assemble_rotor(3 if smoke else 8);ff=Dynamic(fine,0)
    strong=[Multi(fine,om,6,[offset(fine,ff,s)[0]])for s in sel]
    step=.05 if smoke else .005
    grid=np.linspace(5,9,round(4/step)+1)
    g=m.allpaths(grid,Z)
    rows=[];checks=[]
    for stride in [1,2]:
        pk,loc=parabolic(grid[::stride],g[::stride])
        for i,s in enumerate(sel):
            for j,q in enumerate(X[i]):
                z=pk[i,j].argmax()
                w0=loc[i,j,z]
                peak=pk[i,j,z]
                rows.append([om,div,N,step*stride,*q[:4],*pk[i,j],z+1,w0,peak])
                if stride==1:
                    a=strong[i].allpaths(np.array([w0]),[Z[i][[j]]])[0,0,0,z]
                    checks.append([om,*q[:4],z+1,w0,peak,a,abs(peak/a-1)])
    write(dest,name(om),'Omega,subdivision,N,step,onset,method,k_kNm,d_kNsm,collective,lower,upper,mode,omega,peak',rows)
    write(dest,name(om)+'_spots','Omega,onset,method,k_kNm,d_kNsm,mode,omega,estimate,refined,relative_error',checks)
def name(om):return 'route_gravity_%03d'%round(om*100)
def test(home,dest):
    b=assemble_rotor(2);v=Dynamic(b,0);f=Dynamic(b,1.27)
    s=[0,.9,1.,-1.]
    maps=[offset(b,v,t)[0]for t in s]
    assert abs(maps[0][-2]-beta)<1e-10
    assert abs(maps[2][-1]-beta/b['rest_slope'])<1e-9
    om=1.27;N=4;grid=np.array([6.,6.62,7.2,7.45,8.5])
    opt=np.array([[r0*c['mi_kg'],127740.,130492.],[r0*c['mi_kg'],710e3,115e3]])
    M=Multi(b,om,N,maps,False)
    Z=M.allpaths(grid,[opt]*len(s))
    err=[]
    for i in range(len(s)):
        set_route(f,maps[i])
        for j in range(len(opt)):
            y=w.channel(f.carrier(grid,5),*opt[j])
            err.append(np.max(abs(y/Z[:,i,j]-1)))
    a=Bare(b,om,N).evaluate(grid,opt)
    q=Multi(b,om,N,maps).allpaths(grid,[opt]*len(s))
    err1=max(abs(q[:,0]/a[:,:,:,1]-1).max(),abs(q[:,2]/a[:,:,:,0]-1).max())
    assert max(err)<1e-5 and err1<1e-8
    print('Multiport tests',max(err),err1,flush=True)
    write(dest,'route_tests','no_gravity,gravity',[[max(err),err1]])
    models(home,dest,True)
    evaluate(dest,1.27,True)

def main(home):
    home=Path(home).resolve()
    dest=home/'results'/'routes';logs=home/'logs'/'routes'
    pilot=logs/'pilot'
    for d in [dest,logs,pilot]:d.mkdir(exist_ok=True,parents=True)
    def cache(target,key,call,extra,outputs):
        f=logs/(key+'.json')
        k=w.key([Path(__file__).resolve(),home/'results'/'path'/'joint_candidates.csv',*extra])
        if f.exists():
            meta=json.loads(f.read_text(encoding='utf8'))
            if meta['sig']==k and all((target/t).exists() and w.digest(target/t)==sha for t,sha in meta['outputs'].items()):
                print('Verified geometry checkpoint',key,flush=True)
                return
        note=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds');t0=time.perf_counter()
        call()
        info=dict(sig=k,started=note,seconds=time.perf_counter()-t0,outputs={t+'.csv':w.digest(target/(t+'.csv'))for t in outputs})
        tmp=f.with_suffix('.pending')
        tmp.write_text(json.dumps(info,indent=2)+'\n',encoding='utf8');os.replace(tmp,f)
        print('Finished geometry',key,'seconds',round(info['seconds'],2),flush=True)
    base=['route_ports','route_arms','route_candidates','route_no_gravity','route_search']
    cache(pilot,'pilot',lambda:test(home,pilot),[],base+['route_tests',name(1.27),name(1.27)+'_spots'])
    cache(dest,'models',lambda:models(home,dest),[],base)
    for om in w.conf['speeds']:
        cache(dest,name(om),lambda:evaluate(dest,om),[dest/'route_candidates.csv'],[name(om),name(om)+'_spots'])
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else w.BASE)

