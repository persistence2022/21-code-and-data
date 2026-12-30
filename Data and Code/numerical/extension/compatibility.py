from pathlib import Path
import sys,os,hashlib,datetime,time,json
from types import SimpleNamespace
import numpy as np
import pandas as pd
from scipy.linalg import eigh,cho_factor,cho_solve
import wide,limits,routes
import bandcover as bc
import second_box as sb
import second_rotor as sr
import enclose_beam as eb
from ports import beta
from gravity_beam import Bare
D=Path(__file__).resolve().parent
labels=['One mode','Cable','Diagonal','Tip and cable','Static','Tip and cable with slope',
        'First moment','Local constant','Local slope','Ritz','Full, gravity off','Pair and base diagonal']
norm=np.linalg.norm
def first(M,K):
    n=len(M)
    a,f=eigh(M,K,subset_by_index=[n-1,n-1],driver='gvx',check_finite=False)
    return 1/a[0],f[:,0]/np.sqrt(a[0])
def loaded(M,K,P,lam,u,c):


    b=M@u
    W=cho_solve(cho_factor(K-c*M+lam*np.outer(b,b)),P-np.outer(b,u@P))
    W-=np.outer(u,b@W)
    R=P.T@W;R=(R+R.T)*.5
    V=W.T@(M@W);V=(V+V.T)*.5
    return R,V

def reduced(R,V):
    s=np.sqrt(R.diagonal());a=1/s
    l,U=eigh(R*np.outer(a,a))
    use=l>1e-10*l.max()
    assert l.min()>-1e-10 and np.sum(use) in (2,3)
    X=a[:,None]*U[:,use]/np.sqrt(l[use])
    assert norm(X.T@R@X-np.eye(len(l[use])))<1e-9
    l0,Q=eigh(X.T@V@X)
    assert min(l0)>0
    return l0,(R@X@Q).T
def route_info(mw,kind,div):
    b=sr.beam(mw,div)
    x=0 if kind==0 else 1
    if mw==5:
        a=bc.curvature(b,div)


        if kind not in (0,1):
            U=first(a['M'],np.eye(len(a['M'])))[1]
            unit=SimpleNamespace(U=(a['T']@U)[:,None])
            arm,_,_=routes.offset(b,unit,.90 if kind==2 else -1.)
            a['Q'][:,1]=a['T'].T@arm
        else:arm=np.asarray([0.]*len(b['H']));arm[-1]=beta/b['rest_slope']
    else:
        a=limits.integrated(b,mw)
        arm=np.zeros(len(b['H']));arm[-1]=beta/b['rest_slope']
    if kind==0:arm*=0.;arm[-2]=beta
    return b,a,x,arm

class Ports:

    def __init__(self,b,a,om,x):
        self.om=om;self.alpha=b['alpha']
        self.Q=P=a['Q'].copy()
        if not x:P[:,1]=beta*P[:,0]
        M=a['M'];K=np.eye(len(M))+om**2*a['S']
        lam,u=first(M,K)
        self.lam=lam;self.P=u@P;self.L=np.outer(self.P,self.P)
        self.R,self.V=loaded(M,K,P,lam,u,0.)
        self.C,self.H=loaded(M,K,P,lam,u,lam)
        self.mu,self.Z=reduced(self.R,self.V)
        self.scale=np.sqrt(np.diag(self.R+self.L/lam))
        self.sigma=np.sqrt(np.outer(self.R.diagonal(),self.R.diagonal()))
        z,U=eigh(M,K,driver='gvd');eq=1/z[::-1]
        q=U[:,::-1].T@P
        self.A=(q[:,:,None]*q[:,None,:]).reshape(len(z),9)
        self.eigs=eq
        errors=[abs(lam/eq[0]-1),np.max(abs((self.A[0].reshape(3,3)-self.L/lam)/self.sigma))]
        for c,R,V in [(0.,self.R,self.V),(lam,self.C,self.H)]:
            e=eq[1:];g=self.A[1:]
            r=((e/(e-c))@g).reshape(3,3);v=((e/(e-c)**2)@g).reshape(3,3)
            errors.extend([np.max(abs((R-r)/self.sigma)),np.max(abs((V-v)/self.sigma))*eq[1]])
        self.check=errors
        assert max(errors)<1e-5 and max(self.mu)*eq[1]<1+1e-6
        self.J=np.diag([1.,1.,0.])
    def omitted(self,v,m):
        v=np.ravel(v);z=(v**2-1j*self.alpha*v)[:,None,None]
        if m==11:
            return ((1/(1-z[:,0,0,None]/self.eigs[1:]))@self.A[1:]).reshape(-1,3,3)
        if m==10:
            return np.einsum('ij,jk,jl->ikl',1/(1-z[:,0,0,None]*self.mu),self.Z,self.Z)
        if m==9:return self.C+(z-self.lam)*self.H
        if m==8:return np.broadcast_to(self.C,(len(v),3,3))
        A=self.R+z*(self.V if m in (6,7)else 0.)
        if m in (6,4):return self.J@A@self.J
        if m in (5,7):return A
        if m==12:return A*np.array([[1.,1.,0.],[1.,1.,0.],[0.,0.,1.]])
        if m==3:return A*np.eye(3)
        if m==2:return A*np.diag([0.,1.,0.])
        if m==1:return np.zeros_like(A)
        raise ValueError(m)
    def freq(self,v,_):
        v=np.ravel(v);z=(v**2-1j*self.alpha*v)[:,None,None]
        return self.L/(self.lam-z)+self.omitted(v,self.model)
    def defect(self,w,m):


        a=self.omitted(w,m)
        return np.max(abs(a[:,:,1]-beta*a[:,:,0])/(self.scale*self.scale[1]))
    def dynamic_error(self,w,m):
        return np.max(abs((self.omitted(w,m)-self.omitted(w,11))/self.sigma))
def lowmodels(mw,kind,div):
    b,a,x,arm=route_info(mw,kind,div)
    return [Ports(b,a,om,x)for om in limits.speeds(mw)]
def confirm(home,dest):
    checks=[]
    for mw,kind in [(5,0),(5,1),(5,2),(5,3),(10,0),(10,1)]:
        p=sr.params(home,mw)
        for div in [2,4]:
            b,a,x,arm=route_info(mw,kind,div)
            om=limits.speeds(mw)[-1]
            f=Ports(b,a,om,x)
            y=bc.Energy(b,om,4,3,a)
            w=np.array([5.33,6.84,7.61])*p.frequency_scale
            r=1.07;k=470.*p.k_scale;d=130.*p.d_scale;z=np.array([[p.mi*r,k*1e3,d*1e3]])
            if mw==5:
                g=routes.Multi(b,om,3,[arm]).allpaths(w,[z])[:,0,0]
            else:g=sr.solve(Bare(b,om,3),p,w,z)[:,0,1-x]
            for j in range(3):
                s=limits.System(y,p,x,r,k,d,j)
                ok,q=bc.interval(s,w[j],0.);assert ok
                W,er,df=bc.complete(y,w[j])
                a0=limits.Point(y,p,W,w[j],j,x,r,p.k_scale,p.d_scale)
                v=a0.gain(z[:,1:]/np.array([p.k_scale,p.d_scale])/1000)[0]
                sep=abs(v/g[j,j]-1)
                assert sep<5e-5 and abs(q[0]-v)<=q[-1]+1e-9
                checks.append([mw,kind,div,om,w[j],j+1,g[j,j],v,sep,er,df,*f.check,len(f.mu)])
            ids=[1,4,5,6,7,8,9,10,11,12]
            if kind==0:
                assert len(f.mu)==2
                for m in ids:assert f.defect(w,m)<1e-8
                for m in [2,3]:assert f.defect(w,m)>1e-8
                f.model=11
                V=f.freq(w,0);act=sr.device(p,w,z)
                direct=V[:,0,0]-act*V[:,0,1]**2/(1+act*V[:,1,1])
                assert max(abs((direct*(1+act*beta**2*V[:,0,0])/V[:,0,0])-1))<1e-9
            f.model=10
            for c in [0.,1.e-6]:
                a0=f.omitted([c],10)[0];a1=f.omitted([c],7)[0]
                assert np.max(abs((a0-a1)/f.sigma))<1e-10
    bc.save(pd.DataFrame(checks,columns='MW kind div Omega omega mode nodal energy difference solve symmetry lambda_err first_err static_err slope_err local_err local_slope_err rank'.split()),dest/'consistency.csv')
    print('Initial tests',len(checks),'passed. Max nodal difference',max(v[8]for v in checks),flush=True)

def tag(mw,kind,r):return 'blade_%02d_%d_%03d'%(mw,kind,round(100*r))
def one(home,dest,mw,kind,r,pilot=False):
    start=time.perf_counter()
    p=sr.params(home,mw)
    F=lowmodels(mw,kind,2 if pilot else 4)
    div,N=(2,3) if pilot else (8,6)
    b,a,x,arm=route_info(mw,kind,div)
    ys={om:bc.Energy(b,om,4,N,a)for om in limits.speeds(mw)}
    runs=[];settings=[];mat=[];branch=[];points=[];steps=[]
    scale=np.array([p.k_scale,p.d_scale])
    for m in range(1,13):
        for f in F:
            f.model=m
            w=np.linspace(p.band_low,p.band_high,401)
            u=np.r_[w,w-2*f.om,w+2*f.om]
            defect=f.defect(u,m) if kind==0 else np.nan
            err=f.dynamic_error(u,m)
            mat.append([m,f.om,defect,err,len(f.mu),*f.check])


        fun=sb.solver(F,p,7,101 if pilot else 401)
        choice,trace=wide.search(fun,r)
        st,k,d,pred,ok,n=choice
        runs.extend([[m,*t]for t in trace])
        settings.append([m,st,k*scale[0],d*scale[1],pred,sum(t[-1]for t in trace)])
    calls={}
    def scan(k,d):
        key=(k,d)
        if key in calls:return calls[key]
        vals=[];best=0.;ref=len(calls)+1
        for om,y in ys.items():
            for j in range(3):
                s=limits.System(y,p,x,r,k,d,j)
                lo,hi,w,it,boxes=limits.single_band(s,p,best,tol=4e-6)
                steps.append([ref,k,d,om,j+1,lo,hi,w,it,len(boxes),
                    boxes[0,0],boxes[-1,1],int(boxes[:,2].max()),np.max(abs(boxes[1:,0]-boxes[:-1,1]))])
                best=max(best,lo)
                vals.append([lo,hi,w,om,j])
        vals.sort(reverse=True)
        top=max(t[1]for t in vals)
        assert top>=best and top/best-1<=4.01e-6
        calls[key]=(best,top,vals,ref)
        return calls[key]
    for setting in settings:
        lo,hi,lines,idx=scan(*setting[2:4])
        setting.extend([lo,hi,*lines[0][2:4],1+lines[0][-1],idx])
    seed=min(settings,key=lambda a:a[7]);best=seed[7]
    if kind in (0,1) and not pilot:
        old=pd.read_csv(home/'tables'/'design_ranges.csv',float_precision='round_trip')
        v=old[(old.MW==mw)&(old.fraction==kind)&(old.ratio==r)].iloc[0]
        lower=v.wide_lower;upper=min(best,v.wide_upper)
        assert upper>=lower
        branch=[[0,lower,upper,v.wide_anchors,1,v.wide_base_area,v.wide_leaves,v.wide_depth,v.wide_boxes]]
    else:


        cuts=[];seen=set();reuse={}
        def update(u,lim):
            for lo,hi,w,om,j in u[2]:
                if lo<lim or (w,om,j)in seen:continue
                sy=ys[om]
                if (om,w)not in reuse:reuse[(om,w)]=bc.complete(sy,w)
                W,er,df=reuse[om,w]
                v=limits.Point(sy,p,W,w,j,x,r,*scale)
                check=v.gain(np.array([pos/scale]))[0]
                assert lo-check<1e-8 and check-hi<1e-8
                seen.add((w,om,j));cuts.append(v)
                points.append([u[3],om,w,j+1,lo,hi,check,er,df])
        pos=np.array(seed[2:4]);u=scan(*pos);upper=u[1]
        update(u,u[0]*.991)
        covered=False
        for tol in ([.00025,.0004]if pilot else [.000065,.00012,.00024,.0004]):
            for count in range(16):
                mark=upper/(1+tol)
                covered,pt,rep=eb.cover(cuts,mark)
                branch.append([tol,rep[0],upper,len(cuts),int(covered),rep[1],rep[2],rep[3],rep[4]])
                if covered:
                    lower=rep[0];assert abs(rep[1]-260000)<1e-6
                    break
                pos=pt*scale;new=scan(*pos)
                upper=min(upper,new[1])
                if new[0]<mark:continue
                n=len(cuts);update(new,max(mark,.996*new[0]))
                if len(cuts)==n:break
            if covered:break
        if not covered:raise ValueError(('unresolved',kind,r,best,branch[-1]))
    assert upper>=lower and upper/lower-1<.00049
    for u in settings:
        u.extend([lower,upper,max(0.,100*(u[6]/upper-1)),100*(u[7]/lower-1)])
    stem=tag(mw,kind,r)
    def store(name,rows,fields):
        z=pd.DataFrame(rows,columns=fields.split())
        z.insert(0,'ratio',r);z.insert(0,'kind',kind);z.insert(0,'MW',mw)
        bc.save(z,dest/(stem+'_'+name+'.csv'))
    store('decisions',settings,'model start k_kNm d_kNsm predict calls gain_lower gain_upper omega Omega mode ref best_lower best_upper loss_low loss_high')
    store('checks',mat,'model Omega compatibility scaled_error rank eigenvalue_error first_error static_error slope_error local_error local_slope_error')
    store('starts',runs,'model start knorm dnorm predict success calls')
    store('cover',steps,'ref k_kNm d_kNsm Omega mode lower upper witness trials pieces left right depth gap')
    store('boxes',branch,'tol lower upper anchors covered area leaves depth branches')
    store('points',points,'ref Omega omega mode lower upper complete residual symmetry')
    print(stem,'solves',len(calls),'upper loss, %',np.round([u[-1]for u in settings],5),round(time.perf_counter()-start,2),'s',flush=True)
def cases():
    return [(mw,kind,r)for mw in (5,10)for kind in (0,1)for r in wide.conf['ratios']]+[(5,i,1.07)for i in [2,3]]
def block(job):
    home,task=job
    pilot=task[0]==0
    label='port_pilot'if pilot else tag(*task)
    log=home/'logs'/'compatibility'
    dest=log/'pilot' if pilot else home/'results'/'compatibility'
    for u in (log,dest):u.mkdir(parents=True,exist_ok=True)
    dep=[D/n for n in ['compatibility.py','wide.py','routes.py','limits.py','second_box.py','second_rotor.py','bandcover.py','enclose_beam.py','design.json']]
    dep+=[D.parent/'src'/n for n in ['ports.py','gravity_beam.py','modal_check.py']]
    dep+=[home/'results'/'rotors.csv',D.parent/'config'/'study.json',*sorted((D.parent/'input').glob('*.csv'))]
    if not pilot:dep+=[home/'tables'/'design_ranges.csv']
    key=hashlib.sha256((wide.key(dep)+pd.__version__+str(task)).encode()).hexdigest()
    f=log/(label+'.json')
    if f.exists():
        z=json.loads(f.read_text('utf8'))
        if z['fingerprint']==key and all((dest/n).exists() and wide.digest(dest/n)==v for n,v in z['outputs'].items()):
            print('Verified',label,flush=True);return
    t=time.perf_counter();utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    if pilot:confirm(home,dest)
    jobs=[(5,2,1.07),(10,0,1.07)]if pilot else [task]
    files=['consistency.csv']if pilot else []
    for j in jobs:
        one(home,dest,*j,pilot=pilot)
        files.extend([tag(*j)+'_'+name+'.csv' for name in ['decisions','checks','starts','cover','boxes','points']])
    out={n:wide.digest(dest/n)for n in files}
    tmp=f.with_suffix('.pending')
    tmp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-t),indent=2)+'\n',encoding='utf-8')
    os.replace(tmp,f)
def main(root,pilot=False):
    from concurrent.futures import ProcessPoolExecutor
    root=Path(root).resolve()
    block((root,(0,0,0)))
    if pilot:return
    todo=[(root,q)for q in cases()]
    n=max(1,min(4,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or (not os.getenv('BLADE_FORCE_POOL') and all((root/'logs'/'compatibility'/(tag(*q)+'.json')).exists()for _,q in todo)):
        for job in todo:block(job)
    else:
        with ProcessPoolExecutor(max_workers=n)as exc:
            for a in exc.map(block,todo):pass
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot'in sys.argv)



