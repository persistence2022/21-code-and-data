from pathlib import Path
import os,sys,json,time,datetime,hashlib
import numpy as np
from scipy.integrate import quad
import wide as w
from ports import beta,c,kc,mc,assemble_rotor,Dynamic,ports,write,act
from gravity_beam import Bare,parabolic

D=Path(__file__).resolve().parent
cfg=w.conf
n_grid=cfg['mix_count']
r0=cfg['path_mix_ratio']
def mix_response(A,wgrid,X,designs):



    v=np.atleast_1d(wgrid)
    out=np.empty((len(v),len(X),3))
    tip=beta*(1-X);theta=beta*X/A.b['rest_slope']
    for start in range(0,len(v),20):
        sl=slice(start,start+20);a=v[sl]
        WT=np.stack([A.compliance(j) for j in a])
        freq=a[:,None,None]+A.om*A.n
        mi,k,d=[j[None,:,None]for j in designs.T]
        Z=act(freq,mi,k,d)
        for ind,r in enumerate([0,1,-1]):
            U=A.tower(WT,a,r)
            q0=U[:,0::3,3*A.N]
            e=tip[None,:,None,None];t=theta[None,:,None,None]
            K00=U[:,None,0::3,0::3];K01=U[:,None,0::3,1::3]
            K10=U[:,None,1::3,0::3];K11=U[:,None,1::3,1::3]
            T0=K00*e+K01*t
            T1=K10*e+K11*t
            V=T0*e+T1*t
            rhs=Z*(K00[:,:,:,A.N]*e[...,0]+K10[:,:,:,A.N]*t[...,0])
            z=np.linalg.solve(np.eye(A.ns)+Z[...,None]*V,rhs[...,None])
            q=q0[:,None,:]-(T0@z)[...,0]
            out[sl,:,ind]=np.linalg.norm(q,axis=-1)*1e6
    return out

def theory(dest,divs):
    a=np.loadtxt(w.BASE/'input'/'blade5.csv',skiprows=1,delimiter=',')
    x=a[:,0]-a[0,0];EI=a[:,2];L=x[-1]
    grid=np.linspace(0,1,n_grid);curves=[];cross=[];match=[]
    for div in divs:
        b=assemble_rotor(div);f=Dynamic(b,0)
        direct=beta/b['rest_slope']
        d0=lambda s:beta*(L-s)
        d1=lambda s:direct
        def integral(u,v,start=0,end=L):
            return quad(lambda s:u(s)*v(s)/np.interp(s,x,EI),start,end,epsabs=1e-20,epsrel=1e-11,points=x[(x>start)&(x<end)],limit=200)[0]


        dd=lambda s:d1(s)-d0(s)
        Pfirst=(f.U[-2,0]*beta)**2/f.lam[0]
        h0=integral(d0,d0)-Pfirst
        h1=integral(d0,dd)
        h2=integral(dd,dd)
        for z in grid:
            ff=w.set_mix(f,z)
            a0=ff.F0[1,1];a1=ff.F0[0,1];a2=ff.F0[0,0]
            approx=h0+2*z*h1+z*z*h2
            et=lambda s:d0(s)+z*dd(s)
            direct_sum=integral(et,et)
            cross.append([div,z,h0,h1,h2,Pfirst,approx,a0,kc*a0,a1,a2,a1/np.sqrt(a2*a0),direct_sum,
                          abs(approx-direct_sum+Pfirst)/direct_sum,abs(a0-approx)/direct_sum])
        for t,fun in enumerate([d0,d1]):
            total=integral(fun,fun)
            for s in np.unique(np.r_[np.linspace(0,L,501),x]):
                curves.append([div,t,s,s/L,fun(s),np.interp(s,x,EI),fun(s)**2/np.interp(s,x,EI),integral(fun,fun,0,s)/total if s>0 else 0.,integral(fun,fun,s,L)/total if s<L else 0.])
        for om in cfg['speeds']:
            f=Dynamic(b,om)
            for z in (0.,1.):
                ff=w.set_mix(f,z)
                beta1=f.P[0,1]/f.P[0,0]
                scale=beta/beta1
                for correction in (0,1):
                    f=w.set_mix(f,z)
                    if correction:

                        f.P[:,1]*=scale
                        f.prod=np.einsum('ij,ik->ijk',f.P,f.P).reshape(len(f.P),9)
                    test=w.cached_response([f],.005,7)
                    for k,d in ((127.740,130.492),(65.668,130.967),(1010.039,101.653)):
                        match.append([div,om,z,beta1,beta1/beta-1,correction,f.P[0,1]/f.P[0,0],r0,k,d,test(r0,[k,d])])
    write(dest,'static_flexibility','subdivision,fraction,h0,h1,h2,first,polynomial,mesh,loading,tip_cable,tip_tip,coherence,integral,identity_error,mesh_error',cross)
    write(dest,'span','subdivision,fixed,length,fraction,arm,EI,density,cumulative,remaining',curves)
    write(dest,'rematched','subdivision,Omega,fixed,beta1,offset,rematched,beta_used,ratio,k_kNm,d_kNsm,peak',match)
    assert max(t[-2]for t in cross)<1e-10

def candidates(home,dest,pilot=False):
    div=2 if pilot else 4
    b=assemble_rotor(div)
    base=[Dynamic(b,om)for om in cfg['speeds']]
    proposals=np.loadtxt(home/'results'/'wide_candidates.csv',delimiter=',',skiprows=1)
    mixes=np.unique(proposals[:,0])
    if pilot:mixes=mixes[::10]

    fun=[w.cached_response([w.set_mix(m,x)for m in base],cfg['search_step'],7)for x in mixes]
    ext=[];search=[]
    for j,H in [(8,[fun[0],fun[-1]]),(9,fun)]:
        def combined(r,y):return max(h(r,y)for h in H)
        winner,logs=w.search(combined,r0)
        search.extend([[j,*q]for q in logs])
        ext.append([j,*winner[1:3]])
    for j,z in [(10,.5),(11,0.),(12,1.)]:
        t=proposals[(proposals[:,0]==z)&(proposals[:,1]==r0)&(proposals[:,2]==7)]
        assert len(t)==1
        ext.append([j,*t[0,4:6]])
    rows=[]
    for z,h in zip(mixes,fun):
        p=proposals[proposals[:,0]==z]
        for e in p:
            if pilot and e[1]!=r0:continue
            rows.append([z,*e[1:3],*e[4:6],e[7]])
        for j,k,d in ext:rows.append([z,r0,j,k,d,h(r0,[k,d])])
    write(dest,'joint_search','method,start,k_kNm,d_kNsm,predicted,success,calls',search)
    write(dest,'joint_candidates','fraction,ratio,method,k_kNm,d_kNsm,mesh',rows)
    theory(dest,[2] if pilot else [4,8])

def evaluate(dest,div,N,om,pilot=False):
    p=np.loadtxt(dest/'joint_candidates.csv',delimiter=',',skiprows=1)
    k=p[:,3]*1e3;d=p[:,4]*1e3
    designs=np.column_stack([p[:,1]*c['mi_kg'],k,d]);X=p[:,0]
    step=.05 if pilot else cfg['gravity_step']
    grid=np.linspace(5,9,round(4/step)+1)
    b=assemble_rotor(div)
    A=Bare(b,om,N)
    z=mix_response(A,grid,X,designs)
    rows=[]
    for stride in (1,2):
        g,at=parabolic(grid[::stride],z[::stride])
        for j,t in enumerate(p):
            i=g[j].argmax()
            rows.append([div,N,om,step*stride,*t[:5],*g[j],*at[j],i+1,g[j,i]])
    label=tag(div,N,om)
    write(dest,label,'subdivision,N,Omega,step,fraction,ratio,method,k_kNm,d_kNsm,collective,lower,upper,omega_C,omega_L,omega_U,mode,worst',rows)
    print('Verified grid',label,'designs',len(p),flush=True)
def tag(v,n,s):return 'joint_'+'%d_%d_%03d'%(v,n,round(s*100))
def pilot_run(home,dest):
    A=Bare(assemble_rotor(2),1.27,4)
    X=np.array([0.,.1,.61,1.])
    design=np.array([[c['mi_kg']*r0,k,d]for k,d in [(0,120e3),(200e3,130e3),(780e3,140e3),(1000e3,120e3)]])
    grid=np.array([6.,6.735,7.23,7.5])
    z=mix_response(A,grid,X,design)
    a=A.evaluate(grid,design)
    e=max(abs(z[:,[0,-1]]/np.stack([a[:,0,:,1],a[:,-1,:,0]],axis=1)-1).ravel())
    assert e<1e-10
    print('Physical-coordinate end point check',e,flush=True)

    U=Bare(A.b,1.27,4,False);x=mix_response(U,grid,X,design)
    f=Dynamic(A.b,1.27)
    for i,q in enumerate(X):
        w.set_mix(f,q)
        y=w.channel(f.carrier(grid,5),*design[i])
        assert np.max(abs(y/x[:,i,:]-1))<1e-5
    candidates(home,dest,True)
    evaluate(dest,2,4,1.27,True)

def main(home):
    home=Path(home).resolve()
    dest=home/'results'/'path'
    logs=home/'logs'/'path';logs.mkdir(exist_ok=True,parents=True)
    dest.mkdir(exist_ok=True,parents=True)
    test=logs/'pilot';test.mkdir(exist_ok=True)
    def block(folder,key,call,sources,names):
        sig=w.key([Path(__file__).resolve(),home/'results'/'wide_candidates.csv']+sources)
        file=logs/(key+'.json')
        if file.exists():
            obj=json.loads(file.read_text(encoding='utf8'))
            if obj['sig']==sig and all((folder/name).is_file() and w.digest(folder/name)==sha for name,sha in obj['outputs'].items()):
                print('Verified path checkpoint',key,flush=True)
                return
        s=time.perf_counter()
        start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
        call()
        out={name+'.csv':w.digest(folder/(name+'.csv'))for name in names}
        rec=dict(sig=sig,outputs=out,started=start,seconds=time.perf_counter()-s)
        tmp=file.with_suffix('.pending')
        tmp.write_text(json.dumps(rec,indent=2)+'\n',encoding='utf8')
        os.replace(tmp,file)
        print('Finished',key,'seconds',round(rec['seconds'],2),flush=True)
    files=['static_flexibility','span','rematched','joint_candidates','joint_search']
    block(test,'pilot',lambda:pilot_run(home,test),[],files+[tag(2,4,1.27)])
    block(dest,'proposals',lambda:candidates(home,dest),[],files)
    for d,n in [(4,4),(8,6)]:
        for om in cfg['speeds']:
            name=tag(d,n,om)
            block(dest,name,lambda:evaluate(dest,d,n,om),[dest/'joint_candidates.csv'],[name])

if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else w.BASE)

