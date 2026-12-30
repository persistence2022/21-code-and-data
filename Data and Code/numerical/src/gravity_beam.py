from pathlib import Path
import os,sys,time
import numpy as np
from scipy.linalg import solve_banded
from ports import BASE,c,ref,assemble_rotor,ports,act,write,Dynamic,channel,beta

class Bare:
    def __init__(self,b,om,N,gravity=True):
        self.b=b;self.om=om;self.N=N
        self.n=np.arange(-N,N+1)
        ns=len(self.n)
        self.ns=ns
        nd=b['M'].shape[0];self.nd=nd
        K=(b['K']+om*om*b['S']).toarray()
        M=b['M'].toarray();G=b['G'].toarray()*.5*float(gravity)
        self.bw=3*ns+1
        size=ns*nd
        prest=np.zeros((2*self.bw+1,size))
        mass=prest.copy()
        for j in range(-3,4):
            t=np.arange(max(j,0),nd+min(j,0))
            I=t[:,None]*ns+np.arange(ns)
            m=self.bw-j*ns
            prest[m,I]=K.diagonal(j)[:,None]
            mass[m,I]=M.diagonal(j)[:,None]
            prest[m-1,I[:,1:]]=-G.diagonal(j)[:,None]
            prest[m+1,I[:,:-1]]=-G.diagonal(j)[:,None]
        self.pre=prest[:,mass.any(axis=0) | np.any(prest!=0,axis=0)]
        assert self.pre.shape==prest.shape
        self.mass=mass
        L=np.zeros((nd,3))
        L[-2,0]=1; L[-1,1]=1;L[:,2]=b['H']
        self.L=L
        self.rhs=np.kron(L,np.eye(ns)).reshape(nd*ns,3,ns).transpose(0,2,1).reshape(nd*ns,-1)
    def compliance(self,w):
        v=w+self.om*self.n
        z=v*v-1j*self.b['alpha']*v
        pencil=(self.pre.reshape(2*self.bw+1,self.nd,self.ns)-self.mass.reshape(2*self.bw+1,self.nd,self.ns)*z).reshape(2*self.bw+1,-1)
        out=solve_banded((self.bw,self.bw),pencil,self.rhs,check_finite=False,overwrite_ab=True)

        q=out.reshape(self.nd,self.ns,-1)
        result=np.stack([q[-2],q[-1],np.einsum('d,dni->ni',self.L[:,2],q)],axis=1)
        return result.reshape(3*self.ns,3*self.ns)
    def tower(self,W,w,r):
        idx=(self.n+r)%3==0
        link=np.eye(self.ns,k=-1)+np.eye(self.ns,k=1)
        V=np.zeros((self.ns*3,np.sum(idx)))
        V[2::3,:]=link[:,idx]
        v=w[:,None]+self.om*self.n[idx]
        R=.75*v**4/(c['K_T_N_m']-c['M_T_kg']*v*v+1j*c['C_T_N_s_m']*v)
        X=W@V
        Y=V.T@W
        den=np.eye(idx.sum())-R[:,:,None]*(V.T@X)
        return W+X@np.linalg.solve(den,R[:,:,None]*Y)
    def controlled(self,W,w,path,designs):
        if path==2:scale=beta;slot=0
        else:scale=beta/self.b['rest_slope' if path==1 else 'poly']; slot=1
        q0=W[:,0::3,self.N*3]
        coeff=W[:,slot::3,self.N*3]*scale
        B=W[:,0::3,slot::3]*scale
        T=W[:,slot::3,slot::3]*scale**2
        v=w[:,None,None]+self.om*self.n
        mi,k,d=[arr[None,:,None] for arr in designs.T]
        a=act(v,mi,k,d)
        rhs=a*coeff[:,None,:]
        den=np.eye(self.ns)+a[:,:,:,None]*T[:,None,:,:]
        s=np.linalg.solve(den,rhs[...,None])[...,0]
        q=q0[:,None,:]-np.einsum('wij,wdj->wdi',B,s,optimize=True)
        return np.linalg.norm(q,axis=-1)*1e6
    def evaluate(self,w,designs,paths=(1,2)):
        w=np.atleast_1d(w)
        out=np.empty((len(w),len(designs),3,len(paths)))
        for start in range(0,len(w),32):
            a=slice(start,start+32);u=w[a]
            U=np.stack([self.compliance(x)for x in u])
            for j,r in enumerate([0,1,-1]):
                T=self.tower(U,u,r)
                for l,path in enumerate(paths):
                    out[a,:,j,l]=self.controlled(T,u,path,designs)
        return out
def parabolic(w,X):
    n=len(w);Y=X.reshape(n,-1)
    mx=Y.max(axis=0);z=w[Y.argmax(axis=0)]
    i,h=np.where((Y[1:-1]>Y[:-2])&(Y[1:-1]>=Y[2:]))
    a,b,d=Y[i,h],Y[i+1,h],Y[i+2,h]
    vals=b+.125*(a-d)**2/(2*b-a-d)
    loc=w[i+1]+(w[1]-w[0])*.5*(d-a)/(2*b-a-d)
    for j,f,v in zip(h,loc,vals):
        if v>mx[j]:mx[j]=v;z[j]=f
    return mx.reshape(X.shape[1:]),z.reshape(X.shape[1:])
def test():
    b=assemble_rotor(2)
    om=1.27;w=np.array([6.54,6.89,7.41])
    designs=np.array([[c['mi_kg']*1.07,127740,130492],[c['mi_kg'],0,141634]])
    s=Bare(b,om,4,False)
    a=s.evaluate(w,designs)
    F=Dynamic(b,om)
    for j in range(2):
        F.make(j+1)
        for l,x in enumerate(designs):
            g=channel(F.carrier(w,5),*x)
            err=max(abs(g/a[:,l,:,j]-1).ravel())
            print('band solver test',j,l,err)
            assert err<.000005
    f=Bare(b,om,4)
    A=f.compliance(7.12)
    assert np.linalg.norm(A-A.T)/np.linalg.norm(A)<.00001
    u=7.2;z=f.evaluate([u],designs)
    assert abs(z-a[:1]).max()>1
    x=np.linspace(5,9,401)
    pk,loc=parabolic(x,np.c_[1-(x-6.753)**2,2-(x-7.012)**2])
    assert max(abs(loc-[6.753,7.012]))<1e-11

def run(folder,smoke=False):
    folder=Path(folder)
    lib=np.loadtxt(BASE/'input'/'candidates.csv',delimiter=',',skiprows=1)
    rows=[];curves=[];checks=[]
    settings=[(4,4,.005),(4,6,.01),(8,4,.005)]
    speeds=ref['speeds_rad_s']; ratios=ref['inertance_ratio']
    if smoke:
        settings=[(2,3,.04)];speeds=[1.27];ratios=[1.07];lib=lib[[18,43,59]]
    inputs=np.array([[r,*line] for r in ratios for line in lib])
    designs=inputs[:,[0,2,3]].copy();designs[:,0]*=c['mi_kg']


    for div,N,step in settings:
        b=assemble_rotor(div)
        for om in speeds:
            job=Bare(b,om,N)
            w=np.linspace(5,9,round(4/step)+1);t0=time.perf_counter()
            z=job.evaluate(w,designs)
            for stride in ([1,2] if step==.005 else [1]):
                pk,loc=parabolic(w[::stride],z[::stride])
                for j,data in enumerate(inputs):
                    for t in range(2):
                        h=pk[j,:,t];s=np.argmax(h)
                        rows.append([div,N,step*stride,om,t+1,*data,*h,*loc[j,:,t],h[s],s+1])
            if div==8:
                p,at=parabolic(w,z)


                strong=Bare(b,om,6)
                for t in range(2):
                    for r in ratios:
                        ij=np.flatnonzero(inputs[:,0]==r)
                        j=ij[p[ij,:,t].max(axis=1).argmin()]
                        for index in sorted(set([j,ij[18],ij[43]])):
                            sector=np.argmax(p[index,:,t])
                            f=at[index,sector,t];peak=p[index,sector,t]
                            val=job.evaluate([f],designs[[index]])[0,0,sector,t]
                            refv=strong.evaluate([f],designs[[index]])[0,0,sector,t]
                            checks.append([om,t+1,r,inputs[index,1],sector+1,f,peak,val,refv,abs(val/peak-1),abs(refv/val-1)])
                if om==1.27:
                    for t in range(2):
                        for j in np.where((inputs[:,0]==1.07)&np.isin(inputs[:,1],[19,44,56,64]))[0]:
                            curves.extend(np.c_[np.tile([div,N,om,t+1,*inputs[j]],(len(w),1)),w,z[:,j,:,t],z[:,j,:,t].max(axis=1)])
            print('Gravity beam',div,N,om,'s',round(time.perf_counter()-t0,2),flush=True)
    write(folder,'gravity_beam','subdivision,N,step,Omega,path,ratio,id,k,d,collective,lower,upper,omega_C,omega_L,omega_U,worst,mode',rows)
    if checks:
        write(folder,'gravity_spots','Omega,path,ratio,id,mode,omega,interpolated,direct,N6,frequency_error,truncation_error',checks)
        write(folder,'gravity_curves','subdivision,N,Omega,path,ratio,id,k,d,omega,collective,lower,upper,worst',curves)
        assert np.max(np.array(checks)[:,-2:])<.0005
if __name__=='__main__':
    if '--test' in sys.argv:test()
    else:run(sys.argv[1] if len(sys.argv)>1 else BASE/'results','--smoke' in sys.argv)
