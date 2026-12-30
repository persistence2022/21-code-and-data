from pathlib import Path
import sys
import numpy as np
from cycle_check import BASE,independent_projection

def check(p,om,design,change,n,rotor=None):
    M,K,S,G,H,C=p
    beta=np.sqrt(.047291655534648*.009559727689317)
    mc=7850*np.pi*.02**2*61.5/6
    kc=2.1e11*np.pi*.02**2/61.5
    mt=403748.
    if rotor is not None:
        beta,mc,kc,mt=[float(rotor[x]) for x in ('beta','mc','kc','MT')]
    mi,k,d=[s[:,None,None] for s in design.T]
    A=M+2*beta**2*mc
    B=2*mc+mi
    f=mc*beta/B
    eff=A-f*mc*beta
    linear=K*(1+change[:,:,None])+S*om**2+beta**2*kc
    CT=17238.2
    KT=1839990
    if rotor is not None:CT=float(rotor['CT']); KT=float(rotor['KT'])
    S0=mt-1.5*H**2/eff
    assert min(S0[:,0,0])>0
    x=np.broadcast_to(np.eye(14),(len(k),14,14)).copy()
    def dx(t,x):
        psi=t*om+2*np.pi/3*np.arange(3)
        v=np.cos(psi)[None,:,None]
        a=np.sin(psi)[None,:,None]
        blade,tower,aux=x[:,:3],x[:,3:4],x[:,4:7]
        vb,vt,va=x[:,7:10],x[:,10:11],x[:,11:14]
        fb=-(linear-G*v)*blade+beta*kc*aux-C*vb
        fa=beta*kc*blade-(kc+k)*aux-d*va
        ft=-KT*tower-CT*vt+H*(om**2*v*blade+2*om*a*vb).sum(axis=1,keepdims=True)
        r=(fb-f*fa)/eff
        dt=(ft-H*(v*r).sum(axis=1,keepdims=True))/S0
        db=r-H*v*dt/eff
        da=fa/B-f*db
        return np.concatenate((x[:,7:],db,dt,da),axis=1)
    step=2*np.pi/om/n
    for j in range(n):
        t=j*step
        a=dx(t,x)
        b=dx(t+step/2,x+a*step/2)
        c=dx(t+step/2,x+b*step/2)
        e=dx(t+step,x+c*step)
        x+=step/6*(a+2*b+2*c+e)
    return np.max(abs(np.linalg.eigvals(x)),axis=1)

def run(folder):
    f=Path(folder)
    p=independent_projection()
    g=np.loadtxt(f/'grid_fine.csv',skiprows=1,delimiter=',')
    z=np.loadtxt(f/'mixed_fine.csv',skiprows=1,delimiter=',')
    c=np.loadtxt(f/'speed_sweep.csv',skiprows=1,delimiter=',')
    t=np.vstack([np.c_[np.zeros((len(g),4)),g[:,[0,5,2,1,6,7]]],z[:,[0,1,2,3,4,9,6,5,10,11]],np.c_[2+c[:,1],np.zeros((len(c),3)),c[:,0],-c[:,1],c[:,5],82912.09757158830*c[:,0],c[:,3:5]]])
    result=[]
    for om in np.unique(t[:,6]):
        b=t[t[:,6]==om]
        x=check(p,om,b[:,7:],b[:,1:4],256)
        y=check(p,om,b[:,7:],b[:,1:4],512)
        result.append(np.c_[b,x,y,abs(x-y)])
    arr=np.vstack(result)
    np.savetxt(f/'floquet.csv',arr,delimiter=',',comments='',fmt='%.17g',header='model,delta1,delta2,delta3,ratio,id,Omega,inertance,k,d,rho256,rho512,abs_change')
    print(arr.shape,arr[:,-3:].max(axis=0))
    assert arr[:,-2].max()<1 and arr[:,-1].max()<5e-4

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE/'results')

