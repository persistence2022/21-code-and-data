from model import *

def iterative(y,w,r=6,tol=4.e-13,steps=15):
    P=y.full_P.copy()
    P[:,1]*=y.b['rest_slope']/bc.beta
    m,n=P.shape[0],y.L
    r=min(m,r)
    F=np.ascontiguousarray(-.5*y.full_G)
    v=w+y.om*y.orders
    a=1-(v**2-1j*y.alpha*v)[:,None]*y.full_mu[None,:]
    Q=np.diag(np.ones(n-1),1)+np.diag(np.ones(n-1),-1)
    low=np.diag(a[:,:r].reshape(-1))+np.kron(Q,F[:r,:r])
    fac=lu_factor(low,check_finite=False)
    rhs=np.zeros((n,m,3*n),dtype=complex)
    for i in range(n):rhs[i,:,3*i:3*i+3]=P
    normrhs=np.linalg.norm(rhs,axis=(0,1))
    if min(normrhs[:2])<=0:raise ArithmeticError('Zero tip or route load')

    scale=np.where(normrhs>0,normrhs,1.)
    U=np.zeros_like(rhs);R=rhs.copy()
    zero=not F.any()
    for iteration in range(1,steps+1):
        U[:,:r]+=lu_solve(fac,R[:,:r].reshape(n*r,-1),check_finite=False).reshape(n,r,-1)
        U[:,r:]+=R[:,r:]/a[:,r:,None]
        R=rhs-a[...,None]*U
        if not zero:

            B=np.ascontiguousarray(U.transpose(1,0,2))
            prod=(F@B.view(float).reshape(m,-1)).view(complex).reshape(m,n,-1).transpose(1,0,2)
            R[:-1]-=prod[1:];R[1:]-=prod[:-1]
        err=float(max(np.linalg.norm(R,axis=(0,1))/scale))
        if not np.isfinite(err):break
        if err<tol:
            B=(P.T@U).reshape(3*n,3*n)
            defect=np.linalg.norm(B-B.T)/np.linalg.norm(B)
            if defect<1.e-10:
                return (B+B.T)*.5,err,defect,iteration


    if min(normrhs)==0:
        from copy import copy
        z=copy(y);z.full_P=y.full_P.copy();z.full_P[:,2]=z.full_P[:,0]
        B,e,d=bc._direct(z,w);B[2::3,:]=0;B[:,2::3]=0
    else:B,e,d=bc._direct(y,w)
    return B,e,d,0

def test(home,dest,small=False):
    trials=[(2,3,1.27,7.3271484375,0,2),(8,6,1.,6.95,1,1),
            (12,8,.75,6.529296875,1,0),(12,8,1.27,7.3271484375,0,2)]
    out=[];last=None
    p=sr.params(home,5)
    for div,h,om,w,i,j in (trials[:1] if small else trials):
        if div==2:
            b=bc.assemble_rotor(2)
            y=bc.Energy(b,om,4,3,bc.curvature(b,2))
            pp=p
        else:
            if div!=last:
                geom=locked(home,div);last=div
            y=bc.Energy(geom.b,om,4,h,geom.paths[i]['base'])
            pp=params(p,geom,'length')[i]
        t=tic();ref,r0,d0=bc._direct(y,w);direct=tic()-t
        for r in (4,8):
            t=tic();U,e,d,num=iterative(y,w,r);duration=tic()-t
            err=np.linalg.norm(ref-U)/np.linalg.norm(ref)
            change=0.;defect=0.
            for sector in range(3):
                for k,c in ((0.,80.),(2000.,210.),(568.6690758213355,114.97733310686814)):
                    a=ports_at(y,w,sector,pp,U,k,c)
                    b0=ports_at(y,w,sector,pp,ref,k,c)
                    change=max(change,abs(a.gain/b0.gain-1.))
                    defect=max(defect,a.discrepancy,b0.discrepancy)
            assert err<1e-9 and change<1e-9 and max(e,d)<1e-10
            out.append(dict(div=div,H=h,Omega=om,omega=w,profile=i,r=r,iterations=num,
                          direct_s=direct,iterative_s=duration,relative_matrix=err,relative_gain=change,
                          condensation_check=defect,original_residual=r0,original_symmetry=d0,residual=e,symmetry=d))
            print(div,om,w,r,num,round(direct,4),round(duration,4),err,change,e,d,flush=True)
    save(dest,'operator_tests',out)
if __name__=='__main__':test(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv)

