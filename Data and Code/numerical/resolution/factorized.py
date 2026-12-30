from model import *
from scipy.linalg import cholesky,solve_triangular,svd,eigh
from numpy.linalg import norm
from bandcover import op

def decompose(M,K,T,soft=None):


    R=cholesky(M,lower=True,check_finite=True)
    L=cholesky(K,lower=True,check_finite=True)
    RT=R.T@T if T is not None else R.T
    A=solve_triangular(L,RT.T,lower=True).T
    _,sig,Vh=svd(A,full_matrices=False,check_finite=True,lapack_driver='gesdd')
    if sig.min()<=0:raise ArithmeticError('Rank loss in factored system')
    V=solve_triangular(L.T,Vh.T,lower=False)
    mu=sig**2
    if soft is None:soft=M
    residual=norm(soft@V-(K@V)*mu)/norm(soft@V)
    ident=norm(V.T@(K@V)-np.eye(len(V)))/np.sqrt(len(V))
    result=dict(sigma_min=sig[-1],mu_min=mu[-1],mu_max=mu[0],sigma_cond=sig[0]/sig[-1],
                mass_defect=residual,energy_defect=ident)
    if T is not None and max(residual,ident)>1e-10:raise ArithmeticError(result)
    return mu,V,result

def nodal(b,om):
    M=b['M'].toarray();K=(b['K']+om**2*b['S']).toarray()
    mu,V,stats=decompose(M,K,None)
    vals=eigh(M,K,driver='gvd')[0]
    stats.update(gvd_min=vals[0],gvd_nonpositive=int((vals<=0).sum()),low8_rel=max(abs(vals[::-1][:8]/mu[:8]-1.)))
    return NS(b=b,om=om,U=V/np.sqrt(mu),lam=1./mu,alpha=b['alpha'],stats=stats)

def factor(s,om,base):
    K=np.eye(len(base['M']))+om**2*base['S']
    mu,V,stats=decompose(s.b['M'].toarray(),K,base['T'],base['M'])
    raw=eigh(base['M'],K,driver='gvd')[0][::-1]
    stats.update(gvd_min=raw[-1],gvd_nonpositive=int((raw<=0).sum()),low8_rel=max(abs(raw[:8]/mu[:8]-1.)))
    assert stats['low8_rel']<1e-9
    G=V.T@(base['G']@V)
    return mu,V,.5*(G+G.T),stats

class Factored(bc.Energy):
    def __init__(self,b,om,p,N,basis,data):
        self.b=b;self.om=om;self.N=N;self.p=p
        self.orders=n=np.arange(-N,N+1);self.L=L=len(n)
        self.alpha=b['alpha']
        mu,V,G,self.stats=data
        P=basis['Q']
        self.high_mass=mu[p]
        self.g=op(G[p:,p:])
        P=V.T@P
        self.full_P=P;self.full_G=G;self.full_mu=mu
        Q,R=np.linalg.qr(P[p:,:])
        U=np.zeros((len(mu),p+3))
        U[:p,:p]=np.eye(p);U[p:,p:]=Q
        self.U=U
        self.Qa=U.T@P
        self.mass=M0=U.T@(mu[:,None]*U)
        self.gravity=G0=U.T@G@U
        E=np.c_[mu[:,None]*U-U@M0,G@U-U@G0]

        E[:p]=0
        E[:,:p]=0
        R=np.linalg.qr(E,mode='r')
        self.Ed,self.Eg=np.hsplit(R,2)
        self.ed=op(self.Ed);self.eg=op(self.Eg)
        self.port_defect=norm(P-U@self.Qa)/norm(P)
        self.gram=norm(U.T@U-np.eye(p+3))
        self.m=p+3
        assert self.port_defect<1e-10 and self.gram<1e-10

def compare(home,dest):
    div=12;h=8
    pair=locked(home,div)
    p=params(sr.params(home,5),pair,'length')
    out=[]
    for om,w in [(0.75,6.529296875),(1.,6.75),(1.27,7.3271484375)]:
        data=factor(pair.s,om,pair.paths[0]['base'])
        for i in [0,1]:
            path=pair.paths[i]['base']
            y=Factored(pair.b,om,4,h,path,data)
            y0=bc.Energy(pair.b,om,4,h,path)
            from operator_check import iterative
            U,r,d,n=iterative(y,w,r=8);U0,*_=iterative(y0,w,r=8)
            diff=norm(U-U0)/norm(U0)
            worst=0.
            for j in range(3):
                for k,damper in [(0.,80.),(2000.,210.),(568.6690758213355,114.97733310686814)]:
                    x=ports_at(y,w,j,p[i],U,k,damper)
                    ref=ports_at(y0,w,j,p[i],U0,k,damper)
                    worst=max(worst,abs(x.gain/ref.gain-1.))
            assert max(worst,diff)<1e-9
            row=dict(speed=om,omega=w,route=i,relative_matrix=diff,relative_gain=worst,**data[-1])
            out.append(row)
            print(om,i,diff,worst,data[-1]['gvd_min'],data[-1]['mu_min'],flush=True)
    save(dest,'factored_vs_direct_coordinates',out)
if __name__=='__main__':compare(Path(sys.argv[1]),Path(sys.argv[2]))

