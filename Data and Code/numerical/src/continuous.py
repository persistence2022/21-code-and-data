import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize,minimize_scalar
from cycle_check import BASE, independent_projection

def prepare(p,ratio,kind,h=.01,N=4):
    M,K,S,G,H,C=p
    mi=82912.09757158830*ratio
    b=.047291655534648*.009559727689317
    mc=7850*np.pi*.02**2*61.5/6
    kc=2.1e11*np.pi*.02**2/61.5
    om=np.array([.75,1.,1.27])[:,None]
    w=np.linspace(5.,9.,round(4/h)+1)[None,:]
    def base(v):
        return K+S*om**2+b*kc-(M+2*b*mc)*v**2+1j*C*v,b*(kc+mc*v**2)**2,kc-(mi+2*mc)*v**2,1j*v
    def sigma(v):
        return .75*H**2*v**4/(1839990-403748*v**2+17238.2j*v)
    def z(parts,k,d):
        a,t,y,v=parts
        return a-t/(k+y+d*v)
    def peak(g):
        val=g.max(axis=-1)
        a,c,d=g[...,:-2],g[...,1:-1],g[...,2:]
        mask=(c>a)&(c>=d)
        tmp=c[mask]+.125*(a[mask]-d[mask])**2/(2*c[mask]-a[mask]-d[mask])
        return max(val.max(),tmp.max(initial=0))*1e6
    z0=base(w)
    if kind==1:
        return lambda x: peak(abs(1/z(z0,x[0]*1e3,x[1]*1e3)))
    if kind==2:
        zz=[base(w+2*j*om) for j in (-1,1)]
        rr=[sigma(w+j*om) for j in (-1,1)]
        def tower(x):
            k,d=x*1e3
            zc=z(z0,k,d)
            candidates=[abs(1/zc)]
            for other,info in zip(zz,rr):
                side=z(other,k,d)
                ret=info/(side-info)
                candidates.append(np.sqrt(1+abs(ret)**2)/abs(zc-info*(1+ret)))
            return peak(np.array(candidates))
        return tower
    n=np.arange(-N,N+1)
    m=len(n)
    om=om[:,:,None]
    w=w[:,:,None]
    freq=w+om*n
    parts=base(freq)
    Ht=sigma(freq)
    R=Ht[None,:,:,:]*(np.mod(n[None,None,None,:]+np.array([0,1,-1])[:,None,None,None],3)==0)
    diag=np.zeros_like(R)
    diag[...,1:]+=R[...,:-1]
    diag[...,:-1]+=R[...,1:]
    def all_terms(x):
        k,d=x*1e3
        piv=z(parts,k,d)[None,:,:,:]-diag
        c1=np.full_like(piv,-G/2)
        c2=-R[...,1:-1]
        U=np.zeros_like(piv)
        U[...,N]=1
        for l in range(m-1):
            g=c1[...,l]/piv[...,l]
            piv[...,l+1]-=g*c1[...,l]
            U[...,l+1]-=g*U[...,l]
            if l<m-2:
                f=c2[...,l]/piv[...,l]
                piv[...,l+2]-=f*c2[...,l]
                U[...,l+2]-=f*U[...,l]
                c1[...,l+1]-=f*c1[...,l]
        U[...,-1]/=piv[...,-1]
        U[...,-2]=(U[...,-2]-c1[...,-2]*U[...,-1])/piv[...,-2]
        for l in range(m-3,-1,-1):
            U[...,l]=(U[...,l]-c1[...,l]*U[...,l+1]-c2[...,l]*U[...,l+2])/piv[...,l]
        return peak(np.linalg.norm(U,axis=-1))
    return all_terms

def run(folder):
    folder=Path(folder)
    models=independent_projection()
    rows=list(csv.DictReader((folder/'grid_fine.csv').open(encoding='utf-8')))
    results=[]
    for ratio in (.95,1,1.07,1.14):
        sub=[r for r in rows if float(r['ratio'])==ratio]
        for kind in (1,2,3):
            metric='isolated' if kind==1 else 'worst'
            target={i:max(float(t[metric]) for t in sub if int(t['id'])==i) for i in range(1,65)}
            nominal=next(r for r in sub if int(r['id'])==min(target,key=target.get))
            objective=prepare(models,ratio,kind)
            starts=[np.array([float(nominal['k']),float(nominal['d'])])/1000,np.array([250.,145.]),np.array([400.,190.])]
            candidates=[]
            for j,x0 in enumerate(starts):
                opt=minimize(objective,x0,method='Nelder-Mead',bounds=((0,500),(80,210)),options={'xatol':1e-5,'fatol':1e-7,'maxiter':400,'initial_simplex':np.array([x0,x0+np.array([25 if x0[0]<475 else -25,0]),x0+np.array([0,12 if x0[1]<198 else -12])])})
                candidates.append([ratio,kind,j,opt.x[0]*1000,opt.x[1]*1000,opt.fun,int(opt.success),opt.nfev])
            for j,axis,w in ((3,0,0),(4,0,500),(5,1,80),(6,1,210)):
                def f(a):
                    return objective(np.array([w,a]) if axis==0 else np.array([a,w]))
                opt=minimize_scalar(f,method='bounded',bounds=(80,210) if axis==0 else (0,500),options={'xatol':1e-6})
                x=[w,opt.x] if axis==0 else [opt.x,w]
                candidates.append([ratio,kind,j,x[0]*1000,x[1]*1000,opt.fun,int(opt.success),opt.nfev])
            results.extend(candidates)
            print(min(candidates,key=lambda x:x[5]),flush=True)
    assert all(x[-2] for x in results)
    np.savetxt(folder/'continuous_search.csv',results,delimiter=',',comments='',fmt='%.17g',header='ratio,method,search,k,d,estimated_peak,converged,evaluations')

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE/'results')
