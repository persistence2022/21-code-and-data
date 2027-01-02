from pathlib import Path
import sys
import argparse
from functools import lru_cache

BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'loaded_tuning'))
from loaded import build,np,mm,emit,load,need,command
from blade_solver import solve_physical

def verify(src,out):
    m=build()
    probes=load(src/'responses.csv')
    boxes=load(src/'loaded_boxes.csv')
    policy=load(src/'commands.csv')
    phi=2*np.pi*np.arange(3)/3
    ell=np.array([0,1,-1])
    Q=np.exp(1j*np.outer(phi,ell))/np.sqrt(3)
    norm=np.linalg.norm
    need(norm(Q.conj().T@Q-np.eye(3))<1.e-12,'Cyclic basis')
    result=[]
    controls=[]
    for index,row in enumerate(probes):
        path=row['path']
        idx='PQ'.index(path)
        omega=float(row['carrier'])
        speed=float(row['Omega'])
        y=m.y[idx,speed]
        p=m.p[idx]
        box,=[a for a in boxes if a['path']==path]
        lo,hi=[np.array([float(a['k']),float(a['d'])])for a in policy if a['path']==path]
        c,r,ek,ed=(float(row[a])for a in ('c','residual_ppm','dk','dd'))
        need(abs(c)<=75 and abs(r)<=25 and max(abs(ek),abs(ed))<=1000,'Delivered state')
        k,d=command(c,25,lo,hi)*(1+1.e-6*np.array([ek,ed]))
        mi=p.mi*mm.rv*(1+1.e-6*(c+r))
        need(max(abs(v/float(row[a])-1)for a,v in [('mi_kg',mi),('k',k),('d',d)])<1.e-12,'Common parameters')
        balance=[]
        def solve(v):
            x,_,_,err=solve_physical(y,p,mi,1000*k,1000*d,0,omega,amplitudes=v,external=False)
            balance.append(max(err))
            return x[0].ravel()
        T=np.column_stack([solve(b)for b in np.eye(3)])
        B=np.column_stack([solve(v)for v in Q.T])
        gram=B.conj().T@B
        norms=norm(B,axis=0)
        serv=float(box['gain_upper'])
        spectral=np.linalg.svd(T,compute_uv=False)[0]
        residual=norm(gram-np.diag(norms**2))/norm(gram)
        basis_error=norm(T@Q-B)/norm(B)
        op_error=abs(spectral/max(norms)-1)
        support='CLU'.index(row['sector'])
        need(abs(norms[support]/float(row['gain'])-1)<1.e-10,'Control probe')
        need(spectral<=serv*(1+1.e-10) and serv<=1.001*float(box['ref_lo']),'Common tip bound')
        data=B.reshape((3,len(y.orders),3))
        shifted=np.exp(1j*phi[:,None,None]*(y.orders[:,None]+ell))/np.sqrt(3)
        coefficient=np.sum(shifted.conj()*data,axis=0)
        phase_error=norm(data-shifted*coefficient)/norm(data)
        need(max(residual,basis_error,op_error,phase_error)<1.e-10,'Symmetry')
        partial=data[0].conj().T@data[0]
        single=norm(partial-np.diag(partial.diagonal()))/norm(partial)
        leading=dict(id=index,path=path,Omega=speed,omega=omega,state=row['case'],support=row['sector'])
        def normal(v):
            return v/norm(v)
        x=np.array([1.,1.,1.])*np.exp(1j*np.array([0.,1.23,-.49]))
        z=np.array([.33,.72,1.])*np.exp(1j*np.array([.23,-1.17,.98]))
        axes=np.eye(3)
        for key,v in zip(('single1','single2','single3','equal','unequal'),[*axes,normal(x),normal(z)],strict=True):
            f=Q.conj().T@v
            value=solve(v) if key in ('equal','unequal') else T[:,int(key[-1])-1]
            actual=norm(value)
            mixed=np.sqrt(np.sum(abs(f)**2*norms**2))
            difference=abs(actual**2/mixed**2-1)
            vector_error=norm(value-B@f)/actual
            need(max(difference,vector_error,abs(norm(v)-1))<1.e-10 and actual<=spectral*(1+1.e-10),'Mixture')
            controls.append(dict(**leading,case=key,tip=actual,quadrature=mixed,energy_error=difference,vector_error=vector_error,
                C=abs(f[0])**2,L=abs(f[1])**2,U=abs(f[2])**2,ratio=actual/spectral))
        need(max(balance)<1.e-10,'Physical balance')
        result.append(dict(**leading,k=k,d=d,mi_kg=mi,nominal_kg=p.mi*mm.rv,tip_ceiling=serv,C=norms[0],L=norms[1],U=norms[2],
                   operator=spectral,spectral_error=op_error,shift_error=phase_error,gram_error=residual,basis_error=basis_error,
                   single_blade_gram=single,residual=max(balance)))
    need(len(result)==36 and len(controls)==180,'Input count')
    need(max(t['single_blade_gram']for t in result)>.1,'Single blade countercheck')
    out.mkdir(parents=True,exist_ok=True)
    emit(out,'transfer',result)
    emit(out,'mixtures',controls)
    for tab,fields in [(result,'operator spectral_error shift_error gram_error basis_error single_blade_gram residual'),(controls,'energy_error vector_error ratio')]:
        for key in fields.split():
            print(key,min(row[key]for row in tab),max(row[key]for row in tab))

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('output',type=Path)
    ap.add_argument('--source',type=Path,default=BASE/'loaded_tuning')
    args=ap.parse_args()
    verify(args.source,args.output)
