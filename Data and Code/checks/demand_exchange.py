import math,sys,tempfile
from pathlib import Path
import numpy as np
from numpy.linalg import norm
from scipy.sparse.linalg import LinearOperator,gmres
from demand_scan import (read,emit,systems,settings,SPEEDS,channel_code,BASE,HERE)
from demand_direct import solve_one
from demand_bound import harmonic_bound,need

def energy_response(trial,i,p,mi,k,d,j,w,speed,H):






    from preload import hessian
    s=trial.geom.s
    v=trial.match.sides[i]
    T=s.U
    G=s.a['G']
    M=T.T@(s.b['M']@T)
    K=np.eye(len(M))+speed**2*s.a['S']+trial.match.T*(T.T@(hessian(s.mesh,trial.geom.x,v.e)@T))
    f,g,h=trial.geom.paths[i]['base']['Q'].T
    need(norm(g-v.g)/norm(g)<1.e-10 and norm(f-s.t)/norm(f)<1.e-10,'Work vectors')
    L=2*H+1
    D=len(M)
    order=np.arange(-H,H+1)
    nu=w+speed*order
    select=np.flatnonzero((order+(0,1,-1)[j])%3==0)
    phi=-np.sqrt(3.)*.5*(nu[select]**2)/np.sqrt(p.KT)
    block=np.zeros((L,len(select)))
    for z,m in enumerate(select):
        if m>0:block[m-1,z]=phi[z]
        if m+1<L:block[m+1,z]=phi[z]
    tower=1+(1j*p.CT*nu[select]-p.MT*nu[select]**2)/p.KT
    root=np.sqrt(p.kc)
    def split(x):
        return x[:D*L].reshape(L,D),x[D*L:D*L+L]/root,x[D*L+L:]
    def act(X,A):return X.real@A+1j*(X.imag@A)
    def vec(x):
        b,u,y=split(x)
        rot=act(b,K)+(1j*s.b['alpha']*nu-nu**2)[:,None]*act(b,M)
        grav=act(b,G)
        rot[1:]-=grav[:-1]*.5
        rot[:-1]-=grav[1:]*.5
        r=b@g
        el=p.kc*(r-u)
        line=el-p.mc*nu**2*(2.*r+u)
        terminal=(k*1000+1j*d*1000*nu-mi*nu**2)*u-el-p.mc*nu**2*(r+2.*u)
        rot+=np.outer(line,g)+np.outer(block@y,h)
        return np.r_[rot.ravel(),terminal/root,tower*y+block.T@(b@h)]
    n=L*(D+1)+len(select)
    rhs=np.zeros(n,complex)
    rhs[D*H:D*(H+1)]=f
    trace=[]
    matrix=LinearOperator((n,n),matvec=vec,dtype=np.complex128)
    x,flag=gmres(matrix,rhs,rtol=2.e-12,atol=0.,restart=85,maxiter=4,callback=trace.append,callback_type='pr_norm')
    error=norm(vec(x)-rhs)/norm(rhs)
    need(flag==0 and error<3.e-11,('Full energy solve',flag,error))
    b,u,_=split(x)
    return np.stack([1.e6*(b@f),p.kc*(b@g-u)/np.sqrt(3.),1.e6*u/np.sqrt(3.)]),error,len(trace)

def cross(z,orders):
    size=norm(z,axis=1)
    need(size.min()>0,'Empty spectrum')
    magnitude=abs(z)/size[:,None]
    phase=np.exp(1j*np.angle(z))

    phase[abs(z)==0.]=1.
    controls=np.array([a*b for a in magnitude for b in phase])
    lo,hi=harmonic_bound(controls,orders,32768)


    energy=np.log(size[0]/size[1])
    def logratio(m,n):return np.log(lo[m]/hi[n]),np.log(hi[m]/lo[n])
    m1,m2=logratio(0,2),logratio(1,3)
    p1,p2=logratio(0,1),logratio(2,3)
    m=.5*np.add(m1,m2)
    p=.5*np.add(p1,p2)
    shape=np.array(logratio(0,3))
    need((m+p)[0]<=shape[0]+1e-14 and (m+p)[1]>=shape[1]-1e-14,'Overlap of crossed terms')
    r={'norm_P':size[0],'norm_Q':size[1],'log_norm':energy,
       'log_shape_lo':shape[0],'log_shape_hi':shape[1],'log_peak_lo':energy+shape[0],'log_peak_hi':energy+shape[1],
       'log_magnitude_lo':m[0],'log_magnitude_hi':m[1],'log_phase_lo':p[0],'log_phase_hi':p[1]}
    for i,c in enumerate(('PP','PQ','QP','QQ')):
        r['crest_'+c+'_lo']=lo[i]
        r['crest_'+c+'_hi']=hi[i]
    for n,v in zip(('M_at_P','M_at_Q','phase_at_P','phase_at_Q'),(m1,m2,p1,p2)):
        r[n+'_lo'],r[n+'_hi']=v
    return r

def compute(data,fine,target):
    data,fine,target=Path(data).resolve(strict=True),Path(fine).resolve(strict=True),Path(target).resolve()
    for base in (data,fine,HERE.parent):
        need(not (base.is_relative_to(target) or target.is_relative_to(base)),'Separate results')
    need(not target.exists() or not any(target.iterdir()),'Choose a new target')
    target.mkdir(exist_ok=True,parents=True)
    pairs=read(fine/'fixed_phase.csv')
    common={(r['id'],r['basis']):r for r in pairs}
    need(len(common)==len(pairs)==288,'Common checks')
    peaks={(q['id'],q['quantity']):float(q['frequency']) for q in read(fine/'fine_peaks.csv')}
    check,spectra,diagnosis,draw=[],[],[],[]
    for micro in (100,500):
        with tempfile.TemporaryDirectory(dir=target) as tmp:
            trial,z,rv=systems(data,Path(tmp),576,micro,(8,))
        for label,rows,_,_ in settings(data,576,8,micro):
            if label not in ('joint','retain'):continue
            k,d=[float(rows[0][col])for col in ('k_kNm','d_kNsm')]
            for ispeed,speed in enumerate(SPEEDS):
                for j in range(3):
                    ids=[channel_code(576,8,micro,label,i,ispeed,j)for i in (0,1)]
                    for key in ('elastic','stroke','centre_force','centre_stroke'):
                        matched=[]
                        w=sum(peaks[c,key] for c in ids)*.5
                        for i,c in enumerate(ids):
                            p=z.sets[i]
                            base=common[c,key]
                            need(w==float(base['omega']),'Common frequency')
                            y=z.system[i][speed]
                            x,e,it,bal=solve_one(y,p,k,d,j,w)
                            lo,hi=harmonic_bound(x[1:],y.orders,16384)
                            comp=np.r_[norm(x[0]),lo,abs(x[1:,8]),norm(x[1:],axis=1),hi]
                            saved=np.array([float(base[t]) for t in
                              ('tip','elastic','stroke','centre_force','centre_stroke','energy_force','energy_stroke','elastic_hi','stroke_hi')])
                            need(max(abs(comp/saved-1.))<1.e-9,('Common point mismatch',c,key))
                            alt,err,its=energy_response(trial,i,p,p.mi*rv,k,d,j,w,speed,8)
                            diff=norm(alt-x,axis=1)/norm(x,axis=1)
                            need(max(diff)<1.e-8,('Field solve check',c,key,diff,err))
                            check.append(dict(id=c,basis=key,omega=w,krylov=its,residual=err,
                                        tip_rel=diff[0],force_rel=diff[1],stroke_rel=diff[2]))
                            for m,a,b in zip(y.orders,x[1],x[2],strict=True):
                                spectra.append(dict(id=c,basis=key,omega=w,order=m,force_re=a.real,
                                               force_im=a.imag,stroke_re=b.real,stroke_im=b.imag))
                            matched.append(x)
                        for u,q in ((1,'elastic'),(2,'stroke')):
                            diagnosis.append(dict(P=ids[0],Q=ids[1],basis=key,omega=w,quantity=q,
                                             **cross(np.array(matched)[:,u,:],y.orders)))
                    if micro==500 and label=='retain':

                        for i,c in enumerate(ids):
                            y=z.system[i][speed]
                            for w in sorted(set(np.linspace(5.,9.,161)).union(
                                    peaks[c,u]for u in ('tip','elastic','stroke'))):
                                x,e,it,bal=solve_one(y,z.sets[i],k,d,j,w)
                                lo,hi=harmonic_bound(x[1:],y.orders,8192)
                                draw.append(dict(id=c,omega=w,tip=norm(x[0]),elastic_lo=lo[0],elastic_hi=hi[0],
                                            stroke_lo=lo[1],stroke_hi=hi[1],residual=e,equilibrium=bal))
                print('Full-coordinate control',micro,label,speed,len(check),flush=True)
    need(len(check)==288==len(diagnosis) and len(spectra)==17*len(check),'Control coverage')
    for name,rows in (('energy_check',check),('paired_spectra',spectra),
                      ('crossed',diagnosis),('response_grid',draw)):
        emit(target/(name+'.csv'),rows)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Common-carrier and full-coordinate controls for the device envelopes.')
    p.add_argument('--data',type=Path,default=BASE)
    p.add_argument('--fine',type=Path,required=True)
    p.add_argument('--results',type=Path,required=True)
    a=p.parse_args()
    compute(a.data,a.fine,a.results)

