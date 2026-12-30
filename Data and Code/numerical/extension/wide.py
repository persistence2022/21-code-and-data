from pathlib import Path
import sys,os,json,hashlib,platform,datetime,time
import numpy as np
import scipy
from scipy.optimize import minimize,minimize_scalar
D=Path(__file__).resolve().parent
BASE=D.parent
sys.path.insert(0,str(BASE/'src'))
from ports import assemble_rotor,Dynamic,channel,ports,beta,c,kc,mc,write
from gravity_beam import Bare,parabolic

conf=json.loads((D/'design.json').read_text(encoding='utf8'))
def set_mix(F,x):

    F.L=(1-x)*ports(F.b,2)[0]+x*ports(F.b,1)[0]
    F.P=F.U.T@F.L
    F.prod=np.einsum('ij,ik->ijk',F.P,F.P).reshape(len(F.P),9)
    F.F0=(F.prod[1:].T@(1/F.lam[1:])).reshape(3,3)
    F.F1=(F.prod[1:].T@(1/F.lam[1:]**2)).reshape(3,3)
    return F
def parts(F,w,m):
    code={1:1,2:1,3:1,4:3,5:4,6:5,7:5}[m]
    u,B,R=F.carrier(w,code)
    if m==3:B[...,1,1]+=F.F0[1,1]
    if m in (1,6):R=np.zeros_like(R)
    return u,B,R

def cached_response(models,step,m):
    w=np.linspace(5.,9.,round(4/step)+1)
    data=[parts(F,w,m) for F in models]

    z=np.concatenate([t[0]for t in data],axis=1)
    B=np.concatenate([t[1]for t in data],axis=1)
    R=np.concatenate([t[2]for t in data])

    u=B[...,0,0].copy();v=B[...,0,1].copy();p=B[...,0,2].copy()
    a=B[...,1,1].copy();b=B[...,1,2].copy();l=B[...,2,2].copy()
    z2=z**2
    A=kc-2*mc*z2
    B2=(kc+mc*z2)**2
    mov=lambda f:np.moveaxis(f[1:],0,-1)
    def solve(r,x,detail=False):
        k=x[0]*1000;d=x[1]*1000
        alpha=A-B2/(kc+k-(r*c['mi_kg']+2*mc)*z2+1j*d*z)
        g=alpha/(1+alpha*a)
        q0=u[0]-g[0]*v[0]*v[0]
        if m in (1,6):
            values=abs(q0).reshape(len(models),len(w),1)*1e6
        else:
            t=p-g*v*b
            h=l-g*b*b
            tower=R*t[0,:,None]/(1-R*(h[0,:,None]+mov(h)))
            q=q0[:,None]+t[0,:,None]*tower
            y=mov(t)*tower
            val=np.concatenate([abs(q0[:,None]),np.sqrt(abs(q)**2+abs(y)**2)],axis=1)
            values=val.reshape(len(models),len(w),3)*1e6
        if detail:return w,values
        i=values[:,1:-1,:]
        u1=values[:,:-2,:];u2=values[:,2:,:]
        mask=(i>u1)&(i>=u2)
        z1=i[mask];z2a=u1[mask];z3=u2[mask]
        peak=z1+.125*(z2a-z3)**2/(2*z1-z2a-z3)
        return max(np.max(values),peak.max(initial=0))
    return solve

def search(response,r):
    upper=conf['upper_kN_m'];lo,hi=conf['d_kNs_m'];bounds=[(0,upper),(lo,hi)]
    fun=lambda x:response(r,x)
    jobs=[]
    for j,(a,b) in enumerate(conf['starts']):
        P=np.array([[a,b],[a+80,b],[a,b+10]],dtype=float)
        res=minimize(fun,[a,b],bounds=bounds,method='Nelder-Mead',options={'maxiter':conf['maxiter'],'xatol':conf['tol_x'],'fatol':conf['tol_y'],'initial_simplex':P})
        jobs.append([j,*res.x,res.fun,int(res.success),res.nfev])
    for j,(ax,x) in enumerate([(0,0),(0,upper),(1,lo),(1,hi)],3):
        direction=lambda v:[x,v] if ax==0 else [v,x]
        res=minimize_scalar(lambda h:fun(direction(h)),bounds=bounds[1-ax],method='bounded',options={'xatol':conf['tol_x']/10,'maxiter':conf['maxiter']})
        jobs.append([j,*direction(res.x),res.fun,int(res.success),res.nfev])
    assert all(t[4]for t in jobs)
    winner=min(jobs,key=lambda t:t[3])
    return winner,jobs

def check():
    b=assemble_rotor(2)
    m0=Dynamic(b,0)
    for x in [0.,.37,1.]:
        f=set_mix(m0,x)
        assert abs(f.P[0,1]/f.P[0,0]-beta)<1e-8
    a=[set_mix(Dynamic(b,om),1.) for om in conf['speeds']]
    for m in range(1,8):
        solver=cached_response(a,.01,m)
        w,g=solver(1.07,[500.,120.],True)
        y=channel(parts(a[1],w,m),1.07*c['mi_kg'],500e3,120e3)
        h=y[:,:1] if m in (1,6) else y
        assert np.max(abs(h/g[1]-1))<1e-9

    v=np.linspace(2.46,11.54,181)
    R=a[0].F0[1,1];k=780e3;d=120e3;mi=c['mi_kg']*1.07
    p=kc-2*mc*v*v;s=kc+mc*v*v
    Y=kc+k-(mi+2*mc)*v*v+1j*d*v
    A=p-s*s/Y
    A1=p/(1+p*R)-(s/(1+p*R))**2/(Y-s*s*R/(1+p*R))
    err=np.max(abs(A1/(A/(1+A*R))-1))
    assert err<1e-12
    print('Wide-box identities verified, maximum error',err,flush=True)
def scheme(folder,smoke=False):
    b=assemble_rotor(2 if smoke else 4)
    M=[Dynamic(b,om)for om in conf['speeds']]
    u=Dynamic(b,0)
    jobs=[];picks=[];curve=[]
    for mix in ([.5]if smoke else np.linspace(0,1,conf['mix_count'])):
        for p in M:set_mix(p,mix)
        t=set_mix(u,mix)
        residual=t.F0[1,1]
        coeff=t.P[0,1]/t.P[0,0]
        assert abs(coeff-beta)<1e-8
        mass=1/t.P[0,0]**2
        ratio=conf['path_mix_ratio']
        flagged=mix==1. or mix==0.
        options=range(1,8)if flagged or smoke else (2,3,5,7)
        ratios=conf['ratios']if flagged else [ratio]
        mesh=cached_response(M,conf['check_step'],7)
        for j in options:
            sol=cached_response(M,conf['search_step'],j)
            for r in ratios:
                winner,allruns=search(sol,r)
                jobs.extend([[mix,r,j,*t] for t in allruns])
                st,k,d,peak,_,_=winner
                gain=mesh(r,[k,d])
                peak_error=abs(gain/peak-1)
                correction=(1-r*c['mi_kg']*beta**2/mass)*kc**2*residual/(1+kc*residual)
                picks.append([mix,r,j,st,k,d,peak,gain,peak_error,residual,kc*residual,coeff,mass,correction/1000])
        print('Path fraction',round(mix,3),'continuous candidates',len(picks),flush=True)
    write(folder,'wide_search','fraction,ratio,method,start,k_kNm,d_kNsm,estimated,success,calls',jobs)
    write(folder,'wide_candidates','fraction,ratio,method,start,k_kNm,d_kNsm,predicted,mesh,abs_transfer,residual,loading,beta,mass,shift_kNm',picks)

def evaluate(folder,smoke=False):
    choices=np.loadtxt(folder/'wide_candidates.csv',delimiter=',',skiprows=1,ndmin=2)
    if smoke:
        choices=choices[[1,6]].copy()
        choices[:,0]=1.
    else:choices=choices[np.isin(choices[:,0],[0,1])]
    sample=np.c_[choices[:,1]*c['mi_kg'],choices[:,4]*1e3,choices[:,5]*1e3]
    div=2 if smoke else 4
    b=assemble_rotor(div)
    finer=assemble_rotor(4 if smoke else 8)
    out=[];spots=[]
    for om in ([1.27] if smoke else conf['speeds']):
        job=Bare(b,om,4)
        step=.05 if smoke else conf['gravity_step']
        w=np.linspace(5.,9.,round(4/step)+1)
        g=job.evaluate(w,sample)
        print('Wide gravity check',om,flush=True)
        for stride in [1,2]:
            pk,at=parabolic(w[::stride],g[::stride])
            for j,row in enumerate(choices):
                path=0 if row[0]==1 else 1
                peaks=pk[j,:,path];s=int(peaks.argmax())
                out.append([*row[:6],om,step*stride,*peaks,s+1,at[j,s,path],peaks[s]])
        if not smoke:
            coarse=job
            strong=Bare(finer,om,6)
            pk,at=parabolic(w,g)
            for j,row in enumerate(choices):
                path=0 if row[0]==1 else 1
                peaks=pk[j,:,path];s=int(peaks.argmax());loc=at[j,s,path]
                here=coarse.evaluate([loc],sample[[j]])[0,0,s,path]
                refined=strong.evaluate([loc],sample[[j]])[0,0,s,path]
                spots.append([*row[:3],om,s+1,loc,peaks[s],here,refined,abs(here/peaks[s]-1),abs(refined/here-1)])
    write(folder,'wide_gravity','fraction,ratio,method,start,k_kNm,d_kNsm,Omega,step,collective,lower,upper,mode,omega,worst',out)
    if spots:
        write(folder,'wide_spots','fraction,ratio,method,Omega,mode,omega,estimate,direct,refined,interp_error,discretization_error',spots)
def digest(x):
    with x.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def key(inputs):
    import os

    common=[D/'design.json',D/'wide.py',BASE/'config'/'study.json',BASE/'config'/'inputs.csv']
    scripts=[BASE/'src'/n for n in ('cycle_check.py','ports.py','modal_check.py','gravity_beam.py')]
    value=[(f.relative_to(BASE).as_posix() if f.is_relative_to(BASE)else f.as_posix(),digest(f)) for f in common+scripts+sorted((BASE/'input').glob('*.csv'))+inputs]
    value+=[('graph',os.environ.get('P21_SOURCE_GRAPH'))]
    value+=[('python',platform.python_version()),('system',platform.platform()),('numpy',np.__version__),('scipy',scipy.__version__)]
    return hashlib.sha256(json.dumps(value).encode()).hexdigest()
def trial(folder):
    check()
    scheme(folder,True)
    evaluate(folder,True)
    assert len(np.loadtxt(folder/'wide_gravity.csv',delimiter=',',skiprows=1))==4
    print('Wide range pilot complete',flush=True)
def cached(home,stage,fn,inputs,outputs):
    logs=home/'logs';root=logs/'wide_pilot' if stage=='test' else home/'results'
    root.mkdir(parents=True,exist_ok=True)
    marker=logs/('wide_'+stage+'.json')
    sig=key([root/(s+'.csv')for s in inputs])
    if marker.exists():
        a=json.loads(marker.read_text(encoding='utf8'))
        if a['fingerprint']==sig and all((root/f).is_file()and digest(root/f)==h for f,h in a['outputs'].items()):
            print('Verified extension checkpoint',stage,flush=True)
            return
    t0=time.perf_counter();start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    fn(root)
    hashes={s+'.csv':digest(root/(s+'.csv')) for s in outputs}
    record=dict(fingerprint=sig,outputs=hashes,started=start,seconds=time.perf_counter()-t0)
    marker.write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    print('Saved extension',stage,round(record['seconds'],2),flush=True)
def main(home):
    home=Path(home).resolve()
    cached(home,'test',trial,[],['wide_search','wide_candidates','wide_gravity'])
    cached(home,'search',scheme,[],['wide_search','wide_candidates'])
    cached(home,'evaluation',evaluate,['wide_candidates'],['wide_gravity','wide_spots'])
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else BASE)
