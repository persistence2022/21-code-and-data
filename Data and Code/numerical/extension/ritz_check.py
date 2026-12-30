from pathlib import Path
import sys,os,json,datetime,time
import numpy as np
import pandas as pd
import wide
from multiblade import MBC,offset,read,build,Dynamic,assemble_rotor,write,c
from gravity_beam import parabolic
D=Path(__file__).resolve().parent

def band(m,omega,r,layers=2):

    v=omega-r*m.om
    rhs=np.zeros(m.dim,complex)
    n=m.n
    if r:
        rhs[n:2*n]=m.output/np.sqrt(2)
        rhs[2*n:3*n]=1j*r*m.output/np.sqrt(2)
    else:rhs[:n]=m.output
    upper=(m.cos+1j*m.sin)*.5
    lower=upper.conj()
    B=[];Q=[]
    for i in range(-layers,layers+1):
        u=(v+3*m.om*i)[:,None,None]
        P=m.K+1j*u*m.C-u*u*m.M
        g=np.zeros((len(v),m.dim,1),complex)
        if not i:g+=rhs[None,:,None]
        if B:
            P-=lower@B[-1];g-=lower@Q[-1]
        z=np.linalg.solve(P,np.concatenate([np.broadcast_to(upper,P.shape),g],axis=2))
        B.append(z[:,:,:-1]);Q.append(z[:,:,-1:])
    for i in range(len(Q)-2,-1,-1):Q[i]-=B[i]@Q[i+1]
    q=np.stack(Q,axis=1)[:,:,:-1,0].reshape(len(v),len(Q),3,n)@m.output
    return np.linalg.norm(q,axis=(1,2))*1e6

def equal_damping(f,a,count):
    p=f.U.T@np.column_stack([np.eye(len(a))[:,-2],a,f.b['H']])
    R=p[count:]/np.sqrt(f.lam[count:,None])
    R/=np.linalg.norm(R,axis=0)
    W,sig,_=np.linalg.svd(R,full_matrices=False)
    Z=W[:,sig>1e-9]/np.sqrt(f.lam[count:,None])
    Z=np.linalg.qr(Z,mode='reduced')[0]
    U=np.zeros((len(a),count+Z.shape[1]))
    U[:count,:count]=np.eye(count);U[count:,count:]=Z
    return 2*c['zeta5']*(U.T@(np.sqrt(f.lam)[:,None]*U))
def arm_at(t,b,f0):
    if t.family==1:
        return t.path*offset(b,f0,1.)[0]+(1.-t.path)*offset(b,f0,0.)[0]
    return offset(b,f0,t.path)[0]
def label(om):return 'ritz_%03d'%round(om*100)
def run(home,dest,om,trial=False):
    v=read(home/'results'/'mbc'/('mbc_%03d.csv'%round(om*100)))
    fields=['family','path','ratio','method']
    y=v[v.retained==12].set_index(fields)
    x=v[v.retained==8].set_index(fields)
    y['initial_change']=abs(y.rho256-x.rho256)
    opts=y.reset_index()
    b=assemble_rotor(8);f0=Dynamic(b,0);f=Dynamic(b,om)
    aout=[];test=[];peaks=[]
    items=opts[opts.initial_change>.0005].copy()
    assert len(items)==4
    if trial:items=items.iloc[:1]
    for t in items.itertuples():
        arm=arm_at(t,b,f0)
        last=t.rho256
        for n in ([16]if trial else [16,24,32,48,64]):
            Y,rank,err=build(f,arm,n)
            z=MBC(Y,om,t.ratio*c['mi_kg'],t.k_kNm*1000,t.d_kNsm*1000)
            g=z.harmonic(t.omega,[0,1,-1][int(t.mode)-1],3)
            u,v=z.period([128,256])
            delta=abs(v-last)
            aout.append([om,t.family,t.path,t.ratio,t.method,n,rank,g,t.control,abs(g/t.control-1),u,v,abs(u-v),delta])
            last=v
            if n>=48 and delta<=.0005:break
        print('Stability refinement',om,t.path,t.method,n,v,delta,flush=True)
    if trial:opts=opts.iloc[[0,24,-1]]
    w=np.linspace(5.,9.,81 if trial else 801)
    for j,t in enumerate(opts.itertuples()):
        arm=arm_at(t,b,f0)
        sp=(om,t.ratio*c['mi_kg'],t.k_kNm*1e3,t.d_kNsm*1e3)
        r=[0,1,-1][int(t.mode)-1]
        a=[]
        for n in [1,12]:
            Y,rank,error=build(f,arm,n)
            for damp in [1,2]:
                if damp==2:Y['C']=equal_damping(f,arm,n)
                M=MBC(Y,*sp)
                g=M.harmonic(t.omega,r,3)
                h=band(M,np.array([t.omega]),r,3)[0]
                a.append(g)
                assert abs(h/g-1)<1e-9
                if n!=1:continue
                arr=np.stack([band(M,w,r0)for r0 in [0,1,-1]],axis=1)
                p,w0=parabolic(w,arr)
                ix=p.argmax()
                check=M.harmonic(w0[ix],[0,1,-1][ix],3)
                peaks.append([om,t.family,t.path,t.ratio,t.method,damp,t.control,p[ix],w0[ix],ix+1,check,abs(check/p[ix]-1),100*(p[ix]/t.control-1)])
        test.append([om,t.family,t.path,t.ratio,t.method,t.mode,t.omega,t.control,*a,abs(a[0]/a[2]-1),abs(a[1]/a[3]-1),100*(a[3]/a[2]-1)])
    base=label(om)
    write(dest,base+'_poles','Omega,family,path,ratio,method,retained,enriched,gain,control,error,rho128,rho256,step_change,modal_change',aout)
    write(dest,base+'_band','Omega,family,path,ratio,method,damping,control,peak,omega,mode,direct,step_change,signed_pct',peaks)
    write(dest,base+'_points','Omega,family,path,ratio,method,mode,omega,control,mass1,equal1,mass12,equal12,base_change,alternative_change,damping_pct',test)
    print('Augmented checks',om,'fixed-point damping variation %',max(abs(y[-1]) for y in test),'maximum augmented gain error %',max(abs(z[-1])for z in peaks if z[5]==1),flush=True)
def main(home):
    home=Path(home)
    logs=home/'logs'/'ritz';out=home/'results'/'ritz'
    for f in [logs/'pilot',out]:f.mkdir(exist_ok=True,parents=True)
    for om in [None,.75,1.,1.27]:
        v=om or 1.27
        dest=out if om else logs/'pilot'
        src=[Path(__file__).resolve(),D/'multiblade.py',D/'refine.py',D/'routes.py',wfile(home,v)]
        code=wide.key(src)
        job=label(v) if om else 'pilot'
        f=logs/(job+'.json')
        if f.exists():
            a=json.loads(f.read_text(encoding='utf8'))
            if a['code']==code and all((dest/k).exists()and wide.digest(dest/k)==h for k,h in a['outputs'].items()):
                print('Verified enrichment',job,flush=True)
                continue
        start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
        t0=time.perf_counter()
        run(home,dest,v,not om)
        names=[label(v)+s+'.csv'for s in ['_band','_poles','_points']]
        note=dict(code=code,started=start,seconds=time.perf_counter()-t0,outputs={k:wide.digest(dest/k)for k in names})
        t=f.with_suffix('.pending');t.write_text(json.dumps(note,indent=2)+'\n',encoding='utf8')
        os.replace(t,f)
def wfile(home,om):return home/'results'/'mbc'/('mbc_%03d.csv'%round(om*100))
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE)

