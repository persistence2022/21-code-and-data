from pathlib import Path
import hashlib,os,sys,time,datetime,json
import numpy as np
import pandas as pd
import wide
import second_rotor as sr
from ports import Dynamic
from gravity_beam import Bare,parabolic
D=Path(__file__).resolve().parent
def solver(F,p,m,n=401):
    x=np.linspace(p.band_low,p.band_high,n)
    grid=[];z=[];rot=[]
    method={1:1,2:1,3:1,4:3,5:4,6:5,7:5}[m]
    for f in F:
        V=np.stack([x,x-2*f.om,x+2*f.om])
        b=f.freq(V,method).reshape(3,n,3,3)
        if m==3:b[...,1,1]+=f.F0[1,1]
        grid.append(b);z.append(V)
        rot.append(sr.rfac(p,x[:,None]+f.om*np.array([-1,1.])))
    A=np.concatenate(grid,axis=1);v=np.concatenate(z,axis=1);R=np.concatenate(rot)

    t,a,h=A[...,0,0],A[...,1,1],A[...,2,2]
    c,b,f=A[...,0,1],A[...,0,2],A[...,1,2]
    s=p.kc+p.mc*v**2
    tip=p.kc-2*p.mc*v**2
    def response(r,point,detail=False):
        k=p.k_scale*point[0]*1e3;d=p.d_scale*point[1]*1e3
        z=tip-s*s/(p.kc+k-(r*p.mi+2*p.mc)*v**2+1j*d*v)
        g=z/(1+z*a)
        q=t[0]-g[0]*c[0]**2
        if m in (1,6):
            vals=np.abs(q)[:,None]
        else:
            u=b-g*c*f
            Y=h-g*f*f
            X=R*u[0,:,None]/(1-R*(Y[0,:,None]+Y[1:].T))
            movement=np.hypot(abs(q[:,None]+u[0,:,None]*X),abs(u[1:].T*X))
            vals=np.c_[abs(q),movement]
        G=vals.reshape(len(F),n,-1)*1e6
        if detail:return x,G
        centre=G[:,1:-1,:];left=G[:,:-2,:];right=G[:,2:,:]
        j=(centre>left)&(centre>=right)
        t0,u0,v0=centre[j],left[j],right[j]
        return max(G.max(),(t0+.125*(u0-v0)**2/(2*t0-u0-v0)).max(initial=0))
    return response
def save(d,n,p):d.to_csv(p/(n+'.csv'),index=False,float_format='%.17g',lineterminator='\n')
def table(f):return pd.read_csv(f,dtype=str).astype(float)
def proposal(home,dest,pilot=False):
    p=sr.params(home,10)
    b=sr.beam(10,2 if pilot else 4)
    models=[Dynamic(b,x)for x in sr.angles]
    jobs=[];winners=[]
    u=np.loadtxt(wide.BASE/'input'/'candidates.csv',skiprows=1,delimiter=',')
    old=pd.concat([table(home/'results'/'second'/(sr.tag(8,6,w)+'.csv'))for w in sr.angles])
    old=old[old.stride==1]
    for path in (1,2):
        F=[y.make(path)for y in models]
        base=solver(F,p,7,161 if pilot else 1601)
        for m in range(1,8):
            est=solver(F,p,m,81 if pilot else 401)
            if pilot:
                for i in (1,4,7):
                    if i==m:
                        w,a=est(1.07,[500.,110.],True)
                        z=np.array([[p.mi*1.07,p.k_scale*500000,p.d_scale*110000]])
                        v=sr.free(F[-1],p,w,z,{1:1,4:3,7:5}[m])[:,0]
                        ref=v[:,:1] if m==1 else v
                        assert np.max(abs(a[-1]/ref-1))<1e-10
            for ratio in ([1.07]if pilot else wide.conf['ratios']):
                choice,trace=wide.search(est,ratio)
                st,k,d,pred,ok,n=choice
                jobs.extend([[path,ratio,m,*a]for a in trace])
                winners.append([path,ratio,m,k,d,k*p.k_scale,d*p.d_scale,pred,base(ratio,[k,d]),st])
        for ratio in ([1.07]if pilot else wide.conf['ratios']):
            vals=old[(old.path==path)&(old.ratio==ratio)].groupby('id').worst.max()
            j=vals.idxmin()
            ix=np.flatnonzero(u[:,0]==j)[0];a,b0=u[ix,1:]/1000
            winners.append([path,ratio,0,a,b0,a*p.k_scale,b0*p.d_scale,vals[j],base(ratio,[a,b0]),j])
    z=pd.DataFrame(jobs,columns='path ratio method start k_reference d_reference predicted success calls'.split())
    assert len(z)==(98 if pilot else 392) and z.success.min()==1
    save(z,'starts',dest)
    win=pd.DataFrame(winners,columns='path ratio method k_reference d_reference k_kNm d_kNsm predicted no_gravity start_or_id'.split())
    save(win,'candidates',dest)
    print('Wider box on rotor 2',len(win),'proposals',int(z.calls.sum()),'calls',flush=True)
def checkdesign(home,dest,div,N,om,label,pilot=False):
    p=sr.params(home,10)
    cand=table(dest/'candidates.csv')
    a=sr.beam(10,div)
    task=Bare(a,om,N)
    x=np.linspace(p.band_low,p.band_high,81 if pilot else 801)
    q=cand[['ratio','k_kNm','d_kNsm']].values*np.array([p.mi,1000,1000])
    resp=sr.solve(task,p,x,q)
    rows=[]
    for stride in [1,2]:
        Z,peak=parabolic(x[::stride],resp[::stride])
        for i,row in enumerate(cand.itertuples()):
            j=int(row.path)-1
            h=Z[i,j].argmax()
            rows.append([div,N,om,stride,row.path,row.ratio,row.method,*Z[i,j],h+1,peak[i,j,h],Z[i,j,h]])
    tab=pd.DataFrame(rows,columns='subdivision N Omega stride path ratio method collective lower upper mode omega worst'.split())
    assert np.all(tab.worst>0)
    save(tab,label,dest)
def name(div,om):return 'wide_%d_%03d'%(div,round(100*om))
def block(home,div,om):
    label='pilot' if div==2 else ('search' if div==0 else name(div,om))
    logs=home/'logs'/'second_box'
    dest=logs/'pilot' if div==2 else home/'results'/'second_box'
    for d in [logs,dest]:d.mkdir(parents=True,exist_ok=True)
    files=[Path(__file__).resolve(),D/'second_rotor.py',home/'results'/'rotors.csv']
    if div<4:
        files.extend([home/'results'/'second'/(sr.tag(8,6,x)+'.csv')for x in sr.angles])
    else:files.append(dest/'candidates.csv')
    key=hashlib.sha256((wide.key(files)+pd.__version__).encode()).hexdigest()
    done=logs/(label+'.json')
    if done.exists():
        v=json.loads(done.read_text(encoding='utf8'))
        if v['fingerprint']==key and all((dest/k).exists()and wide.digest(dest/k)==sha for k,sha in v['outputs'].items()):
            print('Verified second box',label,flush=True);return
    t0=time.perf_counter()
    start=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
    names=[]
    if div<4:
        proposal(home,dest,div==2)
        names.extend(['starts','candidates'])
    if div:
        checkdesign(home,dest,div,{2:3,4:4,8:6}[div],om,label,div==2)
        names.append(label)
    record=dict(fingerprint=key,started=start,seconds=time.perf_counter()-t0,outputs={n+'.csv':wide.digest(dest/(n+'.csv')) for n in names})
    tmp=done.with_suffix('.pending');tmp.write_text(json.dumps(record,indent=2)+'\n',encoding='utf8')
    os.replace(tmp,done)
    print('Saved second box',label,round(record['seconds'],2),flush=True)
def main(home,trial=False):
    from concurrent.futures import ProcessPoolExecutor
    home=Path(home)
    block(home,2,sr.angles[-1])
    if trial:return
    block(home,0,None)
    tasks=[(d,om)for d in [4,8]for om in sr.angles]
    n=max(1,min(3,int(os.getenv('BLADE_WORKERS','3'))))
    if n==1 or all((home/'logs'/'second_box'/(name(d,om)+'.json')).exists()for d,om in tasks):
        for d,om in tasks:block(home,d,om)
    else:
        with ProcessPoolExecutor(max_workers=n) as pool:
            jobs=[pool.submit(block,home,d,om)for d,om in tasks]
            for job in jobs:job.result()
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE,'--pilot' in sys.argv)

