from hashlib import sha256 as _sha256
def _identity(value):
    return _sha256(value.encode('utf-8')).hexdigest()
from pathlib import Path
import sys,hashlib,os,platform,time,json
from importlib.metadata import version
import numpy as np
from scipy.linalg import eigh,solve
from station import assemble,table,save,BASE,HERE
from construction import sr,mm,cfg,protocol

def closure(a,b,r,s,w):

    u,v=w/(1+w*a),w/(1+w*b)
    return -.5*(u+v)*(r+s)*(r-s),.5*(r*r+s*s)*u*v*(a-b)
def elementary():
    rng=np.random.default_rng(cfg['seed'])
    a,b,r,s,w=rng.normal(size=(5,300))+1j*rng.normal(size=(5,300))
    ca,cb=closure(a,b,r,s,w)
    err=max(abs(-r*r*w/(1+w*a)+s*s*w/(1+w*b)-ca-cb))
    assert err<1.e-10
    print('Signed complex closure on 300 synthetic points',err)
def pair_at(home,stage,ids):
    root=home/'equal_observations'/stage
    data=[]
    for h in ids:
        k=table(root/str(round(h*100)),'optimum')[2]
        data.append(np.array([float(k[g])*1.e3 for g in ['k_kNm','d_kNsm']]))
    return data
def direct(K,M,q,t,p,w,z,y,sol):

    k,d=sol
    diag=p.kc+k-(mm.rv*p.mi+2.*p.mc)*w**2+1j*d*w
    cross=-(p.kc+p.mc*w**2)*q
    A=np.empty((K.shape[0]+1,)*2,dtype=complex)
    A[:-1,:-1]=K-z*M+(p.kc-2.*p.mc*w**2)*np.outer(q,q)
    A[:-1,-1]=cross;A[-1,:-1]=cross;A[-1,-1]=diag
    rhs=np.r_[t,0.]
    x=solve(A,rhs,assume_a='sym')
    predicted=x@rhs
    rel=abs(predicted-y)/abs(predicted)
    residual=np.linalg.norm(A@x-rhs)/(np.linalg.norm(A,np.inf)*np.linalg.norm(x,np.inf)+np.linalg.norm(rhs,np.inf))
    assert rel<1.e-7 and residual<1.e-10
    return rel,residual
def evaluate(home,pilot):
    stage='pilot'if pilot else'primary'
    s,models,_=assemble(home,stage,'fe',1 if pilot else None)
    ids=[.30]if pilot else cfg['tip_projection_m']
    settings=pair_at(home,stage,ids)
    p=sr.params(home,5)
    M,S=s.a['M'],s.a['S'];t=s.t
    test_w=[5.33,6.84,7.61]
    W=np.array(test_w)if pilot else np.linspace(5.,9.,801)
    z=W**2-1j*s.b['alpha']*W
    rows=[];events=[];checks=[];bare=[]
    for speed in ([0.,1.27]if pilot else [0.,*protocol['speeds_rad_s']]):
        K=np.eye(len(t))+speed**2*S
        lam,U=eigh(M,K,driver='gvd')
        V=1./(1-z[:,None]*lam)
        vt=U.T@t
        tt=V@(vt*vt)
        for h,model,theta in zip(ids,models,settings):
            ag,al=[r['coord']for r in model.paths]
            ga,la=U.T@ag,U.T@al
            delta=ag-al


            r,s0,a,b=(V@(np.stack([vt*ga,vt*la,ga**2,la**2],axis=1))).T
            D=U.T@delta
            device=sr.device(p,W,np.array([[mm.rv*p.mi,*theta]]))
            yg=tt-r*r*device/(1+device*a)
            yl=tt-s0*s0*device/(1+device*b)
            cross,self0=closure(a,b,r,s0,device)
            err=abs(yg-yl-cross-self0)/np.maximum(abs(yg),abs(yl))
            assert max(err)<1.e-8
            parts=[]
            for label,u,update,scale in [('cross',t,r-s0,abs(t@ag)),('self',ag+al,a-b,ag@ag)]:
                A0=u@delta
                inertia=z*(V@(((u@M)@U)*D))
                rotation=-speed**2*(V@(((u@S)@U)*D))
                res=abs(update-A0-inertia-rotation)/scale
                assert max(res)<1.e-8,(label,max(res))
                parts.extend([update,inertia,rotation])
                bare.append(dict(tip=h,speed=speed,entry=label,static_nmN=A0*1.e9,scale_nmN=scale*1.e9,
                    first_at_rest=float((u@s.mode)*(s.mode@delta)/(s.mode@s.mode)/scale),
                    first_at_speed=float((u@U[:,-1])*D[-1]/scale),
                    first_inertia=float((u@M@delta)/scale),first_rotation=float(-(u@S@delta)/scale),
                    largest_normalized_defect=max(res),largest_closure=max(err)))
            data=dict(zip(['cross_diff','cross_inertia','cross_rotation','self_diff','self_inertia','self_rotation'],parts))
            data.update(guide=yg,straight=yl,cross_effect=cross,self_effect=self0,total=yg-yl)
            for j,w in enumerate(W):
                z0=dict(tip=h,speed=speed,omega=w,k_kNm=theta[0]/1000,d_kNsm=theta[1]/1000)
                for key,vals in data.items():
                    y=vals[j]*1.e9
                    z0[key+'_re_nmN']=y.real;z0[key+'_im_nmN']=y.imag
                rows.append(z0)


            i=int(np.argmax(abs(yg-yl)))
            events.append(dict(tip=h,speed=speed,omega=W[i],distance_nmN=1.e9*abs(yg[i]-yl[i]),
                peakguide_umN=1.e6*max(abs(yg)),peakstraight_umN=1.e6*max(abs(yl)),
                cross_effect_nmN=1.e9*abs(cross[i]),self_effect_nmN=1.e9*abs(self0[i]),
                cross_inertia_nmN=1.e9*abs(parts[1][i]),cross_rotation_nmN=1.e9*abs(parts[2][i]),
                self_inertia_nmN=1.e9*abs(parts[4][i]),self_rotation_nmN=1.e9*abs(parts[5][i]),
                signed_interference=float((cross[i]*self0[i].conjugate()).real/abs(cross[i]*self0[i]))))
            for j,w in enumerate(test_w):
                n=int(np.argmin(abs(w-W)));assert abs(w-W[n])<1.e-13
                for label,q,Y in [('guided',ag,yg),('straight',al,yl)]:
                    diff,resid=direct(K,M,q,t,p,w,z[n],Y[n],theta)
                    checks.append(dict(tip=h,speed=speed,omega=w,route=label,relative_error=diff,residual=resid))
        print('Isolated beam comparisons',speed,flush=True)
    print('Direct block checks',len(checks),'max relative discrepancy',max(z['relative_error']for z in checks))
    print('Frequency identity',max(z['largest_normalized_defect']for z in bare),
          'device closure',max(z['largest_closure']for z in bare))
    return [('response',rows),('transfer',events),('identities',bare),('direct',checks)]

def main(home,mode):
    elementary()
    if mode=='tests':return
    pilot=mode=='smoke';stage='pilot'if pilot else'primary'
    folder=home/'equal_dynamics'/stage
    log=home/'logs'/'equal_dynamics';log.mkdir(exist_ok=True,parents=True)
    files=[p for d in ['input','config','src','extension','guides','matching','equal','acquisition']for p in sorted((BASE/d).iterdir())
           if p.suffix in ['.json','.py','.csv'] and not p.name.startswith(('plot','verify'))]
    files+=[HERE/'station.py',HERE/'dynamics.py']
    inputs=[home/'results/rotors.csv']+[home/'equal_observations'/stage/str(round(h*100))/(name+'.csv')
         for h in ([.3]if pilot else cfg['tip_projection_m'])for name in ['geometry','optimum']]
    def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
    sig=dict(sources={v.relative_to(BASE).as_posix():sha(v)for v in files},inputs={q.relative_to(home).as_posix():sha(q)for q in inputs},
        mode=mode,platform=_identity(platform.platform()),python=_identity(sys.version),packages={q:_identity(version(q))for q in ['numpy','scipy','pandas']})
    key=hashlib.sha256(json.dumps(sig,sort_keys=True).encode('utf8')).hexdigest()
    record=log/(stage+'.json')
    def hashes():return {v.name:sha(v)for v in sorted(folder.glob('*.csv'))}
    if record.exists():
        info=json.loads(record.read_text('utf8'))
        if info['key']==key and hashes()==info['outputs']:print('Modal checks reused',flush=True);return
    start=time.monotonic()
    for label,data in evaluate(home,pilot):save(folder,label,data)
    result=dict(key=key,signature=sig,outputs=hashes(),elapsed_s=time.monotonic()-start)
    last=record.with_suffix('.partial');last.write_text(json.dumps(result,indent=2)+'\n','utf8');last.replace(record)
    print('Elapsed seconds',round(result['elapsed_s'],3))
if __name__=='__main__':
    run=Path(sys.argv[1]).resolve()
    mode=sys.argv[2]
    if sys.flags.optimize or run.is_relative_to(BASE):raise ValueError('Enable checks and use separate output directory')
    assert mode in ['tests','smoke','full']
    main(run,mode)
