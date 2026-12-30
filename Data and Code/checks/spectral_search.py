from pathlib import Path
import sys
import math
import hashlib
import tempfile
import itertools
import numpy as np
from spectral_angles import masks, require, cubic_bounds, circle_max, REL_MARGIN
from spectral_stationary import read,write
from demand_bound import Band,transform
from demand_scan import systems,settings,channel_code,SPEEDS
from demand_refine import rebuild_basis
from demand_direct import solve_one

LABELS,KEEP=masks(8)
N=len(LABELS)
TOL=2.5e-7
OPTIONS=(576,8,9,10,256)
PHASE_MARGIN=1.e-11

class Packet(Band):

    def inverse(self,w,h):
        args=(w,h)
        if getattr(self,'lastargs',None)!=args:
            self.lastinv=super().inverse(w,h)
            self.lastargs=args
        return self.lastinv
    def solve(self,w,h):
        raw=self.local(w,h)
        if raw is None:
            return None
        M,F,G=self.inverse(w,h)
        X=[M@self.b]
        X.append(-F@X[0])
        for _ in range(2,self.degree+1):
            X.append(-F@X[-1]-G@X[-2])
        Z=(transform(self.degree)@(self.Ct@np.stack(X,axis=1)).T).reshape(-1,3,self.L)
        require(self.L in (13,17,21) and np.linalg.norm(Z[0]-raw[-1])<1.e-11*np.linalg.norm(raw[-1]),
                'Signed coefficient recovery')
        return Z[:,2,:],raw[4][2],raw[5][2]+raw[6][2],raw[2],raw[3]

def frequency(depth,k):
    half=math.ldexp(.125,-int(depth))
    return 5.+(2*k+1)*half,half

def envelope_packet(Z,eta,err,prior,depth,keep=KEEP):


    count=256 if depth<9 else (512 if depth<13 else 1024)
    lo=cubic_bounds(Z[0]*keep,count)[0]
    lower=np.maximum(0.,lo-eta)*(1.-PHASE_MARGIN)
    floor=np.maximum(prior,lower)
    cap=abs(Z)@keep.astype(float).T
    cap*=(1.+REL_MARGIN)
    need=(cap+err > floor[None,:]*(1.+TOL)) & (keep.sum(axis=1)[None,:]>2)
    rows,cols=np.nonzero(need)


    for start in range(0,len(rows),512):
        sl=slice(start,start+512)
        r,c=rows[sl],cols[sl]
        high=cubic_bounds(Z[r]*keep[c],count)[1]
        cap[r,c]=np.minimum(high,cap[r,c])
    upper=(cap.max(axis=0)+err)*(1.+PHASE_MARGIN)
    require(np.all(upper>=lower*(1.-2.e-12)) and np.all(np.isfinite(upper)),'Carrier enclosure')
    return lower,np.maximum(upper,lower),count,len(rows)

def band(kernel,span=(0,16),keep=KEEP):
    require(keep.shape[1]==kernel.L and keep.dtype==bool,'Harmonic selection')
    queue=[(0,k)for k in range(*span)]
    records=[]
    best=np.zeros(len(keep))
    while queue:
        ready=[]
        pending=[]
        for depth,k in queue:
            require(depth<=22,('No convergence',depth,k))
            w,h=frequency(depth,k)
            ans=kernel.solve(w,h)
            if ans is None:

                records.append((depth,k,0,1,0,0,0.,0.,0.,0.,np.zeros(len(keep)),np.zeros(len(keep))))
                pending.extend(((depth+1,2*k),(depth+1,2*k+1)))
                continue
            Z,eta,err,gamma,d=ans
            low,hi,angles,calls=envelope_packet(Z,eta,err,best,depth,keep)
            best=np.maximum(best,low)
            ready.append((depth,k,angles,calls,gamma,d,eta,err,low,hi))
        for depth,k,angles,calls,gamma,d,eta,err,low,hi in ready:
            split=bool(np.any(hi>best*(1.+TOL)))
            if split:
                pending.extend(((depth+1,2*k),(depth+1,2*k+1)))
            records.append((depth,k,1,int(split),angles,calls,gamma,d,eta,err,low,hi))
        queue=pending
    records.sort(key=lambda z:z[:2])
    fields=['depth','index','valid','split','phase_count','interpolations','gamma','schur',
            'center_error','upper_error','lower','upper']
    result={s:np.asarray(v)for s,v in zip(fields,zip(*records),strict=True)}
    return result

def reduce_tree(d,span=(0,16),number=N):

    depth,ix=d['depth'],d['index']
    need_keys={'depth','index','valid','split','phase_count','interpolations','gamma','schur',
               'center_error','upper_error','lower','upper'}
    require(set(d.keys())==need_keys and depth.ndim==1 and len(depth)>0,'Tree schema')
    for field in need_keys-{'lower','upper'}:
        arr=d[field]
        require(arr.shape==depth.shape and np.all(np.isfinite(arr)),'Tree record')
        if field in ('depth','index','valid','split','phase_count','interpolations'):
            require(np.issubdtype(arr.dtype,np.integer) and np.all(arr>=0),'Tree integer fields')
    valid=d['valid']==1
    split=d['split']==1
    leaves=~split
    count=len(ix)
    lower,upper=d['lower'],d['upper']
    require(lower.shape==upper.shape==(count,number) and np.isfinite(lower).all()
            and np.isfinite(upper).all() and (lower>=0.).all() and np.all(lower<=upper),
            'Stored amplitude limits')
    require(np.all((d['valid']==0)|valid)and np.all((d['split']==0)|split)
            and np.all(valid|split)and np.all(lower[~valid]==0.)and np.all(upper[~valid]==0.),
            'Invalid parent state')
    require(np.all((0<=d['gamma'][valid])&(d['gamma'][valid]<.95)) and
            np.all(d['schur'][valid]>0.) and np.all(d['center_error'][valid]>=0.)
            and np.all(d['upper_error'][valid]>=0.),'Invalid inverse conditions')
    keys=list(zip(depth.tolist(),ix.tolist()))
    start,stop=span
    require(0<=start<stop<=16,'Invalid frequency sector')
    expected={(0,k)for k in range(start,stop)}
    for b,(m,k) in zip(split,keys,strict=True):
        require(0<=m<=22 and 0<=k<16*(2**m),'Dyadic index')
        if b:
            expected.update({(m+1,2*k),(m+1,2*k+1)})
    require(len(set(keys))==len(keys) and expected==set(keys),'Incomplete or duplicated tree')
    w,h=np.array([frequency(m,k)for m,k in keys]).T
    edges=sorted((a-b,a+b)for a,b in zip(w[leaves],h[leaves]))
    require(edges[0][0]==5.+.25*start and edges[-1][1]==5.+.25*stop and
            all(x[1]==y[0]for x,y in zip(edges,edges[1:])),'Frequency partition')
    winner=np.argmax(lower,axis=0)
    lo=lower.max(axis=0)
    hi=upper[leaves].max(axis=0)
    require(np.all(lo>0.) and np.all(hi>=lo)and np.max(hi/lo-1.)<=TOL+1.e-13,'Peak gap')
    belongs=leaves[:,None]&(upper>=lo[None,:])
    first=np.where(belongs,(w-h)[:,None],np.inf).min(axis=0)
    last=np.where(belongs,(w+h)[:,None],-np.inf).max(axis=0)
    require(np.all(first<last),'Empty peak sets')
    return lo,hi,w[winner],first,last,belongs.sum(axis=0)

def evaluate_channel(y,p,pt,j,identity,root,span=(0,16),labels=LABELS,keep=KEEP):
    require(len(labels)==len(keep),'Mask count')
    rowmodel=Packet(y,p,*pt,j,degree=OPTIONS[2],phases=256)
    d=band(rowmodel,span,keep)
    lo,hi,w,a,b,num=reduce_tree(d,span,len(labels))
    np.savez_compressed(root/(identity+'.npz'),**d)


    selected={}
    rows=[]
    for k,(method,n1,n2) in enumerate(labels):
        omega=float(w[k])
        if omega not in selected:
            complete,defect,it,balance=solve_one(y,p,*pt,j,omega)
            selected[omega]=complete[2],defect,it,balance
        stroke,defect,it,balance=selected[omega]
        value,angle,residual,nstat=circle_max(stroke*keep[k])
        outside=max(0.,lo[k]-value,value-hi[k])/value
        require(outside<3.e-11 and residual<1.e-10,('Full-space witness',identity,k,outside))
        rows.append(dict(id=identity,mask=k,method=method,n1=n1,n2=n2,low=lo[k],
                  high=hi[k],omega=omega,first=a[k],last=b[k],cells=num[k],
                  full_witness=value,theta=angle,relative_outside=outside,
                  stationarity=residual,phase_candidates=nstat,defect=defect,
                  iterations=it,equilibrium=balance))
    stat=dict(id=identity,total=len(d['index']),split=int(d['split'].sum()),
          leaves=len(d['index'])-int(d['split'].sum()),invalid=int(sum(d['valid']==0)),
          max_level=max(d['depth']),angles=max(d['phase_count']),solves=len(selected),
          max_width_ppm=max(hi/lo-1.)*1.e6,max_outside=max(z['relative_outside']for z in rows),
          phase_calls=d['interpolations'].sum())
    return rows,stat

def setup(data,n,t,h,root):
    trial,z,rv=systems(data,root,n,t,(h,))
    return z,{(i,om):rebuild_basis(z.system[i][om]) for i in (0,1)for om in SPEEDS}

def run_block(data,t,folder,subset=None):

    n,h=OPTIONS[:2]
    folder=Path(folder)
    (folder/'trees').mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        z,models=setup(data,n,t,h,Path(tmp))
    from spectral_split import SPANS,sweep
    collected=[];foot=[]
    pieces={g:([],[]) for g in SPANS}
    detail=[]
    for label,commands,_,_ in settings(data,n,h,t):
        if label not in ('joint','retain'):
            continue
        pt=tuple(float(commands[0][k])for k in ('k_kNm','d_kNsm'))
        for io,om in enumerate(SPEEDS):
            for j in range(3):
                for i in (0,1):
                    name=channel_code(n,h,t,label,i,io,j)
                    if subset is not None and name not in subset:
                        continue
                    gain,summary=evaluate_channel(models[i,om],z.sets[i],pt,j,name,folder/'trees')
                    collected.extend(gain);foot.append(summary)
                    if io==1 and j==2:
                        for g,span in SPANS.items():
                            grp=folder/g/'trees'
                            grp.mkdir(exist_ok=True,parents=True)
                            curves,audit=evaluate_channel(models[i,om],z.sets[i],pt,j,name,grp,span)
                            pieces[g][0].extend(curves)
                            pieces[g][1].append(audit)
                        if t==500 and label=='joint':
                            detail.extend(sweep(models[i,om],z.sets[i],pt,j,name))
                    print('Channel',name,summary['leaves'],summary['solves'],
                          round(summary['max_width_ppm'],7),'ppm',flush=True)
    require(len(foot)==(len(subset)if subset is not None else 36),'Missing channels')
    write(folder/'peaks.csv',collected)
    write(folder/'checks.csv',foot)
    for g,(peaks,checks) in pieces.items():
        if peaks:
            write(folder/g/'peaks.csv',peaks)
            write(folder/g/'checks.csv',checks)
    if detail:
        write(folder/'trace.csv',detail)
    return folder
