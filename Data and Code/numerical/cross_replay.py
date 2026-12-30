from __future__ import annotations
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from scipy.optimize import brentq
from numpy.linalg import norm
from itertools import product
from pathlib import Path
from cross_grid import (need,read,write,stamp,PAIRS,GRIDS,FORMAL,LABELS,GUARD,create,
                        load_ref,parameters,SIGNS,transform,F,disp,Q,TARGET)
def cell(depth,key):
    s=np.array([1000.,145.]);h=np.array([1000.,65.])
    for n in reversed(range(depth)):
        part=(key//(4**n))%4
        h*=.5
        s+=np.array([1 if part%2 else -1,1 if part>=2 else -1])*h
    return s,h
def port(m,r):
    import limits,peak_budget as api
    from operator_check import iterative
    om=float(r['Omega']);w=float(r['omega']);i=int(r['route'])
    system=m.rot.system[i][om]
    K,err,sk,n=iterative(system,w,8)
    need(max(err,sk)<1.e-10,'Direct witness')
    return limits.Point(system,m.rot.sets[i],K,w,int(r['sector'])-1,1.,api.mm.rv,1.,1.)
def patch(op,scale,den,s,h):
    centre=s*scale;half=h*scale
    M=op.B+np.diag(centre[0]+1j*op.v*centre[1])
    lu=lu_factor(M)
    x=lu_solve(lu,op.h)
    z=(op.a+op.H@x)/den
    g=norm(z)
    a=half[0]*np.ones(len(x));b=1j*op.v*half[1]
    hmax=np.sqrt(a*a+abs(b)**2)
    size=norm(lu_solve(lu,np.diag(hmax)),ord='fro')
    if size>=.98:
        return np.zeros((3,3)),size,g
    v=lu_solve(lu,(op.H/den).conj().T@(z/g),trans=2)
    r=norm(v*hmax)*size*(norm(lu_solve(lu,a*x))+norm(lu_solve(lu,b*x)))/(1-size)
    samples=np.empty((3,3))
    for (j,t),(k,u)in product(enumerate((-1,0,1)),repeat=2):
        move=t*a+u*b
        y=lu_solve(lu,move*x)
        p2=lu_solve(lu,move*y)
        approx=op.a+op.H@(x-y+p2)
        samples[j,k]=np.vdot(z,approx).real/(g*den)-r
    change=np.array([[1,0,0],[-.5,2,-.5],[0,0,1.]])
    return change@samples@change.T,size,g
def union(records):
    live={(int(v['level']),int(v['key']))for v in records}
    need(len(live)==len(records),'Repeated leaf')
    d=max(i for i,k in live)
    for i in range(d,0,-1):
        for p in {j//4 for n,j in live if n==i}:
            kids={(i,p*4+k)for k in range(4)}
            need(kids<=live and (i-1,p)not in live,'Missing sibling or overlap')
            live-=kids;live.add((i-1,p))
    need(live=={(0,0)},'Whole design domain')
def replay(models,path,label,policy):
    pair=PAIRS[policy]
    data=read(path/'witnesses.csv')[-2:]
    ops=[port(models[g],r)for g,r in zip(pair,data,strict=True)]
    leaves=read(path/'leaves.csv');union(leaves)
    check=[]
    for t in leaves:
        d=int(t['level']);n=int(t['key']);s,h=cell(d,n)
        a,b=[patch(op,transform(SIGNS[i],int(r['ppm'])),float(models[g].ref[1]),s,h)
             for i,(op,g,r)in enumerate(zip(ops,pair,data,strict=True))]
        wt=float(t['weight'])
        c=wt*a[0]+(1-wt)*b[0]
        single=max(a[0].min(),b[0].min())
        lo=float(c.min())
        gap=abs(lo-float(t['minimum']))
        dt=max(abs(z[1]-float(t[k]))for k,z in [('P_ratio',a),('Q_ratio',b)])
        err=abs(max(a[2],b[2])-float(t['centre']))
        need(max(gap,err,dt,abs(single-float(t['single'])))<1.e-10 and lo>=TARGET,'Leaf support or operator mismatch')
        check.append(dict(case=label,policy=policy,level=d,key=n,weight=wt,larger_single=single,combined=lo,
                          support_difference=gap,centre_difference=err,contraction_difference=dt))
    return check,ops
def slices(models,path,label,ops):

    data=read(path/'witnesses.csv')[-2:]
    accepted=read(path/'trials.csv')[-1]
    k,d=parameters(accepted);ppm=int(accepted['ppm'])
    scans=[];zeros=[]
    need(int(data[0]['ppm'])>ppm,'Two sides required')
    for radius in [ppm,int(data[0]['ppm'])]:
        for i,(r,a,g)in enumerate(zip(data,ops,PAIRS['joint'],strict=True)):
            parent=models[g].ref[1];direction=transform(SIGNS[i],radius)
            def curve(x):
                v=np.atleast_1d(x)
                p=np.column_stack((k+v*.001,np.full(len(v),d)))*direction
                return 1.e6*(a.gain(p)/float(parent)-1.001)
            xs=np.arange(-120,121,dtype=float)/100.
            ys=curve(xs)
            need(np.all(np.isfinite(ys))and np.all(np.diff(ys)*(-1 if i==0 else 1)>0),'Sampled slice trend')
            def ff(t):return float(curve(t)[0])
            zero=brentq(ff,-2.,2.,xtol=1.e-11)
            need(abs(ff(zero))<1.e-7,'Slice root')
            meta=dict(case=label,grid=g,route=i,ppm=radius,k_print=k,d_print=d,omega=r['omega'],
                      Omega=r['Omega'],sector=r['sector'],reference=disp(parent),u=r['u'],v=r['v'])
            zeros.append(dict(**meta,crossing_Nm=zero,residual_ppm=ff(zero)))
            for x,y in zip(xs,ys,strict=True):
                scans.append(dict(**meta,offset_Nm=x,excess_ppm=y))
    return scans,zeros
def create_files(w,root,temp,label):

    models={g:create(w,temp/label,label,g)for g in GRIDS}
    for g,m in models.items():
        m.root=root/label/g
        load_ref(m)
    out=[];lines=[];roots=[]
    for key in PAIRS:
        path=root/label/key
        stats,ops=replay(models,path,label,key)
        out+=stats
        if key=='joint':
            lines,roots=slices(models,path,label,ops)
    p=root/label
    for name,rows in [('support',out),('section',lines),('zeros',roots)]:
        write(p/(name+'.csv'),rows)
    print(stamp(),label,'reconstructed',len(out),'leaves and',len(lines),'line samples',flush=True)

