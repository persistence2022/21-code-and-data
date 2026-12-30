from __future__ import annotations
from pathlib import Path
import json,sys,time
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from geometry import co, wide, sr, bc, beta, cfg, rv, cases, speeds, pair, routes, BASE
import limits,second_box as sb,enclose_beam as eb

class Anchor:

    def __init__(self,point,scale):
        self.point=point
        self.scale=scale
    def lower(self,X):
        lo,cent=self.point.lower(X)
        return lo/self.scale,cent/self.scale
    def value(self,p):
        return self.point.gain(np.asarray(p)[None,:])[0]/self.scale

def setup(geometry,p,N,order=None):
    return [{omega:bc.Energy(geometry.b,omega,order or cfg['anchor_order'],N,route['base'])
             for omega in speeds} for route in geometry.paths]

def peak(Str,p,pt,tol,extended=None):
    k,d=pt;lines=[];best=0.
    for om,y in Str.items():
        for j in range(3):
            s=limits.System(y,p,1,rv,k,d,j)
            lo,hi,w,evals,bins=limits.single_band(s,p,best,tol=tol)
            best=max(best,lo)
            lines.append(dict(omega=w,Omega=om,sector=j+1,lo=lo,hi=hi,evals=evals,
                    intervals=len(bins),depth=int(max(bins[:,2])),left=bins[0,0],right=bins[-1,1],
                    gap=float(np.max(abs(bins[1:,0]-bins[:-1,1]))) if len(bins)>1 else 0.0))
            if extended is not None:extended.append((om,j,lo,hi,w))
    top=max(t['hi']for t in lines)
    assert 1<=top/best<=1+tol+1e-10
    lines.sort(key=lambda h:-h['lo'])
    return best,top,lines

def propose(geometry,p,small,log):
    outputs=[]
    for m in [7,11]:
        funs=[];ys=[];gains=[]
        for i,path in enumerate(geometry.paths):
            Z=[co.Ports(geometry.b,path['base'],om,1)for om in speeds]
            for z in Z:z.model=m
            fun=sb.solver(Z,p,7,101 if small else cfg['proposal_samples'])
            funs.append(fun)
            win,trials=wide.search(fun,rv)
            for t in trials:log.append([m,i,*t])
            ys.append(tuple(win[1:3]));gains.append(win[3])
        def equal(r,x):
            return max(funs[k](r,x)/gains[k]for k in [0,1])
        win,trials=wide.search(equal,rv)
        for t in trials:log.append([m,2,*t])
        ys.append(tuple(win[1:3]))
        outputs.append(ys)
    return outputs

class Compare:
    def __init__(self,p,geom,small):
        self.p=p;self.geom=geom;self.small=small
        self.tol=2.5e-5 if small else cfg['full_band_rel_tol']
        self.cut_tol=.00038 if small else cfg['peak_objective_rel_tol']
        self.system=setup(geom,p,3 if small else cfg['harmonic_halfwidth'])
        self.scans={};self.status=[];self.points={};self.load={};self.fchecks=[];self.bands=[]
        self.estimates={};self.winners={};self.records=[];self.target=[];self.moves=[]
    def scan(self,i,pt):
        key=(i,*pt)
        if key not in self.scans:
            sid=len(self.scans)+1
            x,y,rows=peak(self.system[i],self.p,pt,self.tol)
            for entry in rows:self.bands.append(dict(run=sid,route=i,k_kNm=pt[0],d_kNsm=pt[1],**entry))
            self.scans[key]=(x,y,rows,sid)
        return self.scans[key]
    def anchor(self,i,w,om,j,pt,lo,hi):
        key=(i,w,om,j)
        if key in self.points:return self.points[key]
        y=self.system[i][om]
        if (i,w,om) not in self.load:
            self.load[(i,w,om)]=bc.complete(y,w)
        U,er,df=self.load[(i,w,om)]
        raw=limits.Point(y,self.p,U,w,j,1,rv,1.,1.)
        value=raw.gain(np.array([pt]))[0]
        assert lo-value<1.e-8 and value-hi<1.e-8,(lo,value,hi)
        self.fchecks.append([i,om,j+1,w,pt[0],pt[1],lo,hi,value,er,df])
        self.points[key]=raw
        return raw

    def bound(self,i,seed):



        routes0=(0,1) if i==2 else (i,)
        dl=np.ones(2);du=np.ones(2)
        if i==2:
            for u in routes0:dl[u],du[u]=self.estimates[u]
        upper=np.inf;bestpt=None
        cuts={};depth=0
        def visit(pt):
            nonlocal bestpt,upper
            pt=np.asarray(pt).clip([0.,80.],[2000.,210.])
            vv={u:self.scan(u,pt)for u in routes0}
            ub=max(vv[u][1]/dl[u]for u in routes0)
            lb=max(vv[u][0]/du[u]for u in routes0)
            if ub<upper:upper=ub;bestpt=pt.copy()



            for u in routes0:
                for line in vv[u][2]:
                    if line['lo']/du[u]<lb*.990:continue
                    w,om,j=line['omega'],line['Omega'],line['sector']-1
                    key=(u,w,om,j)
                    if key in cuts:continue
                    raw=self.anchor(u,w,om,j,pt,line['lo'],line['hi'])
                    cuts[key]=Anchor(raw,du[u])
            assert len(cuts)
            self.moves.append([i,pt[0],pt[1],lb,ub,len(cuts),upper])
        visit(seed)


        for step in range(6):
            keep=list(cuts.values())
            def feasible(a):
                return a[2]-np.array([z.value(a[:2]*[1000.,150.])for z in keep])/upper
            sol=minimize(lambda a:a[2],np.r_[bestpt/[1000.,150.],1.],method='SLSQP',
                constraints={'type':'ineq','fun':feasible},bounds=[(0.,2.),(80/150,210/150),(.25,1.1)],
                options={'maxiter':95,'ftol':1e-12})
            if not np.isfinite(sol.x).all():break
            pt=sol.x[:2]*[1000.,150.]
            if np.linalg.norm((pt-bestpt)/[1000,150])<2e-7:break
            prev=upper
            visit(pt)
            if step>0 and upper>=prev*(1-self.tol/4):break
        sep=max(du[u]/dl[u]-1 for u in routes0)
        for accuracy in [self.cut_tol,self.cut_tol*2,self.cut_tol*4,self.cut_tol*8]:
            for j in range(14):
                mark=upper/(1+accuracy+sep)
                check,pos,info=eb.cover(list(cuts.values()),mark)
                self.status.append([i,accuracy,sep,upper,mark,len(cuts),int(check),*info])
                if check:
                    lo=info[0]
                    assert 0<lo<=upper and abs(info[1]-260000)<1.e-6
                    if i==2:lo=max(1.,lo)
                    self.estimates[i]=(lo,upper)
                    self.winners[i]=tuple(bestpt)
                    self.target.append([i,*bestpt,lo,upper,len(cuts),info[1],info[2],info[3]])
                    print(self.geom.name,'domain',i,'design',np.round(bestpt,6),'bounds',lo,upper,
                          'cuts',len(cuts),'scans',len(self.scans),flush=True)
                    return
                n0=len(cuts);before=upper
                visit(pos)
                if len(cuts)==n0 and upper>=before*(1-self.tol/4):break
        raise ArithmeticError(('unresolved',i,self.status[-1]))
    def register(self,method,owner,receiver,pt):
        lo,hi,lines,sid=self.scan(receiver,pt)
        a,b=self.estimates[receiver]
        top=lines[0]
        self.records.append([method,owner,receiver,*pt,sid,lo,hi,a,b,max(0.,100*(lo/b-1)),
                  100*(hi/a-1),top['omega'],top['Omega'],top['sector']])

def test_points(p,geom):


    tests=[]
    freq=np.array([5.33,6.84,7.61]);k,d=470.,130.
    Z=np.array([[rv*p.mi,1e3*k,1e3*d]])
    for i,route in enumerate(geom.paths):
        om=speeds[-1];y=bc.Energy(geom.b,om,4,3,route['base'])
        nodal=routes.Multi(geom.b,om,3,[route['load']]).allpaths(freq,[Z])[:,0,0]
        for j,w in enumerate(freq):
            U,er,df=bc.complete(y,w);pt=limits.Point(y,p,U,w,j,1,rv,1.,1.)
            ref=pt.gain(np.array([[k,d]]))[0]
            ok,q=bc.interval(limits.System(y,p,1,rv,k,d,j),w,0.)
            err=abs(nodal[j,j]/ref-1)
            assert err<5e-5 and ok and abs(q[0]-ref)<=q[-1]+1e-9
            box=np.array([[k,d,30.,3.]])
            lower,center=pt.lower(box)
            corners=np.array([[k+ii,d+jj]for ii in (-30,30)for jj in (-3,3)])
            gap=pt.gain(corners).min()-lower[0]
            assert gap>=-1.e-9 and abs(center[0]-ref)<1e-8
            tests.append([i,w,om,j+1,nodal[j,j],ref,err,gap,er,df])
    return tests

def dump(out,name,rows,fields=None):
    if fields is None:a=pd.DataFrame(rows)
    else:a=pd.DataFrame(rows,columns=fields.split())
    a.to_csv(out/(name+'.csv'),index=False,float_format='%.17g',lineterminator='\n')
    return a

def run(home,out,key,small=False):
    t0=time.perf_counter()
    out=Path(out);out.mkdir(exist_ok=True,parents=True)
    geom=pair(key,cfg['pilot_divisions'] if small else cfg['primary_divisions'])
    p=sr.params(home,5);starts=[]
    if small:
        arr=test_points(p,geom)
        dump(out,'nodal',arr,'route omega Omega sector nodal curvature rel_error corner_margin residual symmetry')
    prop=propose(geom,p,small,starts)
    el=Compare(p,geom,small)
    for i,seed in enumerate(prop[1]):el.bound(i,seed)
    for m,series in [(7,prop[0]),(11,prop[1]),(0,el.winners)]:
        for i in range(3):
            for j in range(2):
                el.register(m,i,j,series[i])
    dump(out,'static',[r['record'] for r in geom.paths])
    dump(out,'paths',np.c_[geom.x,geom.x/routes.L,routes.chord(geom.x),geom.paths[0]['arm'],geom.paths[1]['arm']],
             'x_m span chord_m target_m matched_m')
    dump(out,'starts',starts,'method owner start k_kNm d_kNsm objective success calls')
    dump(out,'bands',el.bands)
    dump(out,'witnesses',el.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(out,'boxes',el.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(out,'moves',el.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(out,'optimum',el.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(out,'transfer',el.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    lo,hi=el.estimates[2]
    print(key,'common loss %',100*(lo-1),100*(hi-1),'elapsed',round(time.perf_counter()-t0,2),flush=True)
    return geom,el
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],sys.argv[4]=='pilot')

