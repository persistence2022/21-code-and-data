from model import *
from operator_check import iterative
from concurrent.futures import ProcessPoolExecutor
from copy import copy
from itertools import product
import multiblade as mb

class Design(Bound):
    def __init__(self,p,geom,h,order):
        self.count=[]
        super().__init__(p,geom,h,False)
        self.sets=params(p,geom,'length')
        if order!=4:self.system=mm.setup(geom,p,h,order)
    def anchor(self,i,w,om,j,pt,lo,hi):
        if (i,w,om)not in self.load:
            U,e,d,n=iterative(self.system[i][om],w,r=8)
            self.count.append(dict(route=i,Omega=om,omega=w,iterations=n,residual=e,symmetry=d))
            self.load[i,w,om]=(U,e,d)
        return super().anchor(i,w,om,j,pt,lo,hi)

def toggle(pair,g,t):

    for path in pair.paths:
        B=path['base']
        if not g:B['G']=np.zeros_like(B['G'])
        if not t:B['Q'][:,2]=0.
    pair.name='G%dT%d'%(g,t)
    return pair

def design_input(home,div):
    folder=home/'anchor_results'/'locked'/('refined'if div==12 else 'primary')
    def get(code):
        out={}
        for r in records(folder/'transfer.csv'):
            if int(r['method'])!=code:continue
            i=int(r['owner'])
            pt=tuple(float(r[k])for k in ('k_kNm','d_kNsm'))
            if i in out:assert out[i]==pt
            out[i]=pt
        assert set(out)=={0,1,2}
        return out
    return get(11),get(0),records(folder/'optimum.csv')

def dump_analysis(z,output):
    output.mkdir(parents=True,exist_ok=True)
    dump(output,'bands',z.bands)
    dump(output,'witnesses',z.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(output,'boxes',z.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(output,'moves',z.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(output,'optimum',z.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(output,'transfer',z.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    save(output,'iterations',z.count)
    save(output,'device',[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*mm.rv)for i,p in enumerate(z.sets)])

def individual_peaks(z,settings,label):


    out=[]
    for i in [0,1]:
        k,d=settings
        tmp=[]
        for om,y in z.system[i].items():
            for j in range(3):
                ss=limits.System(y,z.sets[i],1.,mm.rv,k,d,j)
                lo,hi,w,n,bins=limits.single_band(ss,z.sets[i],threshold=0.,tol=z.tol)
                a=z.anchor(i,w,om,j,(k,d),lo,hi)
                direct=a.gain(np.array([[k,d]]))[0]
                assert lo-1.e-8<=direct<=hi+1.e-8
                tmp.append(dict(setting=label,route=i,Omega=om,sector=j+1,k_kNm=k,d_kNsm=d,
                      lower=lo,upper=hi,omega=w,exact_at_witness=direct,work=n,intervals=len(bins),
                      min_frequency=bins[0,0],max_frequency=bins[-1,1],max_depth=int(max(bins[:,2]))))
        assert len(tmp)==9
        best=max(t['lower']for t in tmp)
        for t in tmp:
            margin=t['lower']-max(v['upper']for v in tmp if v!=t)
            t.update(possible=int(t['upper']>=best),unique=int(margin>0.),margin_um_N=margin)
        assert sum(t['possible']for t in tmp)>=1 and sum(t['unique']for t in tmp)<=1
        out+=tmp
    return out

def periodic(z,output,grav,tower,alternative_modes=None):

    from collections import defaultdict
    cache={};out=[]
    for r in records(output/'transfer.csv'):
        i=int(r['receiver']);j=int(r['sector'])-1
        k,d,w,om0=[float(r[key])for key in ('k_kNm','d_kNsm','omega','Omega')]
        U,e,dd,count=iterative(z.system[i][om0],w,r=8)
        target=ports_at(z.system[i][om0],w,j,z.sets[i],U,k,d).gain
        assert float(r['gain_low'])-1.e-8<=target<=float(r['gain_high'])+1.e-8
        dev=records(output/'device.csv')[i]
        for om in mm.speeds:
            previous=None
            for keep in dyn.PROTOCOL['modes']:
                if (i,om,keep) not in cache:
                    F=dyn.modes(z.geom.s.div,om) if alternative_modes is None else alternative_modes(i,om)
                    Y,rank,err=mb.build(F,z.geom.paths[i]['load'],keep)
                    if not grav:Y['G']=np.zeros_like(Y['G'])
                    if not tower:Y['H']=np.zeros_like(Y['H'])
                    cache[i,om,keep]=(Y,rank,err)
                Y,rank,err=cache[i,om,keep]
                model=dyn.system(Y,om,dev,k,d)
                nn=dyn.PROTOCOL['steps']
                rho=list(model.period(nn[:2]))
                for steps in nn[2:]:
                    if abs(rho[-1]-rho[-2])<=dyn.PROTOCOL['step_limit']:break
                    rho.append(model.period([steps])[0])
                rel=None;u=None
                if om==om0:
                    u=model.harmonic(w,[0,1,-1][j],3);rel=abs(u/target-1.)
                dr=abs(rho[-1]-rho[-2]);diff=None if previous is None else abs(previous-rho[-1])
                ok=(diff is not None and diff<=dyn.PROTOCOL['mode_limit'] and
                    (rel is None or rel<=dyn.PROTOCOL['relative_gain_limit']) and dr<=dyn.PROTOCOL['step_limit']
                    and rho[-1]+diff+dr<1.)
                out.append(dict(method=r['method'],owner=r['owner'],receiver=i,k_kNm=k,d_kNsm=d,Omega=om,
                        frequency_checked=int(om==om0),omega=w if om==om0 else None,sector=j+1 if om==om0 else None,
                        retained=keep,additional=rank,static_error=err,rho=rho[-1],steps=nn[len(rho)-1],
                        mode_change=diff,step_change=dr,point_um_N=target if om==om0 else None,
                        mbc_um_N=u,relative_difference=rel,accepted=int(ok)))
                if ok:break
                previous=rho[-1]
            if not ok:
                save(output,'periodic_incomplete',out)
                raise ArithmeticError(('periodic',out[-1]))
    save(output,'periodic',out)
    assert sum(r['accepted']for r in out)==3*len(z.records)
    return max(r['rho']for r in out if r['accepted']),max(r['relative_difference']for r in out if r['accepted']and r['frequency_checked'])

def run_cell(args):
    home,dest,div,h,g,t,order=args
    start=tic()
    geom=toggle(locked(home,div),g,t);name=geom.name
    output=dest/name
    p=sr.params(home,5);shared_configuration(p)
    seeds,frozen,ref=design_input(home,div)
    z=Design(p,geom,h,order)
    save(output,'starts',[dict(owner=i,k_kNm=k,d_kNsm=d)for i,(k,d)in seeds.items()])
    for owner in range(3):z.bound(owner,seeds[owner])
    for i in range(3):
        if g and t:
            lo,hi=z.estimates[i]
            assert max(lo,float(ref[i]['lower']))<=min(hi,float(ref[i]['upper']))+1e-10
        for u in (0,1):z.register(0,i,u,z.winners[i])
    for u in (0,1):z.register(1,2,u,frozen[2])
    dump_analysis(z,output)
    peaks=individual_peaks(z,z.winners[2],'retuned')
    if z.winners[2]!=frozen[2]:
        peaks+=individual_peaks(z,frozen[2],'fixed')
    else:
        peaks+=[dict(r,setting='fixed')for r in peaks]
    save(output,'peaks',peaks)

    save(output,'all_iterations',z.count)
    rho,err=periodic(z,output,g,t)
    lo,hi=z.estimates[2]
    fixed=[r for r in records(output/'transfer.csv')if int(r['method'])==1]
    flo,fhi=[max(float(r[k])for r in fixed)for k in ('loss_low_pct','loss_high_pct')]
    assert flo<=fhi and fhi+1e-8>=100*(lo-1.)
    out=dict(case=name,gravity=g,tower=t,div=div,H=h,projection=order,k_kNm=z.winners[2][0],
        d_kNsm=z.winners[2][1],lower_pct=100.*(lo-1.),upper_pct=100.*(hi-1.),
        fixed_k_kNm=frozen[2][0],fixed_d_kNsm=frozen[2][1],fixed_lower_pct=flo,fixed_upper_pct=fhi,
        p_low=z.estimates[0][0],p_high=z.estimates[0][1],q_low=z.estimates[1][0],q_high=z.estimates[1][1],
        rho_max=rho,point_error=err,scans=len(z.scans),operator_calls=len(z.count))
    save(output,'decision',[out])
    print('Completed',name,'loss',out['lower_pct'],out['upper_pct'],'seconds',round(tic()-start,2),flush=True)
    return out

def summarize(dest,rows):
    save(dest,'cells',rows)
    lookup={(r['gravity'],r['tower']):r for r in rows}
    output=[]
    for setting,pref in (('retuned',''),('fixed','fixed_')):
        for effect,terms in [('gravity_given_no_tower',[(1,0,1),(0,0,-1)]),
                  ('gravity_given_tower',[(1,1,1),(0,1,-1)]),
                  ('tower_given_no_gravity',[(0,1,1),(0,0,-1)]),
                  ('tower_given_gravity',[(1,1,1),(1,0,-1)]),
                  ('interaction',[(1,1,1),(0,0,1),(1,0,-1),(0,1,-1)])]:
            y=[]
            for g,t,s in terms:
                a,b=[lookup[g,t][pref+v+'_pct']for v in ['lower','upper']]
                y.append((a,b)if s==1 else(-b,-a))
            lo,hi=np.sum(y,axis=0)
            output.append(dict(setting=setting,effect=effect,lower_pp=lo,upper_pp=hi,strict_sign=int(lo>0)-int(hi<0)))
    save(dest,'effects',output)

def run(home,dest,small,workers):
    div,h=(8,6)if small else (12,8)
    cells=[(0,0)] if small else list(product((0,1),repeat=2))
    tasks=[(home,dest,div,h,g,t,4)for g,t in cells]
    if workers==1 or small:rows=list(map(run_cell,tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(4,workers))as pool:rows=list(pool.map(run_cell,tasks))
    if not small:summarize(dest,rows)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv,int(sys.argv[3]))

