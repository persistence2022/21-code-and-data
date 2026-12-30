from pathlib import Path
from decimal import localcontext
from fractions import Fraction as R
import numpy as np
import sys, time
from mechanics import protocol as c,basis,make,geo,beta,mm,co,wide,sr,bc,NS
from validate_guides import fd
import readout as rd
from minimax import dump

def shared_configuration(p):
    assert c['speeds_rad_s']==list(mm.speeds) and c['baseline_ratio']==mm.rv
    assert c['carrier_rad_s']==[p.band_low,p.band_high]==[5.,9.]
    assert c['spring_kN_m']==[0,wide.conf['upper_kN_m']]==[0,2000]
    assert c['damper_kNs_m']==wide.conf['d_kNs_m']==[80,210]
    assert c['primary'][1]==mm.cfg['harmonic_halfwidth']
    assert c['anchor_order']==mm.cfg['anchor_order']
    assert c['full_band_rel_tol']==mm.cfg['full_band_rel_tol']
    assert c['peak_relative_tolerance']==mm.cfg['peak_objective_rel_tol']
    assert p.MW==5 if 'MW' in p else p.name==5
    assert abs(p.beta-beta)<1.e-14

def params(p,pair,variant):
    par=[]
    for path in pair.paths:
        f=1. if variant!='length' else path['record']['path_m']/pair.s.L
        a=p.copy()
        a['kc']=p.kc/f;a['mc']=p.mc*f
        par.append(a)
    return par

class Assessment(mm.Compare):

    def __init__(self,p,geom,variant,small):
        super().__init__(p,geom,small)
        self.sets=params(p,geom,variant)
    def scan(self,i,pt):
        self.p=self.sets[i]
        return super().scan(i,pt)
    def anchor(self,i,w,om,j,pt,lo,hi):
        self.p=self.sets[i]
        return super().anchor(i,w,om,j,pt,lo,hi)

def readouts(pair):
    rs=[r['record']for r in pair.paths]
    h,l=sorted([R(str(v['Cta']))*10**9 for v in rs],reverse=True)
    with localcontext() as context:
        context.prec=55
        single,critical,touch=rd.boundary(h,l)
    assert abs(rd.first_overlap(float(h),float(l))-float(critical))<1.e-12
    result=[]
    for f in c['classification_error_pct']:
        v=R(str(f))/100
        high_lo,high_hi=rd.observe(h,v,v)
        low_lo,low_hi=rd.observe(l,v,v)
        assert (high_lo,high_hi)==rd.corners(h,v,v,R(0))
        assert (low_lo,low_hi)==rd.corners(l,v,v,R(0))
        result.append(dict(case=pair.name,variant=pair.variant,div=pair.div,
            larger_nmN=float(h),smaller_nmN=float(l),single_pct=100*float(single),
            equal_pct=100*float(critical),absolute_nmN=float(touch),tested_pct=f,
            upper_smaller=float(low_hi),lower_larger=float(high_lo),margin_nmN=float(high_lo-low_hi),
            separable=int(high_lo>low_hi)))
    return result

def seeds(pair,pars,small,outlog):



    if pars[0].kc==pars[1].kc and pars[0].mc==pars[1].mc:
        return mm.propose(pair,pars[0],small,outlog)
    outputs=[]
    for m in [7,11]:
        funs=[];ys=[];gains=[]
        for i,path in enumerate(pair.paths):
            Z=[co.Ports(pair.b,path['base'],om,1)for om in mm.speeds]
            for z in Z:z.model=m
            fun=mm.sb.solver(Z,pars[i],7,101 if small else mm.cfg['proposal_samples'])
            funs.append(fun)
            win,trials=wide.search(fun,mm.rv)
            outlog.extend([[m,i,*t]for t in trials])
            ys.append(tuple(win[1:3]));gains.append(win[3])
        def equal(r,x):return max(funs[i](r,x)/gains[i]for i in [0,1])
        win,trials=wide.search(equal,mm.rv)
        outlog.extend([[m,2,*t]for t in trials])
        ys.append(tuple(win[1:3]));outputs.append(ys)
    return outputs

def evaluate(out,p,pair,scenario,pilot):
    starts=[]
    opt=Assessment(p,pair,scenario,pilot)
    controls=[dict(role=i,kc_Nm=z.kc,mc_kg=z.mc,mi_kg=z.mi*mm.rv)for i,z in enumerate(opt.sets)]
    dump(out,'device',controls)
    proposed=seeds(pair,opt.sets,pilot,starts)
    assert len(starts)==42 and all(r[-2]for r in starts)
    for i,start in enumerate(proposed[1]):opt.bound(i,start)
    for m,items in [(7,proposed[0]),(11,proposed[1]),(0,opt.winners)]:
        for owner in range(3):
            for j in range(2):opt.register(m,owner,j,items[owner])
    dump(out,'starts',starts,'method owner start k_kNm d_kNsm objective success calls')
    dump(out,'bands',opt.bands)
    dump(out,'witnesses',opt.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(out,'boxes',opt.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(out,'moves',opt.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(out,'optimum',opt.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(out,'transfer',opt.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    return opt

def execute(home,out,name,scenario):
    begin=time.perf_counter()
    out.mkdir(exist_ok=True,parents=True)
    pilot=scenario=='pilot'
    assert scenario in ['pilot','primary','length']
    p=sr.params(home,5)
    shared_configuration(p)
    div,N=c['pilot' if pilot else 'primary']
    s=basis(5,div)
    pair=make(s,name,scenario)
    if pilot:
        dump(out,'nodal',mm.test_points(p,pair),'route omega Omega sector nodal curvature rel_error corner_margin residual symmetry')
    rng=np.random.default_rng(c['seed']+c['cases'].index(name))
    differences=[]
    for i,path in enumerate(pair.paths):
        differences.extend(fd(pair.x,path['arm'],rng,name,i,40))
    dump(out,'length_difference',differences)
    dump(out,'geometry',[z for path in pair.paths for z in path['points']])
    dump(out,'static',[path['record']for path in pair.paths])
    dump(out,'readout',readouts(pair))
    opt=evaluate(out,p,pair,scenario,pilot)
    low,high=opt.estimates[2]
    print(scenario,name,'common loss in percent',100*(low-1),100*(high-1),
          'elapsed',round(time.perf_counter()-begin,3),flush=True)
if __name__=='__main__':
    home=Path(sys.argv[1]);path=Path(sys.argv[2])
    execute(home,path,sys.argv[3],sys.argv[4])

