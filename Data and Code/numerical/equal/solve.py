from construction import (sys,_H,Path,NS,np,Pair,trace,table,save,basis,mm,sr,
                          protocol,cfg,actions,values,analytic,stations,rank)
import time
sys.path.insert(0,str(_H.parent/'acquisition'))
from decision import Bound,shared_configuration,seeds,dump
from validate_guides import fd

def device_geom(s,x,h,e,name,tag):
    straight=Pair(s,x).begin(h).straight
    paths=[trace(s,name,x,arm,tag,i)for i,arm in enumerate([e,straight])]
    return NS(s=s,x=x,name=name,variant=tag,div=s.div,b=s.b,paths=paths)
def sensor(s,geometry):


    direct=[s.U@r['coord']for r in geometry.paths]
    diff=np.r_[0.,0.,direct[0]-direct[1]]
    k=s.mesh;xx=[]
    for j,dx in enumerate(np.diff(k)):
        y,t,z,w=diff[2*j:2*j+4]
        b=3*(z-y)-(2*t+w)*dx
        a=2*(y-z)+(t+w)*dx
        for r in np.roots([3*a,2*b,t*dx]):
            if abs(r.imag)<1.e-10 and 0.<r.real<1.:xx.append(k[j]+dx*r.real)
    x=np.unique(np.r_[np.linspace(0.,s.L,101),k,xx,geometry.x])
    vals=values(k,x)[0]@np.column_stack(direct)
    diff=vals[:,0]-vals[:,1]
    index=int(np.argmax(abs(diff)))
    assert max(abs(diff))>1.e-14
    assert abs(diff[-1])<1.e-10*abs(vals[-1,0])
    return [dict(x_m=r,span_fraction=r/s.L,guided_mN=vals[j,0],straight_mN=vals[j,1],
                 change_mN=diff[j],largest_abs=int(j==index))for j,r in enumerate(x)]
def register(out,s,stage,r,number):


    h=float(r['tip']);x=np.r_[0.,float(r['x1']),float(r['x2']),s.L]
    name=str(round(h*100)).zfill(2)
    seed=np.array([float(r['e'+str(i)]) for i in range(4)])
    coarse=basis(5,cfg['mesh']['primary'][0])if stage=='refined'else s
    geom=Pair(coarse,x).begin(h)
    start,fourth,_=geom.initial(int(r['phase']))
    assert abs(fourth@(seed-start))<1.e-10
    model=Pair(s,x).begin(h)
    controls=[];data=[];proof=[]
    solution=None
    for tag in ['fe','integral','frozen']:
        b=Pair(s,x,True).begin(h)if tag=='integral'else model
        a=b.solve(start,fourth,seed)
        e=a.e if tag!='frozen'else seed
        g=device_geom(s,x,h,e,name,stage+'_'+tag)
        p,q=[v['record']for v in g.paths]
        arm=b.straight
        observed,J=b.raw(e)
        R=observed/b.target-1.
        key=['exact_aa','exact_ta']if tag=='integral'else ['Caa','Cta']
        comp=np.array([p[k]/q[k]-1. for k in ['beta',*key]])
        assert max(abs(comp-R[[0,2,1]]))<1.e-10

        if tag=='frozen':
            g.paths[1]=trace(s,name,x,geom.straight,'frozen',1)
            p,q=[v['record']for v in g.paths]
            comp=np.array([p[k]/q[k]-1. for k in ['beta',*key]])
        if tag!='frozen':
            assert max(abs(comp))<=cfg['max_error']
            assert max(abs(R))<=cfg['max_error']
            assert min(a.port,a.rank,b.rank0,b.port0)>cfg['min_rank_ratio']
            assert a.gap>cfg['min_difference']
        assert max(p['max_chord_fraction'],q['max_chord_fraction'])<=cfg['max_chord_fraction']
        assert min(e)>=0. and max(p['max_angle_deg'],q['max_angle_deg'])<=cfg['angle_deg']
        if tag=='fe':
            solution=g
            if stage!='refined':assert max(abs(e-seed))<1.e-9
        exact_err=max(abs(p[k]/q[k]-1.)for k in ['exact_aa','exact_ta'])
        gap=np.linalg.norm(g.paths[0]['coord']-g.paths[1]['coord'])/np.linalg.norm(g.paths[1]['coord'])
        controls.append(dict(calibration=tag,tip=h,x1=x[1],x2=x[2],phase=int(r['phase']),
            defect_modal=comp[0],defect_self=comp[1],defect_cross=comp[2],max_static_integral_mismatch=exact_err,
            energy_distance=gap,root_change_m=max(abs(seed-e)),straight_rank=b.rank0,
            straight_map=b.port0,guided_rank=rank(J/b.target[:,None]),local_rank=rank(b.P@b.projection(e)[1]),
            phase_rank=a.rank if tag!='frozen'else'',fraction=max(p['max_chord_fraction'],q['max_chord_fraction']),
            inclination_deg=p['max_angle_deg']))
        for v in g.paths:
            data.append(dict(calibration=tag,**v['record']))
            proof.extend([dict(calibration=tag,**a0)for a0 in v['points']])
    save(out,'calibration',controls);save(out,'geometry',proof);save(out,'static',data)
    save(out,'sensor',sensor(s,solution))
    deviations=[]
    rng=np.random.default_rng(cfg['seed']+number)
    for i,v in enumerate(solution.paths):
        deviations.extend(fd(x,v['arm'],rng,name,i,40))
    save(out,'differences',deviations)
    return solution

def execute(home,out,stage,number):
    t=time.monotonic()
    batch='pilot'if stage=='pilot'else'primary'
    r=table(home/'equal_observations'/('design_'+batch),'selected')[number]
    div,N=cfg['mesh'][stage]
    s=basis(5,div)
    pair=register(out,s,stage,r,number)
    name=pair.name
    p=sr.params(home,5);shared_configuration(p)
    early=stage=='pilot'
    print('Geometry',name,stage,'div',div,'N',N,flush=True)
    opt=Bound(p,pair,N,early)
    controls=[dict(role=i,kc_Nm=z.kc,mc_kg=z.mc,mi_kg=z.mi*mm.rv)for i,z in enumerate(opt.sets)]
    dump(out,'device',controls)
    assert all(x['mi_kg']==controls[0]['mi_kg'] for x in controls)
    if early:dump(out,'nodal',mm.test_points(p,pair),'route omega Omega sector nodal curvature rel_error corner_margin residual symmetry')
    starts=[]
    settings0=seeds(pair,opt.sets,early,starts)
    assert len(starts)==42 and all(r[-2]for r in starts)
    for i,x in enumerate(settings0[1]):opt.bound(i,x)
    for m,sets in [(7,settings0[0]),(11,settings0[1]),(0,opt.winners)]:
        for i in range(3):
            for j in range(2):opt.register(m,i,j,sets[i])
    dump(out,'starts',starts,'method owner start k_kNm d_kNsm objective success calls')
    dump(out,'bands',opt.bands)
    dump(out,'witnesses',opt.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(out,'boxes',opt.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(out,'moves',opt.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(out,'optimum',opt.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(out,'transfer',opt.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')
    print('Loss at three identical readings (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1),
          'elapsed',round(time.monotonic()-t,3))
if __name__=='__main__':
    execute(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
