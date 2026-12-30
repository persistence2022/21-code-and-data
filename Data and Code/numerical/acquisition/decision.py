import sys,csv,time
from pathlib import Path
from measurement import mm,settings,cfg,assemble,NS,sr,np,actions
from solve_pair import shared_configuration,Assessment,seeds,dump

class Bound(Assessment):
    def __init__(self,p,pair,N,pilot):
        if N in [3,6]:
            super().__init__(p,pair,'primary',pilot)
        else:

            self.p=p;self.geom=pair;self.small=False;self.sets=[p.copy(),p.copy()]
            self.tol=settings['full_band_rel_tol']
            self.cut_tol=settings['peak_relative_tolerance']
            self.system=mm.setup(pair,p,N)
            self.scans={};self.status=[];self.points={};self.load={};self.fchecks=[];self.bands=[]
            self.estimates={};self.winners={};self.records=[];self.target=[];self.moves=[]

def execute(home,folder,stage,name,kind):
    t=time.monotonic()
    pair,info=assemble(name,stage,kind)
    p=sr.params(home,5);shared_configuration(p)
    early=stage=='pilot'
    out=folder
    dump(out,'contact',[info])
    dump(out,'static',[p0['record'] for p0 in pair.paths])
    dump(out,'geometry',[a for p0 in pair.paths for a in p0['points']])
    opt=Bound(p,pair,info['N'],early)
    controls=[dict(role=i,kc_Nm=z.kc,mc_kg=z.mc,mi_kg=z.mi*mm.rv)for i,z in enumerate(opt.sets)]
    dump(out,'device',controls)
    assert all(x['mi_kg']==controls[0]['mi_kg'] for x in controls)
    print('Contact',name,stage,kind,info['critical_pct'],'%',flush=True)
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
    print('Loss at first contact (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1),
          'elapsed',round(time.monotonic()-t,3))
if __name__=='__main__':
    execute(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])

