from extension import *
from construction import cfg
RULE=dict(anchor_order=10,band=8.e-8,design=1.e-6,line_pct=.1)
def factor_sets(p,pair,variant):
    pars=params(p,pair,'primary')
    for q,r in zip(pars,pair.paths):
        ratio=r['record']['path_m']/pair.s.L
        if variant in ['stiffness','length','pilot']:q['kc']=p.kc/ratio
        if variant in ['mass','length','pilot']:q['mc']=p.mc*ratio
        if variant=='area':q['mc']=p.mc*ratio**2
    return pars
def fine(home,out,stage,number):
    pair,N=reconstruct(home,'refined',number)
    p=sr.params(home,5);shared_configuration(p)
    orig=home/('exact_control'if stage in ['length','integral']else'length_effect')/stage/pair.name
    prior=table(orig,'optimum')
    opt=Bound(p,pair,N,False)
    opt.sets=factor_sets(p,pair,stage)
    for l,r in zip(table(orig,'device'),opt.sets):
        assert abs(float(l['kc_Nm'])/r.kc-1.)<1.e-14 and abs(float(l['mc_kg'])/r.mc-1.)<1.e-14
    opt.system=mm.setup(pair,p,N,order=RULE['anchor_order'])
    opt.tol=RULE['band'];opt.cut_tol=RULE['design']
    for i,z in enumerate(prior):opt.bound(i,[float(z['k_kNm']),float(z['d_kNsm'])])
    for i in range(3):
        x,y=opt.estimates[i]
        assert max(x,float(prior[i]['lower']))<=min(y,float(prior[i]['upper']))
        for j in [0,1]:opt.register(0,i,j,opt.winners[i])
    dump(out,'bands',opt.bands)
    dump(out,'witnesses',opt.fchecks,'route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    dump(out,'boxes',opt.status,'owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    dump(out,'moves',opt.moves,'owner k_kNm d_kNsm lower upper cuts best')
    dump(out,'optimum',opt.target,'owner k_kNm d_kNsm lower upper anchors area leaves depth')
    dump(out,'transfer',opt.records,'method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector')

    print('Tightened',stage,pair.name,'bounds (%)',*[100*(v-1.) for v in opt.estimates[2]],flush=True)
def execute(home,out,stage,number):
    t=time.monotonic()
    early=stage=='pilot'
    pair,N=reconstruct(home,'pilot'if early else'refined',number)
    name=pair.name
    p=sr.params(home,5);shared_configuration(p)
    opt=Bound(p,pair,N,early)
    opt.sets=factor_sets(p,pair,stage)
    save(out,'static',[v['record']for v in pair.paths])
    save(out,'geometry',[r for v in pair.paths for r in v['points']])
    print('Pair',name,stage,'N',N,'elements',len(pair.s.mesh)-1,flush=True)
    controls=[dict(role=i,kc_Nm=z.kc,mc_kg=z.mc,mi_kg=z.mi*mm.rv)for i,z in enumerate(opt.sets)]
    dump(out,'device',controls)
    assert all(x['mi_kg']==controls[0]['mi_kg'] for x in controls)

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
    print('Loss under factor control (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1),
          'elapsed',round(time.monotonic()-t,3))

if __name__=='__main__':
    stage=sys.argv[3]
    if stage.startswith('tight_'):fine(Path(sys.argv[1]),Path(sys.argv[2]),stage[6:],int(sys.argv[4]))
    else:execute(Path(sys.argv[1]),Path(sys.argv[2]),stage,int(sys.argv[4]))

