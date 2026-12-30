import sys,time,os
from pathlib import Path
from pairs import CFG,ROOT,assemble,save,table,np,sr,mm,search,modules,beta,values
from solve import shared_configuration,Bound,seeds,dump
from solve_pair import params
sys.path.insert(0,str(ROOT/'verification'))
import dynamic_checks as dyn

def execute(home,where,stage,lookup,tight=False,prepared=None):
    t=time.monotonic()
    out=where/(stage+('_tight'if tight else ''))
    out.mkdir(parents=True,exist_ok=True)
    pair,row,checks=assemble(lookup,stage)if prepared is None else prepared
    N=CFG['mesh'][stage][1]
    early=stage=='pilot'
    save(out,'match',[row])
    if stage=='refined' and prepared is None:
        frozen=np.array([[float(k['e_m'])for k in table(where/'primary','geometry')if k['profile']==str(i)]for i in range(2)])
        alt,_,proof=assemble(lookup,stage,frozen)
        save(out,'unchanged_geometry',[a['record']for a in alt.paths])
        for z in proof:z['stage']='frozen'
        checks.extend(proof)
    save(out,'crosscheck',checks)
    p=sr.params(home,5);shared_configuration(p)
    opt=Bound(p,pair,N,early)
    opt.sets=params(p,pair,'length')
    if tight:
        opt.tol=8.e-8
        opt.cut_tol=1.e-6
    save(out,'static',[v['record']for v in pair.paths])
    save(out,'geometry',[r for v in pair.paths for r in v['points']])
    print('Matched anchors',stage,'N',N,'elements',len(pair.s.mesh)-1,flush=True)
    controls=[dict(role=i,kc_Nm=z.kc,mc_kg=z.mc,mi_kg=z.mi*mm.rv)for i,z in enumerate(opt.sets)]
    dump(out,'device',controls)
    assert all(abs(controls[0][k]/controls[1][k]-1.)<1.e-13 for k in ('kc_Nm','mc_kg','mi_kg'))

    mesh=np.unique(np.r_[pair.s.mesh,pair.x,np.linspace(0,pair.s.L,501)])
    disp=1.e9*values(pair.s.mesh,mesh)[0]@np.stack([pair.s.U@r['coord']for r in pair.paths],axis=1)
    save(out,'profiles',[dict(x_m=x,plus_nmN=a,minus_nmN=b,difference_nmN=a-b)for x,(a,b)in zip(mesh,disp)])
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
    print('Loss for matched static readings (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1),
          'elapsed',round(time.monotonic()-t,3))
    lo,up=[100.*(v-1.)for v in opt.estimates[2]]
    assert lo<=up
    return lo,up

def stability(where,stage):
    allrows=[]
    for om in mm.speeds:
        each,cost=dyn.process((where,stage,om,False))
        allrows+=each
    final=[r for r in allrows if r['last']]
    assert len(final)==54 and sum(r['controlling']for r in final)==18
    save(where/stage,'convergence',allrows)
    save(where/stage,'checks',final)
    failures=sum(1-q['within_diagnostics']for q in final)
    print('Periodic tests',stage,len(final),len(allrows),'exceptions',failures,'max radius',
          max(r['rho']for r in final),'gain error',max(r['rel_gain_change']for r in final if r['controlling']),flush=True)
    if stage!='pilot':assert not failures
def run(home,where,mode):
    assert home.is_dir() and not where.resolve().is_relative_to(ROOT)
    where.mkdir(parents=True,exist_ok=True)
    if mode=='tests':
        modules(where/'tests')
    elif mode in ['smoke','full']:
        pilot=mode=='smoke'
        lookup=search(where/('pilot'if pilot else'selection'),pilot)
        for stage in (['pilot']if pilot else['primary','refined']):
            lo,up=execute(home,where,stage,lookup)
            stability(where,stage)
            if stage!='pilot' and lo<=CFG['level_pct']<up:
                execute(home,where,stage,lookup,True)
                stability(where,stage+'_tight')
    else:raise ValueError(mode)
if __name__=='__main__':
    run(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])

