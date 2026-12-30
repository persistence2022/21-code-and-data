from pathlib import Path
import sys,time
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'equal'))
from construction import basis,Pair,trace,table,save,np,cfg,sr,mm,NS,analytic
from solve import device_geom,shared_configuration,Bound,seeds,dump
from solve_pair import params

def reconstruct(home,src,number):
    h=cfg['tip_projection_m'][number]
    index=str(round(h*100))
    folder=home/'equal_observations'/src/index
    rows=[v for v in table(folder,'geometry') if v['calibration']=='integral' and int(v['profile'])==0]
    x=np.array([float(v['x_m'])for v in rows])
    e=np.array([float(v['e_m'])for v in rows])
    div,N=cfg['mesh'][src]
    s=basis(5,div)
    pair=device_geom(s,x,h,e,index,'integral')
    a,b=[z['record']for z in pair.paths]
    for k in ['beta','exact_aa','exact_ta']:
        assert abs(a[k]/b[k]-1.)<cfg['max_error']
    return pair,N
def execute(home,out,stage,number):
    t=time.monotonic()
    early=stage=='pilot'
    pair,N=reconstruct(home,'pilot'if early else'refined',number)
    name=pair.name
    p=sr.params(home,5);shared_configuration(p)
    opt=Bound(p,pair,N,early)
    opt.sets=params(p,pair,stage)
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
    print('Loss for analytic static match (%)',100*(opt.estimates[2][0]-1),100*(opt.estimates[2][1]-1),
          'elapsed',round(time.monotonic()-t,3))
if __name__=='__main__':
    execute(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3],int(sys.argv[4]))
