import sys,csv,time
from pathlib import Path
import numpy as np
from mechanics import basis,make,mm,sr,protocol as cfg,bc
from solve_pair import readouts

def read(f):
    with f.open(encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))

def process(home,out,name):
    start=time.perf_counter()
    p=sr.params(home,5)
    central=home/'guided_routes'/'primary'/name
    opt=read(central/'optimum.csv')
    tfr=read(central/'transfer.csv')
    winners=[(float(r['k_kNm']),float(r['d_kNsm']))for r in opt]
    def prior(i,j):
        return next(x for x in tfr if int(x['owner'])==i and int(x['receiver'])==j and x['method']=='0')
    other=mm.test_points(p,make(basis(5,4),name,'nodal'))
    mm.dump(out,'nodal',other,'route omega Omega sector nodal curvature rel_error corner_margin residual symmetry')
    nom0,h0=cfg['primary'];nom1,h1=cfg['refine']
    orig=basis(5,nom0);fine=basis(5,nom1)
    main=make(orig,name)
    stats=[];data=[];obs=[];bounds=[];witness=[];box=[];bands=[];changed=[]


    def case(tag,pair,H,repeat):
        ts=time.perf_counter()
        stats.extend(z['record']for z in pair.paths)
        obs.extend(readouts(pair))
        class Higher(mm.Compare):
            def __init__(self,p,geom,N):
                self.p=p;self.geom=geom;self.small=False
                self.tol=cfg['full_band_rel_tol']
                self.cut_tol=cfg['peak_relative_tolerance']
                self.system=mm.setup(geom,p,N)
                self.scans={};self.status=[];self.points={};self.load={};self.fchecks=[];self.bands=[]
                self.estimates={};self.winners={};self.records=[];self.target=[];self.moves=[]
        c=Higher(p,pair,H)
        for i,j in [(0,0),(1,1),(2,0),(2,1)]:
            old=prior(i,j)
            k,d=winners[i]
            lo,hi,_,_=c.scan(j,[k,d])
            ulo,uhi=[float(old[key])for key in ['gain_low','gain_high']]
            dev=max(abs(hi/ulo-1),abs(lo/uhi-1))
            data.append([tag,pair.div,H,i,j,k,d,lo,hi,ulo,uhi,dev])
        print(name,tag,'maximum relative change',max(x[-1]for x in data[-4:]),flush=True)
        if repeat:
            for i,seed in enumerate(winners):c.bound(i,seed)
            bounds.extend([[tag,*r]for r in c.target])
            witness.extend([[tag,*r]for r in c.fchecks])
            box.extend([[tag,*r]for r in c.status])
            changed.extend([[tag,*r]for r in c.moves])
            print(name,tag,'common loss (%)',100*(c.estimates[2][0]-1),100*(c.estimates[2][1]-1),flush=True)
        bands.extend([dict(variant=tag,**z)for z in c.bands])
        print(name,tag,'seconds',round(time.perf_counter()-ts,2),flush=True)
    case('harmonics',make(orig,name,'harmonics'),h1,False)
    case('frozen',make(fine,name,'frozen',main),h0,False)
    case('refined',make(fine,name,'refined'),h1,True)
    case('continuous',make(orig,name,'continuous'),h0,True)
    mm.dump(out,'static',stats)
    mm.dump(out,'readout',obs)
    mm.dump(out,'refinement',data,'variant div N owner receiver k_kNm d_kNsm low high original_low original_high max_deviation')
    mm.dump(out,'optimum',bounds,'variant owner k_kNm d_kNsm lower upper anchors area leaves depth')
    mm.dump(out,'witnesses',witness,'variant route Omega sector omega k_kNm d_kNsm lower upper complete residual symmetry')
    mm.dump(out,'boxes',box,'variant owner tolerance denominator_gap upper threshold anchors final lower area leaves depth boxes trials')
    mm.dump(out,'moves',changed,'variant owner k_kNm d_kNsm lower upper cuts best')
    mm.dump(out,'bands',bands)
    print(name,'total seconds',round(time.perf_counter()-start,2))
if __name__=='__main__':process(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3])

