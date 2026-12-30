from review_checks import *
from decision_window import triples,window,F
from itertools import product
from collections import defaultdict

def audit(where,family):
    data=require_file(where,'sensitivity',10)
    specs=[(n,h,t,a)for n,h,t in [(384,6,'fixed'),(576,8,'fixed'),(576,10,'fixed'),(768,10,'fixed'),(768,10,'refit')]for a in [760,770]]
    for a in (760,770):
        path=where/('n576_H8_module_%04d'%a)
        x=require_file(path,'checks',8)
        check(len({(z['method'],z['owner'],z['receiver'])for z in x})==8,'module coverage')
        check(max(val(z,'relative')for z in x)<2e-8,'SVD point check')
    def equal(x,y,name):check(close(x,y,1e-10),(name,x,y))
    for (n,h,t,a),r in zip(specs,data,strict=True):
        label='n%d_H%d_%s_%04d'%(n,h,t,a)
        f=where/label
        base=family/'focus'/('n576_a%04d'%a)
        u=require_file(base,'decision',1)[0]
        check(r==require_file(f,'result',1)[0],label)
        check(int(r['n_el'])==n and int(r['H'])==h and r['geometry']==t,label)
        equal(r['amplitude_m'],a/1000.,label)
        raw=require_file(f,'geometry',16)
        err=0.
        for v,b in zip(raw,require_file(base,'geometry',16)):
            for k in ['profile','node','x_m']:equal(v[k],b[k],k)
            err=max(err,abs(val(v,'e_m')-val(b,'e_m')))
        equal(err,r['offset_change_m'],'offset')
        if t=='fixed':check(err==0.,'physical path changed')
        x,y=require_file(f,'static',2)
        for i,j in [('beta','beta'),('Caa','A_FE'),('Cta','R_FE'),('exact_aa','A_integral'),('exact_ta','R_integral')]:
            equal(abs(val(x,i)/val(y,i)-1),r['rel_'+j],i)
        check(max(val(r,'rel_A_integral'),val(r,'rel_R_integral'))<1e-9,'static readings')
        if t=='refit':check(val(r,'rel_beta')<1e-10,'rematching')
        for rel in ('spectrum','nodal'):
            b=require_file(f,rel,3)
            check(min(val(z,'mu_min')for z in b)>0,'factorization')
        covers=[v for v in require_file(f,'boxes')if v['final']=='1']
        check(sorted(v['owner']for v in covers)==['0','1','2'],'complete covers')
        for v in covers:equal(v['area'],260000,'area')
        equal(L0:=val(r,'lower_pct'),100*(val(next(v for v in covers if v['owner']=='2'),'lower')-1),'lower')
        equal(U0:=val(r,'upper_pct'),100*(val(next(v for v in covers if v['owner']=='2'),'upper')-1),'upper')
        L,U,B=triples(f)
        equal(L0,float((L-1)*100),'lower')
        equal(U0,float((U-1)*100),'upper')
        result=window(L,U,B,F(1001,1000))
        check(r['status']=={'excluded':'above','feasible':'below','open':'open'}[result['rule']],'direction')
        if n==576 and h==8:
            check(max(L0,val(u,'lower_pct'))<=min(U0,val(u,'upper_pct')),'second decomposition')
        tr=require_file(f,'transfer',8)
        idx=lambda z:tuple(int(z[k]) for k in ('method','owner','receiver'))
        own={idx(z):z for z in tr}
        check(set(own)==set(product([0],[0,1,2],[0,1]))|set(product([1],[2],[0,1])),'transfer set')
        for v in (own[1,2,0],own[1,2,1]):
            for k in ('k_kNm','d_kNsm'):equal(v[k],u[k],k)
        for k in ('low_pct','high_pct'):
            equal(max(val(own[1,2,i],'loss_'+k)for i in (0,1)),r['retained_'+k],k)
        bands=defaultdict(list)
        for z in require_file(f,'bands',9*int(r['scans'])):
            check(val(z,'left')==5 and val(z,'right')==9 and val(z,'gap')==0,'band cover')
            bands[z['run']].append(z)
        for v in tr:
            w=bands[v['scan']]
            check({(val(z,'Omega'),int(z['sector']))for z in w}==set(product((.75,1,1.27),(1,2,3))),'speeds')
            check(all(z['route']==v['receiver']for z in w),'receiver')
            for j in ('k_kNm','d_kNsm'):
                for z in w:equal(v[j],z[j],j)
            equal(max(val(z,'lo')for z in w),v['gain_low'],'low gain')
            equal(max(val(z,'hi')for z in w),v['gain_high'],'high gain')
            equal(100*max(0.,val(v,'gain_low')/val(v,'best_hi')-1),v['loss_low_pct'],'loss')
            equal(100*(val(v,'gain_high')/val(v,'best_lo')-1),v['loss_high_pct'],'loss')
        stable=[q for q in require_file(f,'periodic')if int(q['accepted'])]
        check(len(stable)==24 and {(idx(z),val(z,'Omega'))for z in stable}==set(product(own,[.75,1.,1.27])),'periodic')
        harmon=[v for v in stable if int(v['frequency_checked'])]
        check(len(harmon)==8 and set(map(idx,harmon))==set(own),'harmonic')
        for v in stable:
            dr,dh=val(v,'step_change'),val(v,'mode_change')
            check(0<=dr<=5e-5 and 0<=dh<=5e-4 and 0<=val(v,'rho')<1-dr-dh,'stability')
        for v in harmon:
            z=own[idx(v)]
            for k in ('omega','Omega','sector','k_kNm','d_kNsm'):equal(v[k],z[k],k)
            check(val(z,'gain_low')-1e-8<=val(v,'point_um_N')<=val(z,'gain_high')+1e-8,'point')
            equal(abs(val(v,'mbc_um_N')/val(v,'point_um_N')-1.),v['relative_difference'],'MBC')
        equal(max(val(z,'rho') for z in stable),r['rho_max'],'max rho')
        equal(max(val(z,'relative_difference')for z in harmon),r['max_check'],'harmonic')
        check(val(r,'max_check')<2e-5,'MBC tolerance')
        print(label,r['status'],L0,U0)
    print('Ten independent cover extractions. The underlying blade is shared.')

if __name__=='__main__':
    import decimal
    decimal.getcontext().prec=65
    ap=argparse.ArgumentParser()
    ap.add_argument('--home',type=Path,required=True)
    ap.add_argument('--compare',type=Path)
    ar=ap.parse_args()
    audit(ar.home/'threshold_results',ar.home/'family_results')
    if ar.compare:
        audit(ar.compare/'threshold_results',ar.compare/'family_results')
        compare(ar.home/'threshold_results',ar.compare/'threshold_results')
