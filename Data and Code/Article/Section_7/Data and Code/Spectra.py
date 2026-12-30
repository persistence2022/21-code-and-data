import math
import numpy as np
from scipy.optimize import minimize_scalar
from collections import defaultdict, Counter
from itertools import product
from Comparisons import insist,save,unique
from Evidence import data,by
def maximum(z,N):
    h=float(2*np.pi/N)
    y=abs(np.fft.fft(z,N))
    best=float(y.max())
    modes=np.nonzero(z)[0]
    v=z[modes]
    if len(v)==1:return best
    if len(v)==2:return float(np.sum(np.abs(v)))
    def negative(x):return -abs(v@np.exp(-1j*modes*x))
    peaks=np.flatnonzero((y>=np.roll(y,1))&(y>np.roll(y,-1)))
    for j in peaks:
        opt=minimize_scalar(negative,bounds=(h*(int(j)-1),h*(int(j)+1)),method='bounded',options={'xatol':1e-12})
        insist(opt.success,'angle search')
        best=max(best,float(-opt.fun))
    return best
def spectra():
    meta=unique(data('demand/primary/settings',882),lambda r:r['id'])
    models=unique(data('demand/primary/models',12),lambda r:(r['n'],r['micro'],r['receiver']))
    bins=defaultdict(dict); residual=[]
    for r in data('demand/exchange/paired_spectra',4896):
        item=r['id']; o=int(r['order'])
        p=meta[item];m=models[p['n'],p['micro'],p['receiver']]
        m0,mc,kc=map(float,(m['mi_kg'],m['mc_kg'],m['kc_Nm']))
        k=1000*float(p['k_kNm']);d=1000*float(p['d_kNsm'])
        w=float(r['omega'])+o*float(p['Omega'])
        Z=(k+1j*w*d-(m0+3*mc)*w*w)/(1+mc*w*w/kc)
        f,y=[complex(float(r[q+'_re']),float(r[q+'_im']))for q in ('force','stroke')]
        err=abs(f-1e-6*Z*y)/max(abs(f),1.0)
        residual.append(err)
        key=(item,r['basis'],r['omega'])
        insist(o not in bins[key] and err<1e-10,'terminal factor',key,o,err)
        bins[key][o]=(f,y)
    insist(len(bins)==288 and all(set(b)==set(range(-8,9))for b in bins.values()),'signed orders')
    print('Complex coefficients',len(residual),'largest scaled defect',max(residual))
    return {key:np.asarray([b[j]for j in sorted(b)])for key,b in bins.items()}
def recompose():
    raw=spectra()
    rows=[]; differences=[]
    for r in data('demand/evidence/shape',288):
        col=int(r['quantity']=='stroke')
        X=[raw[r[t],r['basis'],r['omega']][:,col]for t in 'PQ']
        norm=[np.linalg.norm(x)for x in X]
        logarithm={}
        for i,j in product([0,1],repeat=2):
            z=(abs(X[i])/norm[i])*np.exp(1j*np.angle(X[j]))
            a,b=(maximum(z,N)for N in (1024,4096))
            differences.append(abs(a-b))
            logarithm[i,j]=math.log(b)
        aa,ab,ba,bb=[logarithm[x]for x in ((0,0),(0,1),(1,0),(1,1))]
        scale=math.log(norm[0]/norm[1])
        mag=(aa+ab-ba-bb)/2
        phase=(aa+ba-ab-bb)/2
        total=scale+aa-bb
        ppm=math.expm1(total)*1e6
        insist(abs(scale-float(r['log_norm']))<5e-14 and abs(total-scale-mag-phase)<5e-14,'normalization')
        for f,v in [('log_mag',mag),('log_phase',phase),('log_total',total),('full_ppm',ppm)]:
            tol=2e-13*(1e6 if f=='full_ppm' else 1)
            insist(float(r[f+'_lo'])-tol<=v<=float(r[f+'_hi'])+tol,'enclosure',r['P'],f,v)
        if col and (r['Omega'],r['sector'])in [('1.0','1'),('1.27','2')]:
            if r['basis']in ('stroke','centre_stroke'):
                insist(scale>0 and phase>0 and total<0 and mag<0,'exchange signs')
                for u,v in [(aa,ba),(ab,bb)]:
                    insist(scale+u-v<0,'negative at fixed phase')
                insist(aa-ab>0 and ba-bb>0,'relative phase offsets')
            else:insist(total>0,'common force frequencies')
        rows.append([r[k]for k in ['P','Q','basis','quantity','omega']]+[scale,mag,phase,total,ppm])
    insist(max(differences)<1e-11,'phase resolution')
    print('Phase exchanges',len(rows),'angular check',max(differences))
    save('Exchanges','P Q basis quantity omega log_norm log_magnitude log_phase log_ratio ppm',rows)
    return raw
def partial(raw):
    target=unique(data('demand/orders/signs',144),lambda r:(r['P'],r['basis']))
    table=data('spectral/comparison',5544)
    subset=[r for r in table if r['channel']in ('C2','L3')]
    byid=defaultdict(list)
    contrasts=[]
    for r in subset:
        a,b=int(r['n1']),int(r['n2'])
        mode=r['method']; orders=set(range(-8,9))
        keep={'carrier':{0},'complete':orders,'omit':orders-{a},'one':{0,a},'two':{0,a,b}}[mode]
        val=[]
        for t in 'PQ':
            z=raw[r[t],'stroke',r['paired_omega']][:,1].copy()
            z[[i+8 for i in orders-keep]]=0
            val.append(maximum(z,2048))
        effect=(val[0]/val[1]-1)*1e6
        lower,upper=[float(r['fixed_ppm_'+s])for s in ('lo','hi')]
        insist(lower-2e-7<=effect<=upper+2e-7,'reconstruction',r['P'],mode,a,b,effect,lower,upper)
        insist((effect>0)==(int(r['fixed'])>0)and r['fixed']==r['free'],'ranking',r['P'])
        byid[r['P']].append(r)
        contrasts.append([r['P'],r['Q'],r['channel'],mode,a,b,effect,r['free_ppm_lo'],r['free_ppm_hi']])
    insist(len(byid)==8,'channels')
    for key,V in byid.items():
        z=target[key,'stroke']; collective=V[0]['channel']=='C2'
        loc={m:[{int(v[k])for k in ('n1','n2')}-{0}for v in by(V,method=m)if int(v['fixed'])==s]for m,s in [('one',-1),('two',-1),('omit',1)]}
        insist(len(V)==154 and int(z['unresolved'])==0 and by(V,method='complete')[0]['fixed']=='-1' and by(V,method='carrier')[0]['fixed']=='1','base signs')
        if collective:
            insist(loc['one']==[{1}] and len(loc['two'])==15 and all(1 in j for j in loc['two'])and loc['omit']==[{1}],'collective')
        else:
            insist(not loc['one']and loc['two']==[{-2,1}]and sorted(v.copy().pop()for v in loc['omit'])==[-2,1],'lower input')
        insist(all(int(z[f])==len(loc[g])for f,g in [('matches_one','one'),('matches_two','two'),('omit_flips','omit')]),'omissions')
    save('Sidebands','P Q channel selection first second midpoint_ppm separate_low_ppm separate_high_ppm',contrasts)
    u2=by(table,channel='U2')
    insist(len(u2)==616 and all(r['fixed']==r['free']=='-1'for r in u2 if r['method']in ('complete','carrier')),'upper response')
    W=data('spectral/split',616)
    sec=[r for r in W if r['P_branch']!=r['Q_branch']]
    insist(Counter((r['command'],int(r['changed']))for r in sec)=={('retain',0):14,('joint',1):28},'split')
    for r in sec:
        initial=float(r['delta_left_lo']),float(r['delta_left_hi'])
        gain=float(r['gain_difference_lo']),float(r['gain_difference_hi'])
        insist(initial[1]<0 and r['P_branch']=='1'and r['Q_branch']=='-1','first peak')
        if r['changed']=='1':insist(gain[0]>841 and initial[0]>-613 and sum([initial[0],gain[0]])>0,'reversal')
        else:insist(gain[1]<119 and initial[1]<-608 and sum([initial[1],gain[1]])<0,'unchanged')
    free=data('carrier_readings/branches',188)
    insist(all(float(r['P_first'])>7.19 and float(r['Q_last'])<6.70 and r['command']=='joint'for r in free),'placement')
    print('Midpoint spectra',len(contrasts),'split cases',len(sec),'reversed',len(free))
def main():
    partial(recompose())
if __name__=='__main__':main()
