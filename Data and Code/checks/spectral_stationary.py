from pathlib import Path
import csv
import collections
import numpy as np
from spectral_angles import require, circle_max, cubic_bounds, masks, test

def read(path):
    with Path(path).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def write(path,rows):
    with Path(path).open('w',encoding='utf8',newline='')as f:
        it=iter(rows)
        header=next(it)
        w=csv.DictWriter(f,fieldnames=list(header),lineterminator='\n')
        w.writeheader()
        w.writerow(header)
        for row in it:
            require(row.keys()==header.keys(),'Output field mismatch')
            w.writerow(row)

def coefficients(folder):
    src=read(folder/'exchange/paired_spectra.csv')
    sets=collections.defaultdict(dict)
    omega={}
    for r in src:
        j=(r['id'],r['basis'])
        k=int(r['order'])
        require(k not in sets[j] and -8<=k<=8,'Order multiplicity')
        sets[j][k]=[complex(float(r[q+'_re']),float(r[q+'_im']))for q in ['force','stroke']]
        require(omega.setdefault(j,r['omega'])==r['omega'],'Inconsistent carrier')
    require(len(sets)==288 and len(src)==288*17,'Spectrum design')
    return {key:np.array([cols[i]for i in range(-8,9)]).T for key,cols in sets.items()},omega

def validate(source,destination):
    source=Path(source).resolve(strict=True)
    destination=Path(destination)
    destination.mkdir(parents=True,exist_ok=True)
    write(destination/'phase_tests.csv',test())
    spectra,freq=coefficients(source)
    lab,mask=masks()
    keymap=dict(zip(lab,mask,strict=True))
    count=collections.defaultdict(set)
    matched=[]
    expected=read(source/'orders/subsets.csv')
    for r in expected:
        ix=(r['P'],r['Q'],r['basis'])
        typ=(r['method'],int(r['n1']),int(r['n2']))
        require(typ not in count[ix],'Repeated comparison')
        count[ix].add(typ)
        cert={}
        for route in 'PQ':
            key=(r[route],r['basis'])
            require(r['omega']==freq[key],'Wrong carrier')
            z=spectra[key][1]*keymap[typ]
            p,t,g,k=circle_max(z)
            lo,hi=(float(r[route+'_umN_'+s])for s in ('lo','hi'))
            outside=max(0.,lo-p,p-hi)/p
            require(outside<=3.e-11 and g<1.e-10,('Stationary phase comparison',ix,typ,outside,g))
            require(abs(abs(np.exp(1j*np.arange(-8,9)*t)@z)/p-1.)<1.e-12,'Phase sign')
            cert[route]=p
            cert[route+'_theta']=t
            cert[route+'_stationarity']=g
            cert[route+'_circle_candidates']=k
            cert[route+'_relative_outside']=outside
        delta=1.e6*(cert['P']/cert['Q']-1.)
        sign=int(r['direction'])
        require(sign==0 or np.sign(delta)==sign,'Signed comparison')
        matched.append(dict(P=r['P'],Q=r['Q'],basis=r['basis'],omega=r['omega'],
                method=typ[0],n1=typ[1],n2=typ[2],gap_ppm=delta,direction=sign,
                **{('peak_'+k if len(k)==1 else k):x for k,x in cert.items()}))
    require(len(matched)==22176 and all(set(lab)==v for v in count.values()),'Mask set')
    write(destination/'stationary_pairs.csv',matched)
    checks=[]
    for r in read(source/'exchange/crossed.csv'):
        ix=(r['P'],r['Q'],r['basis'])
        require(ix in count,'Unexpected phase combination')
        q=['elastic','stroke'].index(r['quantity'])
        z=np.stack([spectra[k,r['basis']][q]for k in ix[:2]])
        vals=[]
        for a,ra in enumerate('PQ'):
            for b,rb in enumerate('PQ'):
                x=z[a]
                v=z[b]
                sig=abs(x)/np.linalg.norm(x)*np.exp(1j*np.angle(v))
                p,t,g,k=circle_max(sig)
                col='crest_'+ra+rb
                lo,hi=(float(r[col+'_'+s])for s in ('lo','hi'))
                outside=max(0.,lo-p,p-hi)/p
                require(outside<3.e-11 and g<1.e-10,'Mixed spectrum')
                vals.append((p,t,g,k,outside))
        logs=np.log(np.array([a[0] for a in vals]))
        effect=.5*np.array([[1,1,-1,-1],[1,-1,1,-1]])@logs
        for j,s in enumerate(['log_magnitude','log_phase']):
            require(float(r[s+'_lo'])-3.e-11<=effect[j]<=float(r[s+'_hi'])+3.e-11,'Exchange signs')
        hi=max(x[-1]for x in vals)
        checks.append(dict(P=ix[0],Q=ix[1],basis=ix[2],quantity=r['quantity'],omega=r['omega'],
                    **{name:vals[k][0]for k,name in enumerate(('PP','PQ','QP','QQ'))},
                    amplitude_effect=effect[0],phase_effect=effect[1],
                    max_relative_outside=hi,stationarity=max(x[2]for x in vals)))
    require(len(checks)==288,'Exchange row count')
    write(destination/'stationary_exchange.csv',checks)
    print('Root checks',2*len(matched),4*len(checks),'maximum relative distance',
          max(z[p+'_relative_outside']for z in matched for p in 'PQ'),
          max(z['max_relative_outside']for z in checks),'closest ppm',
          min(abs(z['gap_ppm']) for z in matched),flush=True)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('source',type=Path)
    p.add_argument('destination',type=Path)
    o=p.parse_args()
    require(not o.destination.exists(),'Select an unused output path')
    validate(o.source,o.destination)

