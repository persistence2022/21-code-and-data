from itertools import combinations
from pathlib import Path
import sys
import numpy as np
from demand_scan import read,emit,need
from demand_bound import harmonic_bound,HERE
from demand_summary import group,unique,interval,div,signed,fields,overlap

GRID=8192

def evaluate(z,orders,h=GRID):

    where=[u+8 for u in orders]
    f=z[:,where]
    if len(orders)<=2:

        return np.repeat(abs(f).sum(1)[:,None],2,axis=1)
    return np.stack(harmonic_bound(f,np.asarray(orders),h),axis=1)

def compute(src,dst):
    src,dst=Path(src).resolve(strict=True),Path(dst).resolve()
    need(not(dst.is_relative_to(HERE.parent)or HERE.parent.is_relative_to(dst)),'Separate output')
    need(not(dst.is_relative_to(src)or src.is_relative_to(dst)),'Separate control')
    need(not dst.exists()or not any(dst.iterdir()),'Choose a clean location')
    dst.mkdir(exist_ok=True,parents=True)
    specs=group(read(src/'paired_spectra.csv'),lambda r:(r['id'],r['basis']))
    contrasts=[x for x in read(src/'crossed.csv')if x['quantity']=='stroke']
    side=[i for i in range(-8,9)if i!=0]
    all_orders=tuple(range(-8,9))
    both=list(combinations(side,2))
    sets=[('complete',0,0,all_orders),('carrier',0,0,(0,))]
    sets+= [('one',j,0,(0,j))for j in side]
    sets+= [('two',j,k,(0,j,k))for j,k in both]
    sets+= [('omit',j,0,tuple(m for m in all_orders if m!=j))for j in side]
    need(len(sets)==154 and len(contrasts)==144,'Design')
    out=[];summary=[]
    for r in contrasts:
        p,q,basis,w=[r[u]for u in ('P','Q','basis','omega')]
        a,b=(specs[s,basis]for s in (p,q))
        need(all([int(g['order']) for g in vals]==list(all_orders)and all(g['omega']==w for g in vals)
                    for vals in (a,b)),'Signed harmonics')
        z=np.array([[complex(float(x['stroke_re']),float(x['stroke_im']))for x in y]for y in (a,b)])
        info=dict(P=p,Q=q,basis=basis,omega=w)
        rows=[]
        for mode,j,k,orders in sets:
            low=evaluate(z,orders)
            ratio=div(*low)
            if mode=='complete':
                high=np.exp([float(r[t])for t in ('log_peak_lo','log_peak_hi')])
                need(overlap(high,ratio),'Complete series')
            rows.append(dict(**info,method=mode,n1=j,n2=k,**fields('P_umN',low[0]),**fields('Q_umN',low[1]),
                          **fields('gap_ppm',ratio,1.e6,1.),direction=signed(ratio)))
        out.extend(rows)
        cs=group(rows,lambda x:x['method'])
        full,carrier=[cs[x][0]['direction']for x in ('complete','carrier')]
        def hits(s):
            return [v for v in cs[s]if v['direction']==full]if full else []
        one=hits('one')
        two=hits('two')
        omitted=[v for v in cs['omit']if v['direction']*full<0]
        row=dict(**info,full=full,carrier=carrier,unresolved=sum(not v['direction']for v in rows),
            matches_one=len(one),matches_two=len(two),omit_flips=len(omitted),
            single_order=one[0]['n1']if len(one)==1 else 0,
            pair_first=two[0]['n1']if len(two)==1 else 0,pair_second=two[0]['n2']if len(two)==1 else 0,
            omitted_orders='|'.join(str(z['n1'])for z in omitted))
        summary.append(row)
    emit(dst/'subsets.csv',out)
    emit(dst/'signs.csv',summary)
    print('Output subsets',len(out),'paired comparisons',len(summary),flush=True)
    return out,summary

def confirm(src,dst):


    specs=group(read(src/'paired_spectra.csv'),lambda r:(r['id'],r['basis']))
    key=lambda x:(x['P'],x['Q'],x['basis'])
    chk=unique(read(dst/'signs.csv'),key)
    data=group(read(dst/'subsets.csv'),key)
    need(set(chk)==set(data)and len(data)==144,'Pair count')
    sample=np.arange(2*GRID)
    wave=np.exp((2j*np.pi/len(sample))*np.outer(np.arange(-8,9),sample))
    covered=0
    for ix,d in data.items():
        p,q,basis=ix
        need(len(unique(d,lambda v:(v['method'],v['n1'],v['n2'])))==154,'Order counts')
        if int(chk[ix]['full'])*int(chk[ix]['carrier'])!=-1:continue
        f=np.array([[complex(float(x['stroke_re']),float(x['stroke_im']))for x in specs[s,basis]]for s in (p,q)])
        for x in d:
            a,b=int(x['n1']),int(x['n2'])
            use=dict(carrier=[0],one=[0,a],two=[0,a,b],complete=list(range(-8,9)),omit=[j for j in range(-8,9)if j!=a])[x['method']]
            mask=np.array(use)+8
            z=f[:,mask]
            v=abs(z@wave[mask]).max(1)
            err=.5*(np.pi/len(sample))**2*(abs(z)@np.square(use))
            direct=div((v[0],v[0]+err[0]),(v[1],v[1]+err[1]))
            for y,value,margin in zip(('P','Q'),v,err):
                l,u=interval(x,y+'_umN_lo',y+'_umN_hi')
                need(l<=(value+margin)*(1.+1.e-12)and u>=value*(1.-1.e-12),'Independent phase census')
            need(signed(direct)==int(x['direction']) or not int(x['direction']),'Crossed sign')
            covered+=1
    return covered
if __name__=='__main__':
    p=Path(sys.argv[1])
    compute(p,Path(sys.argv[2]))
    print('Direct Fourier checks',confirm(p,Path(sys.argv[2])))

