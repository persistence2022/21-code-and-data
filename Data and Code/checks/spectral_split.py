from pathlib import Path
import math
import numpy as np
from spectral_angles import require, circle_max
from spectral_stationary import read
from demand_direct import solve_one

SPANS={'left':(0,8),'right':(8,16)}
POINTS=np.arange(2560,3001,dtype=float)/400.
IDS=tuple(f'576_8_500_joint_{i}_1_3' for i in (0,1))

def terms(z):
    require(z.shape==(17,) and np.isfinite(z).all(),'Trace spectrum')
    full,angle,residual,count=circle_max(z)
    base=abs(z[8])
    side=abs(z[7])
    return dict(carrier=base,minus_one=side,partial=base+side,complete=full,
                theta=angle,stationarity=residual,phase_candidates=count)

def sweep(y,p,pt,j,name):

    require(j==2 and name in IDS,'Selected trace channel')
    ans=[]
    for w in POINTS:
        response,error,iterations,balance=solve_one(y,p,*pt,j,float(w))
        z=response[2]
        row=dict(id=name,omega=w,**terms(z),defect=error,iterations=iterations,equilibrium=balance)
        for n,v in enumerate(z):
            row[f're_{n-8}']=v.real
            row[f'im_{n-8}']=v.imag
        ans.append(row)
    return ans

def verify_samples(path,band):
    from spectral_review import unique
    from spectral_search import LABELS
    data=read(path)
    lookup=unique(data,'id omega')
    require(set(lookup)=={(tag,str(w))for tag in IDS for w in POINTS},'Trace grid')
    for item in data:
        tag=item['id']
        spectrum=np.array([complex(float(item['re_'+str(i)]),float(item['im_'+str(i)]))
                           for i in range(-8,9)])
        val=terms(spectrum)
        require(all(abs(float(item[k])-v)<=1.e-11*max(abs(v),1.)for k,v in val.items()),
                'Trace reconstruction')
        require(0.<=float(item['defect'])<1.e-10 and 0.<=float(item['equilibrium'])<1.e-8
                and float(item['stationarity'])<1.e-10 and int(item['iterations'])>0, 'Direct solve verification')
        for col,key in [('complete',0),('carrier',1),('partial',LABELS.index(('one',-1,0)))]:
            require(val[col]<=float(band[tag][key]['high'])*(1.+3.e-11),'Sample above peak bound')

def boundary_cap(folder,code):

    with np.load(folder/'trees'/(code+'.npz'),allow_pickle=False)as d:
        h=.125/(2**d['depth'])
        w=5.+(2*d['index']+1)*h
        used=(d['split']==0)&(w+h>=6.9)&(w-h<=7.1)
        require(used.any(),'Missing 7 rad/s neighbourhood')
        return d['upper'][used].max(axis=0)

def bounds(row):
    return float(row['low']),float(row['high'])

def hullmax(A,B):
    return max(A[0],B[0]),max(A[1],B[1])

def logrange(A,B):

    return 1.e6*math.log(A[0]/B[1]),1.e6*math.log(A[1]/B[0])

def sign(pair):
    return int(pair[0]>0)-int(pair[1]<0)

def gain(R,L):
    return tuple(max(0.,x)for x in logrange(R,L))

def contrast(source,left,right,seam):
    p,q=source['P'],source['Q']
    m=int(source['mask'])
    A,B,C,D=[bounds(t[n][m])for t,n in ((left,p),(left,q),(right,p),(right,q))]
    low=logrange(A,B);high=logrange(C,D)
    J=logrange(C,A);K=logrange(D,B)
    up= gain(C,A);uq=gain(D,B)
    effect=(up[0]-uq[1],up[1]-uq[0])
    total=logrange(hullmax(A,C),hullmax(B,D))
    closure=(low[0]+effect[0],low[1]+effect[1])
    require(closure[0]<=total[0]+1.e-8 and closure[1]>=total[1]-1.e-8,
            'Active-interval identity')
    tag={k:source[k]for k in ('P','Q','command','tension_N','method','n1','n2','mask','fixed','free')}
    for col,value in zip(('P_left','Q_left','P_right','Q_right','delta_left','delta_right',
                          'P_right_left','Q_right_left','P_gain','Q_gain','gain_difference',
                          'recombined','sum'),(A,B,C,D,low,high,J,K,up,uq,effect,total,closure),strict=True):
        tag[col+'_lo'],tag[col+'_hi']=value
    tag.update(P_left_at=left[p][m]['omega'],Q_left_at=left[q][m]['omega'],
               P_right_at=right[p][m]['omega'],Q_right_at=right[q][m]['omega'])
    for n,v,l,h in (('P',p,A,C),('Q',q,B,D)):
        tag[n+'_boundary']=seam[v][m]
        tag[n+'_stable']=int(seam[v][m]<min(l[0],h[0]))
    fixed,free=int(tag['fixed']),int(tag['free'])
    tag.update(P_branch=sign(J),Q_branch=sign(K),left_path=sign(low),
               right_path=sign(high),merged_path=sign(total),changed=int(fixed*free<0),
               correction_sufficient=int(sign(low)==fixed and fixed*sign(closure)<0
                  and sign(J)*sign(K)<0 and sign(total)==free))
    require(free*sign(total)>=0,'Different ordering after splitting')
    return tag

def review_split(folders,peaks,rows):
    from spectral_review import peak_tree,cell_id
    parts={g:{} for g in SPANS}
    seam={}
    for root in folders:
        for g,span in SPANS.items():
            group,_=peak_tree(root/g,None,True,span)
            expected={code for code in peaks if cell_id(code)[3:]==(1,3)
                       and root.name=='strain'+str(cell_id(code)[0])}
            require(set(group)==expected and len(group)==4 and not(set(group)&set(parts[g])),
                    'Split-channel identities')
            for code in group:
                seam[code]=np.maximum(seam.get(code,0.),boundary_cap(root/g,code))
            parts[g].update(group)
        if root.name=='strain500':
            verify_samples(root/'trace.csv',peaks)
    left,right=parts['left'],parts['right']
    require(len(left)==len(right)==8,'Exploratory check coverage')
    for code in left:
        for a,b,full in zip(left[code],right[code],peaks[code],strict=True):
            x,y=hullmax(bounds(a),bounds(b))
            p,q=bounds(full)
            require(max(x,p)<=min(y,q),'Separated whole and split bands')
    linked=[contrast(r,left,right,seam)for r in rows if r['channel']=='U2']
    require(len(linked)==616,'Unique split analyses')
    print('Split checks',len(linked),'changed',sum(r['changed']for r in linked),
          'accounted for',sum(r['correction_sufficient']for r in linked),
          'stable cuts',sum(r['P_stable']*r['Q_stable']for r in linked),flush=True)
    return linked
