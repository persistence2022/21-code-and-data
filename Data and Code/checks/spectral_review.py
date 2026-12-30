from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from spectral_angles import require
from spectral_stationary import read,write
from spectral_search import LABELS, N, reduce_tree, TOL

def unique(rows,fields):
    out={}
    for row in rows:
        k=tuple(row[z] for z in fields.split())
        require(k not in out,('Duplicate key',k))
        out[k]=row
    return out

def cell_id(code):
    n,h,t,cmd,i,v,s=code.split('_')
    require((n,h)==('576','8') and t in ('100','500') and cmd in ('joint','retain')
            and i in ('0','1') and v in ('0','1','2') and s in ('1','2','3'),code)
    return int(t),cmd,int(i),int(v),int(s)

def compare_mask(P,Q):
    a,b=(float(P[k])for k in ('low','high'))
    c,d=(float(Q[k])for k in ('low','high'))
    require(a>0 and d>=c>0 and b>=a,'Nonpositive demand')
    low,high=1.e6*(a/d-1),1.e6*(b/c-1)
    return low,high,(1 if low>0. else -1 if high<0. else 0)

def peak_tree(folder,ref,subset=False,span=(0,16)):
    rows=read(folder/'peaks.csv')
    grouped=defaultdict(list)
    for r in rows:
        grouped[r['id']].append(r)
    files={f.stem for f in (folder/'trees').glob('*.npz')}
    lines=read(folder/'checks.csv')
    checks={x['id']:x for x in lines}
    require(len(lines)==len(checks),'Duplicated coverage record')
    require(files==set(grouped)==set(checks),'Tree set')
    require(subset or len(files)==36,'Block size')
    scale=[]
    for code,Y in grouped.items():
        cell_id(code)
        tfile=folder/'trees'/(code+'.npz')
        with np.load(tfile,allow_pickle=False) as data:
            gains=reduce_tree(data,span)
            for field,count in zip(('total','split','invalid','max_level'),
                    [len(data['depth']),int(np.sum(data['split'])),int(np.sum(1-data['valid'])),max(data['depth'])]):
                require(int(checks[code][field])==count,'Coverage count')
            require(set(data['phase_count'])<={0,256,512,1024} and
                    np.all((data['phase_count']==0)==(data['valid']==0)), 'Phase grid record')
        require(len(Y)==N and len(set(v['omega']for v in Y))==int(checks[code]['solves']),'Witness count')
        for ix,(row,label)in enumerate(zip(Y,LABELS,strict=True)):
            key=(row['method'],int(row['n1']),int(row['n2']))
            require(ix==int(row['mask'])and label==key,'Spectral selection')
            require(all(float(row[t])==float(v[ix])for t,v in
                     zip(('low','high','omega','first','last','cells'),gains,strict=True)),
                    'Stored result did not match frequency partition')
            value=float(row['full_witness'])
            delta=max(0.,float(row['low'])-value,value-float(row['high']))/value
            require(delta==float(row['relative_outside'])and delta<3.e-11 and
                    float(row['stationarity'])<1.e-10 and float(row['defect'])<1.e-10
                    and float(row['equilibrium'])<1.e-8, 'Witness check')
            if ix<2 and ref is not None:
                output='stroke' if ix==0 else 'centre_stroke'
                b=ref[code,output]
                low=max(float(row['low']),float(b['lower']))
                high=min(float(row['high']),float(b['upper']))
                require(low<=high,('Separate embedding disagrees',code,output))
                require(max(float(b['first']),float(row['first']))<=min(float(b['last']),float(row['last'])),
                        'No common candidate frequencies')
                scale.append(dict(id=code,quantity=output,lower=low,upper=high,
                         primary_omega=b['frequency'],additional_omega=row['omega']))
    return grouped,scale

def collect(source,folders,subset=False):
    reference=unique(read(source/'refined/fine_peaks.csv'),'id quantity')
    archived=unique([v for v in read(source/'orders/subsets.csv') if v['basis']=='stroke'],'P Q method n1 n2')
    cfg=unique(read(source/'primary/settings.csv'),'id')
    pk={}
    cross=[]
    for folder in folders:
        group,same=peak_tree(folder,reference,subset)
        require(not (group.keys() & pk.keys()),'Overlapping blocks')
        cross.extend(same)
        pk.update(group)
    require(subset or len(pk)==72,'Incomplete route set')
    ret=[]
    contrast=[]
    ids=set()
    for p in sorted(pk):
        t,cmd,i,v,s=cell_id(p)
        if i!=0:
            continue
        q=f'576_8_{t}_{cmd}_1_{v}_{s}'
        r0,r1=cfg[p,],cfg[q,]
        ids.update([p,q])
        require(all(r0[k]==r1[k]for k in ['micro','command','n','H','tension_N','k_kNm','d_kNsm','Omega','sector']),
                'Mismatch of controls')
        fields=dict(P=p,Q=q,tension_N=r0['tension_N'],command=cmd,
                    k_kNm=r0['k_kNm'],d_kNsm=r0['d_kNsm'],Omega=r0['Omega'],sector=s,
                    channel='CLU'[s-1]+str(v+1))
        fixed=[];variable=[];pairs=[]
        for a,b in zip(pk[p],pk[q],strict=True):
            key=a['method'],a['n1'],a['n2']
            orig=archived[(p,q)+key]
            lo,hi,direction=compare_mask(a,b)
            fixed.append(int(orig['direction']))
            variable.append(direction)
            pairs.append(dict(**fields,method=key[0],n1=key[1],n2=key[2],mask=a['mask'],
                    P_lo=a['low'],P_hi=a['high'],P_omega=a['omega'],
                    Q_lo=b['low'],Q_hi=b['high'],Q_omega=b['omega'],
                    paired_omega=orig['omega'],fixed_ppm_lo=orig['gap_ppm_lo'],fixed_ppm_hi=orig['gap_ppm_hi'],
                    fixed=fixed[-1],free_ppm_lo=lo,free_ppm_hi=hi,free=direction))
        contrast.extend(pairs)
        tally=fields.copy()
        for key,signs in [('fixed',fixed),('free',variable)]:
            complete,carrier=signs[:2]
            changes=int(complete*carrier<0)
            def collect_labels(method):
                out=[]
                for sign,(label,n1,n2)in zip(signs,LABELS,strict=True):
                    if method!=label:continue
                    if label=='omit' and sign*complete<0:out.append(str(n1))
                    if label=='one' and sign*carrier<0:out.append(str(n1))
                    if label=='two' and sign*carrier<0:out.append(f'({n1:+d},{n2:+d})')
                return out
            tally[key+'_carrier']=carrier
            tally[key+'_complete']=complete
            tally[key+'_reversal']=changes
            tally[key+'_unresolved']=signs.count(0)
            for mode in ('one','two','omit'):
                labels=collect_labels(mode)
                tally[key+'_'+mode]=len(labels)
                tally[key+'_'+mode+'_orders']=' '.join(labels)
        tally['differences']=sum(a*b<0 for a,b in zip(fixed,variable))
        tally['unresolved_either']=sum(a*b==0 for a,b in zip(fixed,variable))
        for j,name in enumerate(('full','carrier')):
            for suffix in ('lo','hi'):
                tally[name+'_'+suffix]=pairs[j]['free_ppm_'+suffix]
        ret.append(tally)
    require(ids==set(pk),'Unpaired paths')
    results={'comparison':contrast,'outcome':ret,'overlap':cross}
    if not subset:
        from spectral_split import review_split
        results['split']=review_split(folders,pk,contrast)
    return results

def local_summary(data):
    pairs,labels,overlap=(data[k]for k in ['comparison','outcome','overlap'])
    print('Total pairs',len(pairs),'variable reversals',sum(int(r['free_reversal'])for r in labels),
        'sign changes between protocols',sum(int(r['differences']) for r in labels),
        'undecided',sum(int(r['unresolved_either']) for r in labels),'intersecting ranges',len(overlap),flush=True)
    c=Counter((r['channel'],r['free_carrier'],r['free_complete'],r['free_one'],
              r['free_two'],r['free_omit'])for r in labels)
    print('Channel, carrier, complete, additions and omissions',sorted(c.items()),flush=True)

def save_results(target,data):
    local_summary(data)
    for name,rows in data.items():
        write(target/(name+'.csv'),rows)
