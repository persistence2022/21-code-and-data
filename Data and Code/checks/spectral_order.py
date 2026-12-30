import csv
from pathlib import Path
import tempfile
import numpy as np
from spectral_angles import masks,require,cubic_bounds,circle_max
from spectral_search import Packet,evaluate_channel,OPTIONS,reduce_tree
from spectral_review import unique,compare_mask
from spectral_stationary import read,write
from demand_scan import systems,settings,channel_code,SPEEDS,change_order
from demand_direct import solve_one
from demand_refine import rebuild_basis

SHARED,COMMON=masks(6)
SIZE=len(SHARED)
LEVELS=(6,8,10)
MESHES=(384,576,768)
PROBES=((1,0),(2,1),(1,2))
ANCHOR=(576,8)

def choose(h):
    labels,mask=masks(h)
    keep=np.array([mask[labels.index(label)] for label in SHARED])
    require(len(set(SHARED))==SIZE==92 and np.array_equal(keep[:,h-6:h+7],COMMON),
            'Signed mask alignment')
    for row,(kind,a,b) in zip(keep,SHARED,strict=True):
        indices=set(int(k)-h for k in np.flatnonzero(row))
        all_orders=set(range(-h,h+1))
        expect={'carrier':{0},'complete':all_orders,'omit':all_orders-{a},
                'one':{0,a},'two':{0,a,b}}[kind]
        require(indices==expect,'Missing outer orders')
    return keep

def angle_check(approx,error,direct,keep):

    lo,hi=cubic_bounds(approx*keep,1024)
    lo=(lo-error)*(1.-1.e-11)
    hi=(hi+error)*(1.+1.e-11)
    witness=[circle_max(row) for row in direct*keep]
    values=np.array([r[0]for r in witness])
    require(np.all((lo>0)&(lo<=hi)) and np.all(values>0) and max(r[2]for r in witness)<1.e-10,
            'Ill-conditioned common-frequency maximum')
    require(np.all(lo<=values*(1.+3.e-11)) and np.all(hi>=values*(1.-3.e-11)),'Direct value outside bounds')
    return lo,hi,values

def fixed(y,p,pt,j,code,w,keep):
    core=Packet(y,p,*pt,j,degree=OPTIONS[2],phases=256)
    z,eta,_,gamma,margin=core.solve(w,0.)
    raw,defect,iterations,balance=solve_one(y,p,*pt,j,w)
    require(gamma==0 and margin>0 and defect<1.e-10 and balance<1.e-8,'Common-frequency residual')
    ans=angle_check(z[0],eta,raw[2],keep)
    rec=[dict(id=code,omega=w,order=int(k),re=a.real,im=a.imag,full_re=b.real,full_im=b.imag,
              error=eta,defect=defect,iterations=iterations,equilibrium=balance)
         for k,a,b in zip(y.orders,z[0],raw[2],strict=True)]
    return rec,ans

def midpoint(ref,ids):
    return .5*sum(float(ref[code,'stroke']['frequency'])for code in ids)

def configuration(n,h,tag,io,j,t):
    p='joint' if (n,h)==ANCHOR else 'reference'
    use='retain' if tag=='retain'else p
    return tuple(channel_code(n,h,t,use,i,io,j)for i in (0,1))

def run_grid(data,source,n,t,folder,levels=LEVELS,probes=PROBES):
    require(n in MESHES and t in (100,500),'Unknown mesh or prestrain')
    raw=unique(read(source/'refined/fine_peaks.csv'),'id quantity')
    folder.mkdir(parents=True)
    tree=folder/'trees'
    tree.mkdir()
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        _,z,_=systems(data,Path(tmp),n,t,LEVELS)
        systems0={(i,om):rebuild_basis(z.system[i][om])for i in (0,1)for om in SPEEDS[1:]}
    peaks=[];diagnostics=[];fixed_records=[]
    for h in levels:
        keep=choose(h)
        for label,commands,_,same in settings(data,n,h,t):
            if not same:continue
            pt=tuple(float(commands[0][key])for key in ('k_kNm','d_kNsm'))
            for io,j in probes:
                ids=configuration(n,h,label,io,j,t)
                w=midpoint(raw,ids)
                for i,code in enumerate(ids):
                    require(code==channel_code(n,h,t,label,i,io,j),'Identical physical command')
                    y=change_order(systems0[i,SPEEDS[io]],h)
                    rec,(lo,hi,value)=fixed(y,z.sets[i],pt,j,code,w,keep)
                    rows,foot=evaluate_channel(y,z.sets[i],pt,j,code,tree,labels=SHARED,keep=keep)
                    for ix,r in enumerate(rows):
                        r.update(fixed_w=w,fixed_lo=lo[ix],fixed_hi=hi[ix],fixed_direct=value[ix])
                    foot.update(k_kNm=pt[0],d_kNsm=pt[1],fixed_w=w)
                    fixed_records.extend(rec);peaks.extend(rows);diagnostics.append(foot)
            print('Shared signed orders',n,h,t,label,len(peaks),flush=True)
    write(folder/'checks.csv',diagnostics)
    write(folder/'peaks.csv',peaks)
    write(folder/'midpoint.csv',fixed_records)
    return folder

def tallies(cases):
    rec=[]
    groups={}
    for r in cases:groups.setdefault(r['P'],[]).append(r)
    for key,rows in groups.items():
        base=rows[0]
        out={k:base[k] for k in ('P','Q','command','n','H','prestrain','tension_N','channel',
                               'k_kNm','d_kNsm','fixed_w')}
        require([(r['method'],int(r['n1']),int(r['n2']))for r in rows]==SHARED,'Signed order labels')
        changes=[]
        for mode in ['fixed','free']:
            complete,carrier=(int(r[mode])for r in rows[:2])
            out[mode+'_complete']=complete
            out[mode+'_carrier']=carrier
            out[mode+'_unresolved']=sum(int(v[mode])==0 for v in rows)
            for task in ('one','two','omit'):
                ref=complete if task=='omit'else carrier
                event=[v['key']for v in rows if v['method']==task and int(v[mode])*ref<0]
                out[mode+'_'+task]=len(event)
                out[mode+'_'+task+'_set']=' '.join(event)
        changes=[v['key']for v in rows if int(v['fixed'])*int(v['free'])<0]
        out['changed']=len(changes)
        out['changed_set']=' '.join(changes)
        rec.append(out)
    return rec

def order_tag(kind,a,b):
    if kind in ['complete','carrier']:return kind
    if kind=='omit':return f'drop({a:+d})'
    if kind=='one':return f'add({a:+d})'
    return f'add({a:+d},{b:+d})'

def matches(x,y,u,v):
    return max(float(x),float(u))<=min(float(y),float(v))

def check_route(folder,code,peaks,stats,vals,keep,ref,design,w,roots=True):
    with np.load(folder/'trees'/(code+'.npz'),allow_pickle=False)as f:
        block=reduce_tree(f,number=SIZE)
        shape=[len(f['depth']),int(sum(f['split'])),int(sum(1-f['valid'])),max(f['depth'])]
        require(all(int(stats[key])==v for key,v in zip(('total','split','invalid','max_level'),shape,strict=True)),
                'Tree statistics')
    h=int(design[code,]['H'])
    require(all(float(stats[key])==float(design[code,][key])for key in ('k_kNm','d_kNsm'))
            and float(stats['fixed_w'])==w,'Changing setting')
    require([int(a['order'])for a in vals]==list(range(-h,h+1)) and
            all(float(a['omega'])==w and float(a['error'])==float(vals[0]['error'])
                and 0<=float(a['defect'])<1.e-10 and 0<=float(a['equilibrium'])<1.e-8 for a in vals),
            'Midpoint index')
    if roots:
        approx,direct=(np.array([complex(float(b[prefix+'re']),float(b[prefix+'im']))for b in vals])
                       for prefix in ('','full_'))
        low,high,root=angle_check(approx,float(vals[0]['error']),direct,keep)
    for k,(row,label)in enumerate(zip(peaks,SHARED,strict=True)):
        require((row['method'],int(row['n1']),int(row['n2']))==label and int(row['mask'])==k,
                'Order alignment')
        require(all(float(row[t])==float(x[k])for t,x in
                zip(('low','high','omega','first','last','cells'),block,strict=True)),'Peak extraction')
        require(float(row['fixed_w'])==w and 0<=float(row['relative_outside'])<3.e-11 and
                0<=float(row['defect'])<1.e-10 and 0<=float(row['equilibrium'])<1.e-8 and
                0<=float(row['stationarity'])<1.e-10,'Numerical witness')
        value=float(row['full_witness'])
        require(value>0. and max(0.,float(row['low'])-value,value-float(row['high']))/value==
                float(row['relative_outside']),'Witness residual')
        if roots:
            require(float(row['fixed_lo'])==low[k]and float(row['fixed_hi'])==high[k] and
                    abs(float(row['fixed_direct'])/root[k]-1.)<=2.e-11,'Repeated midpoint')
        if k<2:
            r=ref[code,'stroke'if k==0 else 'centre_stroke']
            require(matches(row['low'],row['high'],r['lower'],r['upper'])and
                    matches(row['first'],row['last'],r['first'],r['last']),'Control projection mismatch')

def audit_grid(source,link,n,t,folder,levels=LEVELS,probes=PROBES,roots=True):
    ref=unique(read(source/'refined/fine_peaks.csv'),'id quantity')
    design=unique(read(source/'primary/settings.csv'),'id')
    freq={};peaks={}
    for dest,f in ((freq,'midpoint'),(peaks,'peaks')):
        for v in read(folder/(f+'.csv')):
            dest.setdefault(v['id'],[]).append(v)
    stats=unique(read(folder/'checks.csv'),'id')
    seen=set()
    pairs=[]
    for h in levels:
        keep=choose(h)
        for cmd in ('joint','retain'):
            for io,j in probes:
                ids=configuration(n,h,cmd,io,j,t)
                w=midpoint(ref,ids)
                actual=design[ids[0],]
                for code in ids:
                    check_route(folder,code,peaks[code],stats[code,],freq[code],keep,ref,design,w,roots)
                    require(code not in seen and design[code,]['reference']=='1','Repeated setting')
                    require(all(actual[k]==design[code,][k]for k in ('micro','tension_N','k_kNm','d_kNsm','Omega','sector')),
                            'Paired commands')
                    seen.add(code)
                pbase,qbase=configuration(*ANCHOR,cmd,io,j,t)
                for v,b,lab in zip(peaks[ids[0]],peaks[ids[1]],SHARED,strict=True):
                    kind,i1,i2=lab
                    base=link[pbase,qbase,kind,str(i1),str(i2)]
                    require(all(float(base[k])==float(actual[k])for k in ('k_kNm','d_kNsm','Omega','tension_N')),
                            'Anchor invariance')
                    lo,hi,sign=compare_mask(v,b)
                    fixed=lambda a:dict(low=a['fixed_lo'],high=a['fixed_hi'])
                    fl,fh,fs=compare_mask(fixed(v),fixed(b))
                    key=order_tag(*lab)
                    if (n,h)==ANCHOR:
                        require(matches(fl,fh,base['fixed_ppm_lo'],base['fixed_ppm_hi']) and
                                matches(lo,hi,base['free_ppm_lo'],base['free_ppm_hi']) and
                                all(matches(vv['low'],vv['high'],base[path+'_lo'],base[path+'_hi'])
                                    for vv,path in ((v,'P'),(b,'Q')))and float(base['paired_omega'])==w,
                                ('Reference order sets differ',key,ids[0]))
                    label='CLU'[j]+str(io+1)
                    pairs.append(dict(P=ids[0],Q=ids[1],n=n,H=h,prestrain=t,tension_N=actual['tension_N'],
                             k_kNm=actual['k_kNm'],d_kNsm=actual['d_kNsm'],command=cmd,channel=label,
                             method=kind,n1=i1,n2=i2,key=key,fixed_w=w,fixed_lo=fl,fixed_hi=fh,fixed=fs,
                             free_lo=lo,free_hi=hi,free=sign,ref_fixed=int(base['fixed']),ref_free=int(base['free']),
                             moved_fixed=int(int(base['fixed'])*fs<0),moved_free=int(int(base['free'])*sign<0)))
    require({p.stem for p in (folder/'trees').glob('*.npz')}==set(freq)==set(peaks)==seen=={k[0]for k in stats},
            'Missing or repeated control route')
    require(len(pairs)==len(levels)*len(probes)*2*SIZE,'Count of response pairs')
    return pairs

def link_to(study):
    return unique(read(study/'comparison.csv'),'P Q method n1 n2')

def summary(source,study,root,roots=True):
    link=link_to(study)
    data=[]
    for n in MESHES:
        for t in (100,500):
            data.extend(audit_grid(source,link,n,t,root/f'grid_{n}_{t}',roots=roots))
    grouped=tallies(data)
    require(len(grouped)==108 and len(data)==9936 and len({(v['P'],v['key'])for v in data})==9936,'Resolution table')
    print('Order comparisons',len(data),'settings',len(grouped),'changed from the anchor at the midpoint or over the band',
          sum(r['moved_fixed']for r in data),sum(r['moved_free']for r in data),flush=True)
    return {'paired':data,'summary':grouped}
