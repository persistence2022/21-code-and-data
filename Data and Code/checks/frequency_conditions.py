from pathlib import Path
import tempfile
import numpy as np
from spectral_stationary import read, write
from spectral_angles import masks, circle_max, require
from spectral_search import Packet
from spectral_order import choose, SHARED, order_tag, LEVELS
from demand_scan import systems, SPEEDS, change_order
from demand_refine import rebuild_basis
from demand_direct import solve_one
from frequency_span import GRID, LIMIT, controls, quotient

MESHES = (384, 576, 768)
STRAINS = (100, 500)
AREAS = ('mean', 'hull')


def selections(n, h):
    if (n, h) == (576, 8):
        return masks(8)
    return SHARED, choose(h)


def all_inputs(root):

    fine = {r['id']:r for r in read(root/'demand/refined/fine_peaks.csv') if r['quantity']=='stroke'}
    config = {r['id']:r for r in read(root/'demand/primary/settings.csv')}
    existing = {}
    for filename, fixed_field, labels in [('spectral/comparison.csv','paired_omega','base'),
                                           ('common_orders/paired.csv','fixed_w','common')]:
        seen = set()
        for r in read(root/filename):
            p, q = r['P'], r['Q']
            cmd = config[p]
            n, h, t, j = (int(cmd[s]) for s in ('n','H','micro','sector'))
            require((r['command']==cmd['command'] or (r['command']=='joint' and cmd['command']=='reference'))
                    and (cmd['receiver'],config[q]['receiver'])==('0','1')
                    and all(cmd[s]==config[q][s] for s in ('n','H','micro','command','tension_N',
                                                            'Omega','sector','k_kNm','d_kNsm'))
                    and all(float(r[s])==float(cmd[s]) for s in ('tension_N','k_kNm','d_kNsm')),
                    'Physical condition')
            w = float(r[fixed_field])
            x, y = [tuple(float(fine[v][s]) for s in ('first','frequency','last')) for v in (p,q)]
            require(5<=x[0]<=x[1]<=x[2]<=9 and 5<=y[0]<=y[1]<=y[2]<=9 and w==.5*(x[1]+y[1]),
                    'Complete travel witnesses')
            bands = ((.5*(x[0]+y[0]),.5*(x[2]+y[2])),(min(x[0],y[0]),max(x[2],y[2])))
            require(bands[1][0]<=bands[0][0]<=w<=bands[0][1]<=bands[1][1]
                    and bands[0][0]<bands[0][1], 'Frequency bands')
            channel = 'CLU'[j-1]+str(1+SPEEDS.index(float(cmd['Omega'])))
            require(channel==r['channel'], 'Channel index')
            key = (r['method'], int(r['n1']), int(r['n2']))
            require((p,key) not in seen, 'Repeated label')
            seen.add((p,key))
            entry = dict(P=p,Q=q,n=n,H=h,micro=t,command=r['command'],channel=channel,
                         k_kNm=float(cmd['k_kNm']),d_kNsm=float(cmd['d_kNsm']),speed=float(cmd['Omega']),
                         sector=j,first_P=x[0],witness_P=x[1],last_P=x[2],
                         first_Q=y[0],witness_Q=y[1],last_Q=y[2],midpoint=w,
                         mean_a=bands[0][0],mean_b=bands[0][1],hull_a=bands[1][0],hull_b=bands[1][1])
            spec, lines = existing.setdefault(p,(entry,{}))
            require(spec==entry, 'Different case records')
            sign = (int(r['fixed']),int(r['free']))
            require(all(abs(i)==1 for i in sign),'Original ordering unresolved')
            if key in lines:
                require(lines[key][:2]==sign and lines[key][-1]=='base' and labels=='common',
                        'Discordant duplicated label')
                lines[key] = (*sign,'shared')
            else:
                lines[key] = (*sign,labels)
        require(len(seen)==(5544 if labels=='base' else 9936),'Registered records')
    for condition, targets in existing.values():
        lab, _ = selections(condition['n'],condition['H'])
        require(set(lab)==set(targets), 'Lost or added signed order')
    require(len(existing)==132 and sum(len(y) for x,y in existing.values())==14376
            and sum(e[-1]=='shared' for x,y in existing.values() for e in y.values())==1104,
            'Combined comparison inventory')
    return existing


def points(c):
    return sorted({c[k]for k in ('mean_a','mean_b','hull_a','hull_b','midpoint','witness_P','witness_Q')})


def direct(c, models, keep):

    rows, ratios = [], {}
    for w in points(c):
        amps = []
        for key, (y,p) in zip(('P','Q'),models,strict=True):
            sol, defect, its, balance = solve_one(y,p,c['k_kNm'],c['d_kNsm'],c['sector']-1,w)
            v = sol[2]
            vals = [circle_max(v*row) for row in keep]
            resid = max(z[2] for z in vals)
            require(resid<1.e-10 and defect<1.e-10 and balance<1.e-8,'Direct frequency check')
            amps.append(np.array([z[0]for z in vals]))
            for order, value in zip(y.orders, v, strict=True):
                rows.append(dict(P=c['P'],route=key,omega=w,order=int(order),real=value.real,
                                 imag=value.imag,defect=defect,iterations=its,equilibrium=balance,
                                 max_stationary=resid))
        ratios[w] = 1.e6*(amps[0]/amps[1]-1.)
    return rows,ratios


def endpoint(a,b,d,i):

    return a + (b-a)*i/(1<<d)


def cover(c, target, packets, labels, keep, area):
    a,b = c[area+'_a'],c[area+'_b']
    records = []
    queue = [(0,0,np.arange(len(labels)))]
    while queue:
        next_level = []
        for depth,index,active in queue:
            x,y = endpoint(a,b,depth,index),endpoint(a,b,depth,index+1)
            both = [k.solve(.5*(x+y),.5*(y-x)) for k in packets]
            accepted = np.zeros(len(active),bool)
            values = np.full((len(active),4),np.nan)
            diag = [0.,0.,0.,0.,0.,0.]
            if all(v is not None for v in both):
                mats = [controls(v[0],v[2],keep[active]) for v in both]
                good,values = quotient(*mats)
                diag = [v[k] for v in both for k in (2,3,4)]
                accepted = good & ((values[:,0]>0.) | (values[:,1]<0.))
            done = accepted | (depth==LIMIT)
            for i in np.flatnonzero(done):
                k = int(active[i])
                row = labels[k]
                vals = [float(v) if np.isfinite(v) else '' for v in values[i]]
                sign = int(values[i,0]>0.)-int(values[i,1]<0.)
                records.append(dict(P=c['P'],area=area,mask=k,depth=depth,index=index,a=x,b=y,
                                    low=vals[0],high=vals[1],rectangle_low=vals[2],rectangle_high=vals[3],
                                    direction=sign,P_error=diag[0],P_gamma=diag[1],P_schur=diag[2],
                                    Q_error=diag[3],Q_gamma=diag[4],Q_schur=diag[5]))
            missing = active[~done]
            if len(missing):
                next_level.extend((depth+1, 2*index+r, missing) for r in range(2))
        queue=next_level
    return records


def block(data, conditions, n, t, folder, subset=None):

    folder.mkdir(parents=True)
    cases = [v for k,v in sorted(conditions.items())if (v[0]['n'],v[0]['micro'])==(n,t)
             and (subset is None or k in subset)]
    with tempfile.TemporaryDirectory(dir=folder)as tmp:
        _, rotor, _ = systems(data,Path(tmp),n,t,LEVELS)
        base = {(i,om):rebuild_basis(rotor.system[i][om])for i in (0,1)for om in SPEEDS}
    cells, raw, keys = [], [], []
    for c, target in cases:
        labels, keep = selections(n,c['H'])
        pair = [(change_order(base[i,c['speed']],c['H']),rotor.sets[i])for i in (0,1)]
        packets = [Packet(y,p,c['k_kNm'],c['d_kNsm'],c['sector']-1,degree=9,phases=256)
                   for y,p in pair]
        station,truth = direct(c,pair,keep)
        raw.extend(station)
        keys.append(c)
        for area in AREAS:
            rows = cover(c,target,packets,labels,keep,area)
            verify_cells(c, target, labels, area, rows, truth)
            cells.extend(rows)
    write(folder/'conditions.csv',keys)
    write(folder/'cells.csv',cells)
    write(folder/'points.csv',raw)
    print('Carrier bands',n,t,'settings',len(keys),'terminal comparisons',len(cells),flush=True)

def verify_cells(c, target, labels, area, rows, truth):
    by_key = {k:[]for k in range(len(labels))}
    for r in rows:
        require((r['P'],r['area'])==(c['P'],area),'Cell attribution')
        by_key[int(r['mask'])].append(r)
    output=[]
    for k, label in enumerate(labels):
        start, end=c[area+'_a'],c[area+'_b']
        local=sorted(by_key[k],key=lambda r:float(r['a']))
        first, free, group = target[label]
        counter, uncertain, rectangle, minmax = 0,0,0,[]
        drift, direct_margin = 0.,np.inf
        previous=start
        for r in local:
            a,b = float(r['a']),float(r['b'])
            d,i=int(r['depth']),int(r['index'])
            require(0<=d<=LIMIT and 0<=i<(1<<d) and
                    previous==a==endpoint(start,end,d,i)<b==endpoint(start,end,d,i+1),
                    'Noncontiguous sector')
            previous=b
            signed=int(r['direction'])
            if r['low']=='':
                require(d==LIMIT and signed==0 and all(r[key]=='' for key in
                        ('high','rectangle_low','rectangle_high')),'Unbounded record')
                uncertain+=1
                continue
            l,u,l0,u0=[float(r[v])for v in ('low','high','rectangle_low','rectangle_high')]
            require(-1.e6<l0<=l<=u<=u0 and np.isfinite(u0) and
                    signed==(int(l>0)-int(u<0)) and (signed or d==LIMIT),'Common ratio record')
            require(all(0<=float(r[q+'_gamma'])<.95 and float(r[q+'_error'])>=0
                        and float(r[q+'_schur'])>0 for q in ('P','Q')),'Local inverse conditions')
            minmax.append((l,u,l0,u0))
            uncertain+=int(signed==0)
            counter+=int(first*signed<0)
            rectangle+=int(l0<=0.<=u0)
            for w,v in truth.items():
                if a<=w<=b:
                    value = float(v[k])
                    drift=max(drift,l-value,value-u)
                    direct_margin=min(direct_margin,first*value)
        require(previous==end,'Frequency interval missing')
        require(drift<=7.e-5,'Independent ratio outside bounds in ppm')
        require(first*truth[c['midpoint']][k]>0.,'Contradiction at the nominated carrier')
        if minmax and len(minmax)==len(local):
            lo,hi,rlo,rhi = [f(v)for f,v in zip((min,max,min,max),zip(*minmax),strict=True)]
        else:
            lo,hi,rlo,rhi = ('',)*4
        status='reversal' if counter else 'open' if uncertain else 'consistent'
        changed = first!=free
        output.append(dict(P=c['P'],Q=c['Q'],channel=c['channel'],command=c['command'],
                           micro=c['micro'],n=c['n'],H=c['H'],sample=group,area=area,mask=k,
                           selection=order_tag(*label),fixed=first,free=free,changed=int(changed),
                           a=start,b=end,low=lo,high=hi,rectangle_low=rlo,rectangle_high=rhi,
                           leaves=len(local),max_depth=max(int(r['depth'])for r in local),
                           opposite=counter,unresolved=uncertain,rectangle_open=rectangle,
                           status=status,min_signed_direct_ppm=direct_margin if np.isfinite(direct_margin) else '',
                           direct_miss_ppm=drift))
    return output

