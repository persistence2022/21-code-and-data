from pathlib import Path
import tempfile
from collections import defaultdict
import numpy as np
from demand_scan import systems
from demand_refine import rebuild_basis
from demand_direct import solve_one
from spectral_angles import require
from spectral_stationary import read
from spectral_order import order_tag
from frequency_conditions import all_inputs

EXAMPLE='576_8_500_joint_0_2_2'


def trace(data, source, work):

    c, lines = all_inputs(source)[EXAMPLE]
    rows=[r for r in read(work/'carrier/case_576_500/cells.csv')
          if r['area']=='hull' and r['P']==EXAMPLE and int(r['mask'])==24]
    require(lines['one',-2,0][:2]==(1,1),'Illustrated case')
    fine = read(work/'peak_position/case_576_500/locations.csv')
    ranges={i:next(v for v in fine if v['id']==c[i])for i in ('P','Q')}
    bounds = {i+'_'+k:float(v[k])for i,v in ranges.items()for k in ('first','last')}
    stations=sorted(set(np.linspace(c['hull_a'],c['hull_b'],129))|set(bounds.values())|
                    {c[k]for k in ('mean_a','mean_b','witness_P','midpoint','witness_Q')})
    with tempfile.TemporaryDirectory()as tmp:
        _,rotor,_=systems(data,Path(tmp),576,500,(8,))
    models=[rebuild_basis(rotor.system[i][c['speed']])for i in (0,1)]
    tab=[]
    for w in stations:
        record=dict(P=c['P'],Q=c['Q'],omega=w,midpoint=c['midpoint'],mean_a=c['mean_a'],
                    mean_b=c['mean_b'],**bounds)
        for i,key in enumerate(('P','Q')):
            y=models[i]
            sol,df,_,bal=solve_one(y,rotor.sets[i],c['k_kNm'],c['d_kNsm'],c['sector']-1,w)
            require(df<1.e-10 and bal<1.e-8,'Direct profile residual')
            terms=[abs(sol[2][y.orders==z][0]) for z in [0,-2]]
            record.update({key+'_carrier':terms[0],key+'_minus_two':terms[1],
                           key+'_travel':sum(terms),key+'_defect':df,key+'_equilibrium':bal})
        record['contrast_ppm']=1.e6*(record['P_travel']/record['Q_travel']-1.)
        local=[r for r in rows if float(r['a'])<=w<=float(r['b'])]
        require(local and all(float(r['low'])-7.e-5<=record['contrast_ppm']<=float(r['high'])+7.e-5
                              for r in local),'Profile exceeds enclosure')
        record.update(low=max(float(r['low'])for r in local),high=min(float(r['high'])for r in local))
        tab.append(record)
    require(len(tab)>=129, 'Illustration points')
    return tab


def quantiles(classified):
    table=[]
    for ch in ('C2','L3','U2','C1','C3','L1','L2','U1','U3'):
        g=[r for r in classified if r['area']=='mean' and r['channel']==ch]
        for method,tag in (('matched',''),('separate','rectangle_')):
            v=[float(t[tag+'low']) if int(t['fixed'])==1 else -float(t[tag+'high']) for t in g]
            z=np.quantile(v,[0.,.25,.5,.75,1.],method='linear')
            table.append(dict(channel=ch,method=method,number=len(v),not_decided=sum(x<=0 for x in v),
                              minimum=z[0],q1=z[1],median=z[2],q3=z[3],maximum=z[4]))
    return table


def switch(source, classified):

    base=read(source/'spectral/comparison.csv')
    grid=read(source/'common_orders/paired.csv')
    ref={(r['P'],order_tag(r['method'],int(r['n1']),int(r['n2']))):r for r in base}
    second={(r['P'],r['key']):r for r in grid}
    intervals={}
    for folder in ('spectral/strain*','common_orders/grid_*'):
        for file in sorted(source.glob(folder+'/peaks.csv')):
            for r in read(file):
                k=(r['id'],order_tag(r['method'],int(r['n1']),int(r['n2'])))
                data=(float(r['first']),float(r['last']))
                if k in intervals:require(data==intervals[k],'Repeated peak intervals')
                intervals[k]=data
    tab=[]
    for v in classified:
        if v['area']!='hull' or v['changed']!='1':continue
        k=(v['P'],v['selection'])
        p,q=(intervals[v[t],v['selection']]for t in ('P','Q'))
        require(v['status']=='consistent' and v['channel']=='U2' and p[0]>7.1 and q[1]<6.9
                and int(v['fixed'])==-1 and int(v['free'])==1,'Pattern of separate peaks')
        source_row,tag=(ref[k],'free_ppm_') if k in ref else (second[k],'free_')
        row={s:v[s] for s in ('P','Q','micro','n','H','command','selection','sample')}
        row.update(common_low=float(v['low']),common_high=float(v['high']),
                   free_low=float(source_row[tag+'lo']),free_high=float(source_row[tag+'hi']),
                   P_first=p[0],P_last=p[1],Q_first=q[0],Q_last=q[1])
        require(row['common_high']<0<row['free_low'],'Sign test')
        tab.append(row)
    return tab


def separation(work):

    keys=read(work/'peak_position/between.csv')
    cells=defaultdict(list)
    for path in sorted((work/'carrier').glob('case_*/cells.csv')):
        for row in read(path):
            if row['area']=='hull' and int(row['direction'])!=1:
                cells[row['P'],row['mask']].append(row)
    out=[]
    for r in keys:
        if r['old']!='reversal':continue
        cont=cells[r['P'],r['mask']]
        end=max(float(a['b'])for a in cont)
        first=float(r['outer_a'])
        require(r['status']=='consistent' and float(r['lower'])>0 and r['fixed']=='1' and first>end,
                'Peak zone intersects a nonpositive or uncertain band')
        item={s:r[s]for s in ('P','Q','micro','n','H','command','selection','sample')}
        item.update(cap=end,first=first,gap=first-end,intervening_low=float(r['lower']),
                    intervening_high=float(r['upper']))
        out.append(item)
    return out


def derive(source, work):
    rows=read(work/'carrier/classified.csv')
    m=quantiles(rows)
    u=switch(source,rows)
    l=separation(work)
    require(len(m)==18 and len(u)==len(l)==188,'Selection and peak counts')
    require(sum(r['not_decided']for r in m if r['method']=='matched')==0,'Indeterminate means')
    print('Separate intervals include equality',sum(r['not_decided']for r in m if r['method']=='separate'),
          'changes between peak rules',len(u),'changes external to the refined peak span',len(l),flush=True)
    return dict(margins=m,branches=u,distance=l)


def verify_curve(result, work):
    tab = read(result/'profile.csv')
    cells = [r for r in read(work/'carrier/case_576_500/cells.csv')
             if r['P']==EXAMPLE and r['area']=='hull' and int(r['mask'])==24]
    require(len(tab)>=129 and len(cells)>0,'Full response example')
    s=np.asarray([float(v['omega'])for v in tab])
    require(np.all(np.diff(s)>0.) and s[0]==min(float(r['a'])for r in cells)
            and s[-1]==max(float(r['b'])for r in cells),'Trace endpoints')
    for v in tab:
        for k in ('P','Q'):
            require(float(v[k+'_travel'])==float(v[k+'_carrier'])+float(v[k+'_minus_two'])
                    and 0<=float(v[k+'_defect'])<1.e-10 and 0<=float(v[k+'_equilibrium'])<1.e-8,
                    'Two-order response')
        w=float(v['omega'])
        val=1.e6*(float(v['P_travel'])/float(v['Q_travel'])-1.)
        local=[r for r in cells if float(r['a'])<=w<=float(r['b'])]
        require(local and val==float(v['contrast_ppm']) and
                max(float(r['low'])for r in local)==float(v['low'])<=val+7.e-5 and
                min(float(r['high'])for r in local)==float(v['high'])>=val-7.e-5,'Profile and cell mismatch')


def main():
    import argparse
    from demand_scan import BASE, sha
    from spectral_stationary import write
    from spectral_run import equal_files
    p=argparse.ArgumentParser(description='Display data for carrier choice and separation of the peak locations.')
    p.add_argument('mode',choices=['audit','compare','build','replay','calculate'])
    p.add_argument('--work',type=Path)
    p.add_argument('--workers',type=int,default=1)
    args=p.parse_args()
    ref=BASE.parent/'carrier_readings'
    if args.mode=='audit':
        w,data,source=BASE.parent,BASE,BASE.parent
    else:
        require(args.work and args.work.resolve()==args.work.absolute(),'Work path')
        w=args.work.resolve()
        require(not w.is_relative_to(BASE.parent)and not BASE.parent.is_relative_to(w),'Isolated work')
        if args.mode in ('build','compare'):
            from validation import project
            data,source=project(w),w
        else:
            data,source=BASE,BASE.parent
    require(all((w/p).resolve()==w/p and (w/p).is_dir()for p in ('carrier','peak_position')),
            'Missing frequency records')
    tab=derive(source,w)
    result=w/'carrier_readings'
    require(result.resolve()==result,'Redirected output')
    if args.mode in ('build','replay','calculate'):
        require(not result.exists(),'Use a fresh folder for the displayed quantities')
        with tempfile.TemporaryDirectory(dir=w)as tmp:
            dest=Path(tmp)/'display'
            dest.mkdir()
            for name,rows in tab.items():
                write(dest/(name+'.csv'),rows)
            write(dest/'profile.csv',trace(data,source,w))
            verify_curve(dest,w)
            dest.rename(result)
    else:
        verify_curve(result,w)
        with tempfile.TemporaryDirectory()as tmp:
            for name,rows in tab.items():
                path=Path(tmp)/(name+'.csv')
                write(path,rows)
                require(sha(path)==sha(result/path.name),'Changed carrier display data')
    if args.mode in ('replay','compare'):equal_files(ref,result)


if __name__=='__main__':
    main()

