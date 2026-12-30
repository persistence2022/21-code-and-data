from pathlib import Path
import csv,math,sys,tempfile
from collections import Counter,defaultdict
import numpy as np
from numpy.linalg import norm
from demand_scan import (read,emit,sha,need,NAMES,LABELS,ANCHORS,settings,BASE)
from demand_summary import (unique,group,interval,interval_report,plan,overlap)
from demand_test import unit
from demand_local import WIDTH
from demand_exchange import cross

def same(x,y,tol=2.e-10):
    return abs(float(x)-float(y))<=tol*max(abs(float(x)),abs(float(y)),1.e-40)

def span(x,n=''):return interval(x,n+'_lo',n+'_hi')if n else interval(x)
def centre(x):return (.5*(float(x['a'])+float(x['b'])))

def validate_cover(directory,d,refined):
    file=directory/('fine_tiles.csv'if refined else 'leaves.csv')
    peaks=read(directory/('fine_peaks.csv'if refined else 'channels.csv'))
    idx=unique(peaks,lambda r:(r['id'],r['quantity']))
    need(len(idx)==len(d)*7,'Unexpected number of outputs')
    global_floor=defaultdict(float)
    key=lambda code:tuple(d[code][t]for t in ('case','command','receiver'))
    for (code,quantity),v in idx.items():
        if quantity=='tip':global_floor[key(code)]=max(global_floor[key(code)],float(v['lower']))
    candidates=set()
    bestgap=0.
    maxgamma=0.
    minmargin=1.
    counts=0
    seen=set()
    anchors={}
    with file.open(encoding='utf-8-sig',newline='')as h:
        from itertools import groupby
        for code,case in groupby(csv.DictReader(h),key=lambda x:x['id']):
            need(code not in seen and code in d,('Channel partition',code))
            seen.add(code)
            leaves=list(case)
            counts+=len(leaves)
            last=5.
            for s in leaves:
                a,b=float(s['a']),float(s['b'])
                depth=int(s['level'if refined else 'depth'])
                need(a==last and b-a==math.ldexp(.25,-depth),'Carrier gap or overlaps')
                last=b
                g,margin=float(s['gamma']),float(s['margin'])
                need(0.<=g<.95 and 0.<margin<=1.,'Inverse conditions')
                maxgamma=max(maxgamma,g)
                minmargin=min(minmargin,margin)
                if float(s['tip_high'])>=global_floor[key(code)]:
                    candidates.add((code,a,b))
                anchors[code,centre(s)]=s
            need(last==9. and len(leaves)==int(idx[code,'tip']['cells'if refined else 'leaves']),'Band edge')
            if not refined:need(int(d[code]['leaves'])==len(leaves),'Leaf quantity differs')
            for q in NAMES:
                r=idx[code,q]
                vals=[interval(x,q+'_low',q+'_high')for x in leaves]
                l,u=interval(r)
                j=max(range(len(vals)),key=lambda i:vals[i][0])
                need(l==vals[j][0] and u==max(v[1]for v in vals),'Peak enclosure')
                need(float(r['frequency'])==centre(leaves[j]),'Peak witness offset')
                tolerance=float(r['tolerance'] if refined else d[code]['max_rel_gap'])
                need(u/l-1<=tolerance+1e-12 and tolerance<=1e-5,'Carrier tolerance')
                bestgap=max(bestgap,u/l-1)
                opt=[i for i,v in enumerate(vals)if v[1]>=l]
                need(float(r['first'])==float(leaves[opt[0]]['a']) and
                     float(r['last'])==float(leaves[opt[-1]]['b']),'Eligible carrier range')
                if not refined:
                    runs=1+sum(b!=a+1 for a,b in zip(opt,opt[1:]))
                    need(len(opt)==int(r['possible_count'])and runs==int(r['disjoint_runs']),'Eligible components')
    need(set(d)==seen,'Channel missing')
    for row in read(directory/('eligible.csv'if refined else 'peaks.csv')):
        code=row['id']
        if refined:
            k=(code,float(row['a']),float(row['b']))
            need(k in candidates,'Extra eligible tile')
            candidates.remove(k)
            cell=anchors[code,centre(row)]
            need(float(row['tip_floor'])==global_floor[key(code)] and
                 float(row['tip_cap'])==float(cell['tip_high']),'Eligible threshold')
            for v in ('elastic','stroke'):
                a,b=interval(row,v+'_min',v+'_max')
                need(a<=float(cell[v+'_low']) and b==float(cell[v+'_high']),'Cell response limits')
        else:
            f=float(row['omega'])
            cell=anchors[code,f]
            need(f==float(idx[code,row['quantity']]['frequency']),'Verification frequency')
            for v in ['tip','elastic','stroke']:
                x0,x1=interval(cell,v+'_low',v+'_high')
                y0,y1=span(row,v)if v!='tip'else (float(row['tip']),)*2
                need(x0<=y1*(1+5e-10)and y0<=x1*(1+5e-10),'Full solution and projection do not intersect')
                k='force' if v=='elastic'else v
                need(float(row['error_'+k])<=float(row['bound_'+k])+y1*5e-10,'Projection deviation')
    if refined:need(not candidates,'Omitted potential tip maxima')
    return counts,bestgap,maxgamma,minmargin

def validate_local(root,d):
    eligible=read(root/'refined/eligible.csv')
    rows=read(root/'tip/local_tiles.csv')
    key=lambda r:tuple(d[r['id']][k]for k in ('case','command','receiver'))
    m=group(eligible,key)
    n=group(rows,key)
    need(set(m)==set(n) and len(n)==98,'Tip coverage')
    survivors=0
    terminals=0
    max_width=0.
    for k,incoming in m.items():
        outgoing=n[k]
        best=max(float(x['tip_lo'])for x in outgoing)
        need(any(int(x['possible'])for x in outgoing),'Tip missed')
        tree=unique(outgoing,lambda y:(y['id'],float(y['a']),float(y['b'])))
        total=set((z['id'],float(z['a']),float(z['b']))for z in incoming)
        for (code,a,b),node in tree.items():
            if int(node['subdivided']):
                mid=.5*(a+b)
                total.update(((code,a,mid),(code,mid,b)))
        need(set(tree)==total,'Local subdivision ancestry')
        for x in outgoing:
            need(float(x['best_center'])==best and int(x['possible'])==int(not int(x['subdivided']) and float(x['tip_hi'])>=best),
                 'Tip eligibility')
            need(0.<float(x['margin'])<=1. and 0<=float(x['gamma'])<.95,'Local inverse')
            span(x,'tip')
            if int(x['possible']):
                survivors+=1
                max_width=max(max_width,float(x['b'])-float(x['a']))
        pending=[x for x in outgoing if not int(x['subdivided'])]
        terminals+=len(pending)
        for main in incoming:
            last,end=float(main['a']),float(main['b'])
            cells=sorted([r for r in pending if main['id']==r['id'] and
                         last<=float(r['a'])<float(r['b'])<=end],key=lambda r:float(r['a']))
            for x in cells:
                need(last==float(x['a']),'Missing frequency in local refinement')
                last=float(x['b'])
                for name in ('elastic','stroke'):
                    need(overlap(interval(main,name+'_min',name+'_max'),interval(x,name+'_min',name+'_max')),
                         'Disjoint cell values')
                pending.remove(x)
            need(last==end,'Incomplete refinement')
        need(not pending and best<=max(float(r['tip_cap'])for r in incoming)*(1+1e-10) and
             max(float(r['tip_hi'])for r in outgoing)>=float(incoming[0]['tip_floor'])*(1-1e-10),'Local coverage mismatch')
    need(max_width<=WIDTH,'Local width')
    return terminals,survivors,max_width,len(rows)-terminals

def coefficient_check(primary,fine,crossed,d):
    models=unique(read(primary/'models.csv'),lambda r:tuple(r[k]for k in ('n','micro','receiver')))
    need(len(models)==12 and all(float(x['min_stiffness'])>0. and
         max(float(x[k])for k in ['match_error','static_defect'])<1.e-9 for x in models.values()),'Balance')
    largest=0.
    total=0
    def verify(items,row,has_tip=True):
        nonlocal largest,total
        i=items[0]['id']
        p=d[i];s=models[p['n'],p['micro'],p['receiver']]
        H=int(p['H'])
        w=float(row['omega'])
        m=np.array([int(u['order'])for u in items])
        need(np.array_equal(m,np.arange(-H,H+1))and all(w==float(u['omega'])for u in items),'Spectrum indexing')
        nu=w+float(p['Omega'])*m
        kc,mc,mi=[float(s[t])for t in ('kc_Nm','mc_kg','mi_kg')]
        z=(1000.*(float(p['k_kNm'])+1j*float(p['d_kNsm'])*nu)-(mi+3.*mc)*nu**2)/(1.+mc*nu**2/kc)
        cv=lambda k:np.array([complex(float(u[k+'_re']),float(u[k+'_im'])) for u in items])
        if has_tip:need(same(norm(cv('tip')),row['tip']),'Tip norm')
        force,travel=cv('force'),cv('stroke')
        mismatch=norm(force-z*travel*1e-6)/norm(force)
        largest=max(largest,mismatch)
        total+=len(m)
        for series,q,qty in ((force,'elastic','force'),(travel,'stroke','stroke')):
            lo,hi=span(row,q)if has_tip else interval(row,q,q+'_hi')
            if not has_tip:
                need(same(abs(series[H]),row['centre_'+qty])and same(norm(series),row['energy_'+qty]),'Norm or carrier')

            f=np.zeros(16384,complex)
            f[m%len(f)]=series
            value=abs(np.fft.ifft(f,norm='forward')).max()
            extra=.5*(math.pi/len(f))**2*sum(abs(series)*m**2)
            cap=min(value+extra,sum(abs(series)))
            need(same(lo,value)and same(hi,cap) and norm(series)<=hi*(1+1e-11),'Phase or norm envelope')
        return force,travel
    check=group(read(primary/'peaks.csv'),lambda r:(r['id'],r['omega']))
    solutions=group(read(primary/'spectra.csv'),lambda r:(r['id'],r['omega']))
    need(set(check)==set(solutions)and len(unique(read(primary/'peaks.csv'),lambda r:(r['id'],r['quantity'])))==3*len(d),
         'Missing peak spectra')
    for key,items in solutions.items():
        verify(items,check[key][0])
        for row in check[key][1:]:
            need(all(row[k]==check[key][0][k]for k in ('tip','elastic_lo','elastic_hi','stroke_lo','stroke_hi')),'Repeated call')
    kfn=lambda r:(r['id'],r['basis'])
    wfix=unique(read(fine/'fixed_phase.csv'),kfn)
    xtab=group(read(crossed/'paired_spectra.csv'),kfn)
    independent=unique(read(crossed/'energy_check.csv'),kfn)
    need(set(wfix)==set(xtab)==set(independent)and len(xtab)==288,'Common solution set')
    ctrls={}
    for key,items in xtab.items():
        ctrls[key]=verify(items,wfix[key],False)
        need(float(independent[key]['omega'])==float(wfix[key]['omega']),'Field comparison carrier')
    connected=read(crossed/'crossed.csv')
    need(len(unique(connected,lambda r:(r['P'],r['basis'],r['quantity'])))==288,'Crossed spectra')
    for row in connected:
        a,b=(row[c]for c in ('P','Q'))
        u,v=d[a],d[b]
        need(u['receiver']=='0'and v['receiver']=='1' and all(u[k]==v[k]for k in
                  ('case','command','Omega','sector','k_kNm','d_kNsm')),'Pair alignment')
        k=row['basis']
        h=int(u['H'])
        q=('elastic','stroke').index(row['quantity'])
        x=np.stack([ctrls[a,k][q],ctrls[b,k][q]])
        need(all(float(wfix[j,k]['omega'])==float(row['omega'])for j in (a,b)),'Carrier changed')
        diff=cross(x,np.arange(-h,h+1))
        need(all(same(row[j],v,1e-8)or abs(float(row[j])-v)<5e-12 for j,v in diff.items()),'Crossed transform')
        u0=float(row['log_norm'])
        lo,hi=[sum(float(row[t+side])for t in ('log_magnitude_','log_phase_'))+u0 for side in ('lo','hi')]
        need(lo<=float(row['log_peak_lo'])+2e-12 and hi>=float(row['log_peak_hi'])-2e-12,'Log additivity')
    need(largest<2.e-10,'Constitutive relation')
    return len(solutions),total,largest

def match_inputs(data,root,d):
    prior=unique(read(root/'primary/sampled.csv'),lambda r:r['id'])
    need(set(prior)=={k for k,r in d.items()if int(r['archived_tip'])}and len(prior)==40,'Paired stations')
    for code,row in d.items():
        name=row['command']
        k='joint' if name=='reference' else name
        take=row['case'] if int(row['paired'])else f"n576_H8_T{row['micro']}"
        key=(1,2)if k=='retain'else (0,('P','Q','joint').index(k))
        source=[s for s in read(data/'balance_results'/take/'spring.csv') if s['receiver']==row['receiver'] and
                    (int(s['method']),int(s['owner']))==key]
        need(len(source)==1 and all(same(row[t],source[0][t],1e-13)for t in ('k_kNm','d_kNsm')),'Physical setting')
        if code in prior:
            s=source[0]
            x=prior[code]
            need(int(row['paired']) and (float(row['Omega']),row['sector'],float(x['omega']))==
                 (float(s['Omega']),s['sector'],float(s['omega']))and same(x['tip'],s['gain_um_per_N'],1.e-9),'Witness alignment')
            for metric,unit,source_name in (('elastic','N','spring'),('stroke','um','stroke')):
                left=interval(s,source_name+'_low_'+unit+'_per_N',source_name+'_high_'+unit+'_per_N')
                need(overlap(left,span(x,metric)),'Archived response')
    return len(prior)

def numerical_checks(root,data):
    root,data=Path(root).resolve(strict=True),Path(data).resolve(strict=True)
    primary,fine,local,exchange,evidence=[root/a for a in ('primary','refined','tip','exchange','evidence')]
    d=unique(read(primary/'settings.csv'),lambda r:r['id'])
    plan(d)
    anchors=match_inputs(data,root,d)
    p=validate_cover(primary,d,False)
    r=validate_cover(fine,d,True)
    t=validate_local(root,d)

    with tempfile.TemporaryDirectory()as tmp:
        new=Path(tmp)/'evidence'
        interval_report(primary,fine,exchange,local,new)
        need({f.name for f in new.glob('*.csv')}=={f.name for f in evidence.glob('*.csv')},'Summary inventory')
        for f in new.glob('*.csv'):
            need(sha(f)==sha(evidence/f.name),('Reconstructed summary',f.name))
        import demand_orders
        back=Path(tmp)/'orders'
        demand_orders.compute(exchange,back)
        for f in back.glob('*.csv'):need(sha(f)==sha(root/'orders'/f.name),'Output census reconstruction')
        order_checks=demand_orders.confirm(exchange,root/'orders')
        reference=Path(tmp)/'benchmarks.csv'
        emit(reference,unit())
        actual=read(primary/'benchmarks.csv')
        cases=read(reference)
        need(len(cases)==len(actual)==18 and all(all(x[k]==y[k] or
             (k!='test' and abs(float(x[k])-float(y[k]))<1.e-9*max(1.,abs(float(x[k]))))for k in x)
              for x,y in zip(actual,cases,strict=True)),'Unit tests')
    direct=read(primary/'solver_check.csv')
    times=read(root/'paired_cost.csv')
    infix=lambda x:(x['id'],float(x['omega']))
    bench=unique(direct,infix)
    timing=group(times,infix)
    need(len(timing)==148 and set(timing)==set(bench) and all(len(t)==2 and
          [(int(x['replicate']),x['first'])for x in t]==[(0,'port'),(1,'single')]for t in timing.values()),'Order-balanced timing')
    need(all(float(x[a])>0 and math.isfinite(float(x[a]))for x in times for a in ['port_s','single_s']),'Timing')
    def largest(rows,cols):return max(float(x[k])for x in rows for k in cols)
    tol1=largest(direct,('tip_rel','elastic_rel','stroke_rel'))
    tol2=largest(read(exchange/'energy_check.csv'),('tip_rel','force_rel','stroke_rel'))
    res=largest(read(exchange/'energy_check.csv'),['residual'])
    need(max(tol1,tol2)<1.e-8 and res<3.e-11,'Independent field solve')
    grid=group(read(exchange/'response_grid.csv'),lambda r:r['id'])
    tab=unique(read(fine/'fine_peaks.csv'),lambda r:(r['id'],r['quantity']))
    need(len(grid)==18,'Chart sweep')
    for code,items in grid.items():
        u=d[code]
        need((u['case'],u['command'])==('n576_H8_T500','retain'),'Chart conditions')
        expected=set(np.linspace(5.,9.,161))|{float(tab[code,v]['frequency'])for v in NAMES[:3]}
        need(len(items)==len(expected) and [float(x['omega'])for x in items]==sorted(expected),'Chart points')
        for t0,c0 in zip(NAMES[:3],['tip','elastic_lo','stroke_lo']):
            need(max(float(x[c0])for x in items)<=float(tab[code,t0]['upper'])*(1.+1.e-10),'Envelope violation')
    s=coefficient_check(primary,fine,exchange,d)
    return {'cyclic_cases':len(d),'witnesses':anchors,'primary_tiles':p[0],'primary_relative_gap':p[1],
            'primary_contraction':p[2],'primary_separation':p[3],'refined_tiles':r[0],'refined_relative_gap':r[1],
            'refined_contraction':r[2],'refined_separation':r[3],'subdivisions':t[3],'local_tiles':t[0],'eligible':t[1],'maximum_width':t[2],
            'spectrum_stations':s[0],'spectral_rows':s[1],'terminal_balance':s[2],'profile_pairs':len(times),
            'port_relative_error':tol1,'energy_relative_error':tol2,'energy_residual':res,'fourier_checks':order_checks}

def check(root,data=BASE):
    results=numerical_checks(root,data)
    for name,v in results.items():print(name,v,flush=True)
    return results

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Independent reconstruction of evidence from tile, coefficient and input records.')
    p.add_argument('root',type=Path)
    p.add_argument('--data',type=Path,default=BASE)
    a=p.parse_args()
    check(a.root,a.data)

