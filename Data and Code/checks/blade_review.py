import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import itertools
from pathlib import Path
import re
import tempfile

import numpy as np
from numpy.linalg import norm
from blade_solver import ensure, solve_physical, unit

CODE = Path(__file__).resolve().parents[1]
TOL = 1.e-9
ORDER = (0, 1, -1)


def read(file):
    with file.open(encoding='utf-8-sig',newline='') as s:
        d=list(csv.DictReader(s))
    ensure(d and all(None not in r and None not in r.values() for r in d),file)
    return d


def write(file, seq):
    ensure(len(seq)>0,file)
    with file.open('x',encoding='utf-8',newline='') as s:
        writer=csv.DictWriter(s,list(seq[0]),lineterminator='\n')
        writer.writeheader()
        writer.writerows(seq)


def phase(z):

    H=z.shape[-1]//2
    n=np.arange(-H,H+1)
    scale=np.abs(z) @ (n*n)
    for exponent in range(12,20):
        length=1<<exponent

        lower=abs(np.fft.ifft(z,n=length,axis=-1,norm='forward')).max(axis=-1)
        upper=lower+0.5*(np.pi/length)**2*scale
        if np.all(upper-lower<1.e-10*lower):
            return lower,upper,length
    raise ArithmeticError('Angular envelope did not close')


def select(z, text):
    if text=='complete':return z
    H=z.shape[-1]//2
    available=list(range(-H,H+1))
    if text=='carrier':chosen=[0]
    else:
        t=re.fullmatch(r'(add|drop)\(([+-]\d+)(?:,([+-]\d+))?\)',text)
        ensure(t,('Order selection',text))
        old=[int(t[2])]+([] if t[3] is None else [int(t[3])])
        ensure(0 not in old and len(old)==len(set(old)) and set(old)<=set(available),text)
        chosen=[0,*old] if t[1]=='add' else [n for n in available if n not in old]
    return z*np.array([n in chosen for n in available])


def loader(root):
    bulk=root/'demand/primary'
    settings=read(bulk/'settings.csv')
    desc={r['id']:r for r in settings}
    peaks={(r['id'],float(r['omega'])):r for r in read(bulk/'peaks.csv')}
    sites=read(root/'endpoint_checks/site_checks.csv')
    keys={(r[r['route']],float(r['omega']))for r in sites}
    comparisons=read(root/'endpoint_checks/contrasts.csv')
    allkeys=set(peaks)|keys
    ensure((len(settings),len(desc),len(peaks),len(sites),len(keys),len(comparisons),len(allkeys))==
           (882,882,2646,508,508,2846,3145),'Coverage of peak locations and direct checks')
    ensure({k for k,w in allkeys}==desc.keys(),'Missing inputs')
    ensure({(a[r],float(a['omega']))for a in comparisons for r in ['P','Q']}==keys,'Crossed locations')
    return desc,peaks,keys,comparisons


def locate(model,coeff,key,w,inputs,check):
    from demand_scan import change_order
    from demand_direct import solve_one
    r=inputs[key]
    H,index,speed=int(r['H']),int(r['receiver']),float(r['Omega'])
    sector=int(r['sector'])-1
    k,d=float(r['k_kNm']),float(r['d_kNsm'])
    y=change_order(model.system[index][speed],H)
    p=model.sets[index]
    z,method,steps,err=solve_physical(y,p,p.mi*coeff,1000*k,1000*d,sector,w)
    if check is None:


        ref=solve_one(y,p,k,d,sector,w)[0]
    else:
        ensure(set(check)==set(range(-H,H+1)),'Incomplete stored spectrum')
        ref=np.array([check[m] for m in range(-H,H+1)]).T


    angle=2.*np.pi*np.arange(3)/3.
    powers=np.arange(-H,H+1)+ORDER[sector]
    expected=ref[:,None,:]*np.exp(1j*np.outer(angle,powers))[None,:,:]
    expected[0]/=np.sqrt(3.)
    rel=norm(z-expected,axis=-1)/norm(expected,axis=-1)
    ensure(np.isfinite(rel).all() and np.max(rel)<TOL,(key,w,'Complex spectra',rel))
    ensure(max(err)<TOL,(key,w,'Uncondensed residuals',err))
    item=dict(id=key,omega=w,sector=sector+1,method=method,iterations=steps,
              beam_error=err[0],terminal_error=err[1],tower_error=err[2],
              tip_difference=max(rel[0]),force_difference=max(rel[1]),travel_difference=max(rel[2]))
    return item,z


def peak_check(c,z):
    tip=norm(z[0])
    lower,upper,count=phase(z[1:])
    rel=abs(tip/float(c['tip'])-1.)
    item=dict(id=c['id'],quantity=c['quantity'],omega=c['omega'],tip=tip,
              tip_relative=rel,angle_count=count)
    ensure(rel<TOL,('Tip comparison',c['id'],rel))
    for j,name in enumerate(('elastic','stroke')):
        a,b=lower[j],upper[j]
        lo,hi=float(c[name+'_lo']),float(c[name+'_hi'])

        distance=max(0.,max(a)-hi,lo-min(b))/lo
        ensure(distance<TOL,(c['id'],name,'Phase comparison',distance))
        item.update({name+'_min':min(a),name+'_max':max(b),name+'_gap':distance})
    return item


def crossed_check(c,value):
    omega=float(c['omega'])
    spectra=np.array([value[c[i],omega]for i in ('P','Q')])
    a,b,angle=phase(select(spectra,c['selection']))
    low=(a[0]/b[1]-1.)*1.e6
    high=(b[0]/a[1]-1.)*1.e6
    sign=int(c['sign'])
    ensure(sign in (-1,1) and min(sign*low)>0 and min(sign*high)>0,
           (c['P'],omega,c['selection'],'Ordering not resolved'))
    gap=max(0.,max(low)-float(c['upper_ppm']),float(c['lower_ppm'])-min(high))
    ensure(gap<1.e6*TOL,(c['P'],omega,'No overlap',gap))
    item={k:c[k] for k in ('P','Q','omega','selection','diagnostic','station')}
    item.update(min_ppm=min(low),max_ppm=max(high),sign=sign,gap_ppm=gap,angle_count=angle)
    return item


def subset(task):
    from demand_scan import systems
    source,data,work,n,t,pilot=task
    desc,peaks,extra,raw=loader(source)
    def selected(key):
        v=desc[key]
        return (int(v['n']),int(v['micro']))==(n,t) and (not pilot or int(v['H'])==6)
    ref=defaultdict(dict)
    for r in read(source/'demand/primary/spectra.csv'):
        if selected(r['id']):
            a=ref[(r['id'],float(r['omega']))]
            q=int(r['order'])
            ensure(q not in a,'Repeated coefficient')
            a[q]=[complex(float(r[x+'_re']),float(r[x+'_im']))for x in ('tip','force','stroke')]
    ensure(set(ref)=={x for x in peaks if selected(x[0])},'Missing reference spectrum')
    with tempfile.TemporaryDirectory(dir=work)as loc:
        _,model,rv=systems(data,Path(loc),n,t,(6,8,10))
    cases,values,pairs=[],[],[]
    travel={}
    for key,w in sorted(set(ref)|{i for i in extra if selected(i[0])}):
        a,z=locate(model,rv,key,w,desc,ref.get((key,w)))
        a['stored_peak']=int((key,w) in peaks)
        a['crossed_site']=int((key,w) in extra)
        if a['stored_peak']:
            values.append(peak_check(peaks[key,w],z))
        if a['crossed_site']:
            travel[key,w]=z[2]
        cases.append(a)
    for c in raw:
        if selected(c['P']):
            pairs.append(crossed_check(c,travel))
    print('Beam elements',n,'initial microstrain',t,'physical solutions',len(cases),
          'band witnesses',len(values),'crossed comparisons',len(pairs),flush=True)
    return cases,values,pairs


def build(source,data,target,workers,pilot):
    target.mkdir(parents=True)
    seq=[(384,100)] if pilot else list(itertools.product((384,576,768),(100,500)))
    tasks=[(source,data,target,n,t,pilot)for n,t in seq]
    if workers==1 or pilot:parts=[subset(t)for t in tasks]
    else:
        with ProcessPoolExecutor(max_workers=min(workers,len(tasks)))as pool:
            parts=list(pool.map(subset,tasks))
    for i,name in enumerate(['equations','witnesses','orderings']):
        seq=[r for part in parts for r in part[i]]
        write(target/(name+'.csv'),seq)
    audit(source,target,pilot)


def audit(source,folder,pilot=False):
    names={'equations.csv','witnesses.csv','orderings.csv'}
    ensure(folder.is_dir() and folder.resolve()==folder and {p.name for p in folder.iterdir()}==names and
           all(p.resolve()==p and p.is_file()for p in folder.iterdir()),'Physical record files')
    settings,peaks,sites,compare=loader(source)
    def include(key):
        row=settings[key]
        return not pilot or (row['n'],row['micro'],row['H'])==('384','100','6')
    eq=read(folder/'equations.csv')
    witness=read(folder/'witnesses.csv')
    paired=read(folder/'orderings.csv')
    edges=('beam_error','terminal_error','tower_error','tip_difference','force_difference','travel_difference')
    for rows,ref in [(eq,set(peaks)|sites),(witness,set(peaks))]:
        entries={(a['id'],float(a['omega']))for a in rows}
        ensure(len(entries)==len(rows) and entries=={k for k in ref if include(k[0])},'Physical coverage')
    for a in eq:
        k=a['id'],float(a['omega'])
        ensure(a['sector']==settings[a['id']]['sector'] and a['method'] in ('series','Krylov')
               and int(a['iterations'])>0,'Physical labels')
        ensure(all(0<=float(a[q])<TOL for q in edges),'Residual or output difference')
        ensure((int(a['stored_peak']),int(a['crossed_site']))==(int(k in peaks),int(k in sites)),'Use labels')
    for a in witness:
        r=peaks[a['id'],float(a['omega'])]
        ensure(a['quantity']==r['quantity'] and abs(float(a['tip'])/float(r['tip'])-1.)<TOL,'Tip witness')
        for q in ('elastic','stroke'):
            l,h=float(a[q+'_min']),float(a[q+'_max'])
            ensure(0<l<=h and 0<=float(a[q+'_gap'])<TOL and h/l-1.<TOL,'Blade response')
            ensure(l<=(1+TOL)*float(r[q+'_hi']) and h>=(1-TOL)*float(r[q+'_lo']),'Envelope agreement')
        ensure(0<=float(a['tip_relative'])<TOL,'Tip difference')
    def ident(r):
        return tuple(r[k] for k in ('P','Q','omega','selection','diagnostic','station'))
    desired={ident(v):v for v in compare if include(v['P'])}
    ensure(len(desired)==len(paired) and {ident(v)for v in paired}==set(desired),'Order coverage')
    for a in paired:
        r=desired[ident(a)]
        l,h=float(a['min_ppm']),float(a['max_ppm'])
        sign=int(r['sign'])
        ensure(a['sign']==r['sign'] and sign in (-1,1) and l<=h and sign*l>0 and sign*h>0,'Different ordering')
        ensure(0<=float(a['gap_ppm'])<TOL*1.e6 and l<=float(r['upper_ppm'])+TOL*1.e6
               and h>=float(r['lower_ppm'])-TOL*1.e6,'Crossed enclosure')
    for a in witness+paired:
        ensure(int(a['angle_count'])in {2**j for j in range(12,20)},'Angular grid')
    print('Physical coordinates',len(eq),'witnesses',len(witness),'reconstructions',len(paired),
          'largest equation residual or difference',max(float(x[q])for x in eq for q in edges),flush=True)


def execute():
    ap=argparse.ArgumentParser(description='Cross-check cyclic outputs against the direct three-blade assembly.')
    ap.add_argument('action',choices=['unit','pilot','audit','build','compare','replay'])
    ap.add_argument('--work',type=Path)
    ap.add_argument('--workers',type=int,default=2)
    args=ap.parse_args()
    if args.action=='unit':return unit()
    archive=CODE/'physical_blades'
    if args.action=='audit':
        unit()
        return audit(CODE,archive)
    if not args.work or args.workers<1:ap.error('Specify a workspace and a positive worker count')
    root=args.work.resolve()
    if root.is_relative_to(CODE) or CODE.is_relative_to(root):ap.error('Use an isolated workspace')
    folder=root/'physical_blades'
    source=CODE
    data=CODE/'numerical'
    if args.action in ('build','compare'):
        from validation import project
        source=root
        ensure((root/'run/results/rotors.csv').is_file(),'Expected a fresh beam calculation')
        if args.action=='build':data=project(root)
    if args.action!='compare':
        build(source,data,folder,args.workers,args.action=='pilot')
    else:
        audit(source,folder)
    if args.action in ('replay','compare'):
        for p in sorted(archive.glob('*.csv')):
            ensure(p.read_bytes()==(folder/p.name).read_bytes(),('Physical record differs',p.name))
        print('Three-blade records agree byte for byte',flush=True)


if __name__=='__main__':
    execute()

