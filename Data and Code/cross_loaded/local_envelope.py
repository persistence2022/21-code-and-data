import csv, math
from itertools import product
from pathlib import Path
from collections import defaultdict

def load(file):
    with file.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))

def save(folder,key,rows):
    with (folder/(key+'.csv')).open('w',encoding='utf8',newline='')as f:
        w=csv.DictWriter(f,list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def require(test,message):
    if not test:raise ValueError(message)

def index(rows,keys):
    result=defaultdict(list)
    for row in rows:result[tuple(row[k]for k in keys)].append(row)
    return result

def coverage(data):
    data.sort(key=lambda v:float(v['left']))
    require(float(data[0]['left'])==5 and float(data[-1]['right'])==9,'Carrier endpoints')
    require(all(float(x['left'])<float(x['right']) and 0<=float(x['gamma'])<.95 and float(x['schur'])>0 for x in data),'Carrier intervals')
    require(all(float(x['right'])==float(y['left']) for x,y in zip(data,data[1:])),'Frequency continuity')
    return data

def envelope(source,dest):
    tags=('path','Omega')
    vr=index(load(source/'frequency.csv'),(*tags,'family','corner'))
    rr=index(load(source/'interpolation.csv'),(*tags,'sector'))
    old=load(source/'bounds.csv')
    groups=index(old,(*tags,'family','quantity'))
    details=[]
    bounds=[]
    for path,om,family in product('PQ',('0.75','1.0','1.27'),('sector','combined')):
        segments=[coverage(vr[path,om,family,str(v)])for v in range(16)]
        rems=[coverage(rr[path,om,k])for k in 'CLU']
        covers=segments+rems
        brk=sorted({5.}|{float(r['right'])for g in covers for r in g})
        pos=[0]*len(covers)
        part=[]
        for l,r in zip(brk,brk[1:]):
            here=[]
            for j,seq in enumerate(covers):
                while float(seq[pos[j]]['right'])<=l:pos[j]+=1
                block=seq[pos[j]]
                require(float(block['left'])<=l<r<=float(block['right']),'Common subdivision')
                here.append(block)
            row=dict(path=path,Omega=om,family=family,left=l,right=r)
            for q,name in [('elastic','force'),('stroke','stroke')]:
                vertex=max(float(x[name+'_high'])for x in here[:16])
                gaps=[float(x[q+'_gap'])for x in here[16:]]
                margin=max(gaps)if family=='sector'else math.hypot(*gaps)
                row.update({q+'_vertex':vertex,q+'_gap':margin,q+'_upper':vertex+margin})
            part.append(row)
        details.extend(part)
        for q in ('elastic','stroke'):
            orig,=groups[path,om,family,q]
            best=max(part,key=lambda r:r[q+'_upper'])
            lower=float(orig['lower'])
            upper=best[q+'_upper']
            crude=float(orig['upper'])
            require(lower<=upper<=crude+1.e-10,'Envelope nesting')
            bounds.append(dict(path=path,Omega=om,family=family,quantity=q,lower=lower,upper=upper,
                separate_upper=crude,left=best['left'],right=best['right'],vertex=best[q+'_vertex'],remainder=best[q+'_gap']))
    totals=[]
    for fam in ('sector','combined'):
        rec=dict(family=fam)
        for q in ('elastic','stroke'):
            a=[r for r in bounds if r['family']==fam and r['quantity']==q]
            lead=max(a,key=lambda r:r['lower'])
            for k in ('path','Omega','lower'):rec[q+'_'+k]=lead[k]
            rec[q+'_upper']=max(r['upper']for r in a)
            rec[q+'_lead']=lead['lower']-max(r['upper']for r in a if r!=lead)
        for s,t in [('lower','upper'),('upper','lower')]:
            rec['input_N_'+s]=min(18000/rec['elastic_'+t],5000/rec['stroke_'+t])
            rec['switch_MNm_'+s]=rec['elastic_'+s]/rec['stroke_'+t]
        q=624.4 if fam=='sector'else 374.6
        rec.update(probe_N=q,force_ceiling_N=q*rec['elastic_upper'],travel_ceiling_mm=q*rec['stroke_upper']/1000,
                   tension_floor_N=131946.8914507713-q*rec['elastic_upper'])
        totals.append(rec)
    dest.mkdir(exist_ok=True,parents=True)
    for key,rows in [('local_partition',details),('local_bounds',bounds),('local_limits',totals)]:
        save(dest,key,rows)
    for row in totals:print(row,flush=True)
    return totals

