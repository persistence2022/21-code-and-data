from pathlib import Path
import argparse
import csv
from itertools import product
import math
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from numpy.linalg import norm
from scipy.linalg import svdvals

HERE=Path(__file__).resolve().parent
DATA=HERE.parent
sys.path.insert(0,str(DATA/'operating'))
from port_basis import Band, N, load, systems, need
from coherent import envelope, witness, NPH
from demand_bound import op

SPEEDS=(0.75,1.00,1.27)
TARGET=5.e-7
LABELS=('elastic','stroke')
FAMILIES=('sector','combined')
LIMITS=np.array([18000.,5000.])
TENSION=131946.8914507713
HALF=25
CLIP=100-HALF
DELIVERY=1000
SCALE=1.e-6
CORNERS=list(product((-1,1),repeat=4))

def policy(file):
    data=load(file)
    m={a:np.array([[float(r['k']),float(r['d'])]for c in (-CLIP,CLIP)
                   for r in data if r['path']==a and float(r['c'])==c])for a in 'PQ'}
    need(len(data)==4 and all(z.shape==(2,2) and np.all(z>0)for z in m.values()),'Command table')
    return m

def delivered(commands,signs):
    centre,err,sk,sd=signs
    k,d=(commands[0]*(1-centre)+commands[1]*(1+centre))*.5
    return np.array([k*(1+sk*DELIVERY*SCALE),d*(1+sd*DELIVERY*SCALE),centre*CLIP+err*HALF])

def bounds(band,kc,w,h,radii):
    y=band.y
    s=band.s
    n=band.L
    mat,F,G=band.inverse(w,h)
    gamma=op(F)+op(G)
    if gamma>=.95:return
    margin,cross=y.estimate(w+h)
    reduced=margin-cross**2*op(mat)/(1-gamma)
    if reduced<=0:return
    dk,dd,dm=radii
    v=abs(s.v0+w)+h
    weights=np.sqrt(np.hypot(1000*dk+dm*v*v,1000*dd*v)/kc)
    B=np.zeros((s.dim,n))
    B[np.arange(n)*(y.m+1)+y.m,np.arange(n)]=weights
    rhs=np.column_stack((B,band.b,band.C[:,n:]))
    upper=np.array([max(weights),norm(band.b),*band.norms[1:]])
    X0=mat@rhs
    X=[X0,-F@X0]
    for _ in range(2,8):
        X.append(-F@X[-1]-G@X[-2])
    def sizes(U):
        return np.array([norm(q) for q in np.split(U,[n,n+1,2*n+1],axis=-1)])
    tail=(sizes(F@X[-1]+G@X[-2])+sizes(G@X[-1]))/(1-gamma)
    projected=np.zeros(4)
    residual=cross*tail
    for x in X:
        for j,block in enumerate(np.split(rhs.T@x[:,:n],[n,n+1,2*n+1],axis=0)):
            projected[j]+=svdvals(block,check_finite=False)[0]
        for q in range(3):
            residual+=h**q*sizes(s.err(x,w,q))
    a,b,zf,zu=projected+upper*tail[0]+residual[0]*residual/reduced
    if a>=1:return
    rem=2*np.sqrt(n)*a*b*np.array([zf,zu])/(1-a)
    return dict(gamma=gamma,schur=reduced,port=a,rhs=b,elastic_dual=zf,stroke_dual=zu,
                elastic_gap=rem[0],stroke_gap=rem[1])

def cover(y,p,rv,commands,j):
    x=np.array([delivered(commands,signs)for signs in CORNERS])
    k0,d0=commands.mean(axis=0)
    radii=abs(x-[k0,d0,0]).max(axis=0)
    radii[-1]*=rv*p.mi*SCALE
    band=Band(y,p,k0,d0,j)
    todo=[(i,0)for i in range(16)]
    rows=[]
    while todo:
        i,l=todo.pop()
        h=math.ldexp(.125,-l)
        w=5.+(2*i+1)*h
        z=bounds(band,p.kc,w,h,radii)
        if z is not None and ((h<=.03125) or (z['elastic_gap']<=.003 and z['stroke_gap']<=.0007)):
            rows.append(dict(sector='CLU'[j],left=w-h,right=w+h,**z))
        else:
            need(l<15,('Interpolation remainder',w,z))
            todo.extend([(2*i,l+1),(2*i+1,l+1)])
    rows.sort(key=lambda t:t['left'])
    need(rows[0]['left']==5. and rows[-1]['right']==9. and
         all(l['right']==r['left']for l,r in zip(rows,rows[1:])),'Remainder cover')
    return rows

def channel_task(c):
    name,omega,y,p,rv,commands,small=c
    base=dict(path=name,Omega=omega)
    remainder=[dict(**base,**r)for sector in range(3)for r in cover(y,p,rv,commands,sector)]
    diagnostics=[]
    peaks=[]
    corners=CORNERS[:1] if small else CORNERS
    for vertex,x in enumerate(corners):
        k,d,dm=delivered(commands,x)
        h=dict(**base,corner=vertex,centre_ppm=x[0]*CLIP,residual_ppm=x[1]*HALF,
               dk_ppm=x[2]*DELIVERY,dd_ppm=x[3]*DELIVERY,dm_ppm=dm,k_kNm=k,d_kNsm=d)
        seg=p.copy()
        seg['mi']=p.mi*(1+dm*SCALE)
        need(abs(seg.mi/p.mi-1-dm*SCALE)<1.e-14,'Delivered inertance')
        bands=[Band(y,seg,k,d,j)for j in range(3)]
        for family in FAMILIES:
            cells,low,high=envelope(bands,TARGET,family)
            for w,r,lo,hi,g,schur,indices in cells:
                diagnostics.append(dict(**base,corner=vertex,family=family,left=w-r,right=w+r,
                                         force_low=lo[0],force_high=hi[0],stroke_low=lo[1],
                                         stroke_high=hi[1],gamma=g,schur=schur))
            for q,title in enumerate(LABELS):
                ix=low[:,q].argmax()
                w,r,lo,_,_,_,phase=cells[ix]
                peaks.append(dict(**h,family=family,quantity=title,low=lo[q],high=high[:,q].max(),
                                  carrier=w,azimuth=phase[q]*2*np.pi/NPH))
    summary=[]
    tests=[]
    for family,title in product(FAMILIES,LABELS):
        q=LABELS.index(title)
        subset=[a for a in peaks if a['family']==family and a['quantity']==title]
        worst=max(subset,key=lambda a:a['low'])
        lo=worst['low']
        hi=max(a['high'] for a in subset)
        rem=np.array([max(x[title+'_gap']for x in remainder if x['sector']==t)for t in 'CLU'])
        correction=rem.max()if family=='sector'else norm(rem)
        metadata=dict(**base,family=family,quantity=title,corner=worst['corner'])
        summary.append(dict(**metadata,lower=lo,vertex_upper=hi,remainder=correction,upper=hi+correction))
        rec=witness(y,p,rv*(1+worst['dm_ppm']*SCALE),worst['k_kNm'],worst['d_kNsm'],0,q,
                    lo,worst['high'],worst['carrier'],worst['azimuth'],family)
        tests.append(dict(**metadata,**rec))
    print(name,omega,len(peaks),len(diagnostics),len(remainder),flush=True)
    return summary,tests,peaks,diagnostics,remainder

def output(folder,name,rows):
    with (folder/(name+'.csv')).open('w',encoding='utf-8',newline='')as fh:
        f=csv.DictWriter(fh,fieldnames=list(rows[0]))
        f.writeheader()
        f.writerows(rows)

def setlimits(rows):
    out=[]
    for path in ['P','Q','both']:
        for fam in FAMILIES:
            table=[x for x in rows if (path=='both' or x['path']==path) and x['family']==fam]
            if not table:continue
            result=dict(path=path,family=fam)
            for title in LABELS:
                sub=[x for x in table if x['quantity']==title]
                a=max(sub,key=lambda x:x['lower'])
                result[title+'_path']=a['path']
                result[title+'_Omega']=a['Omega']
                result[title+'_corner']=a['corner']
                for side in ('lower','upper'):
                    result[title+'_'+side]=max(u[side]for u in sub)
                result[title+'_lead']=a['lower']-max((u['upper']for u in sub if u!=a),default=0.)
            for side,alt in [('lower','upper'),('upper','lower')]:
                result['input_N_'+side]=min(LIMITS[j]/result[q+'_'+alt]for j,q in enumerate(LABELS))
                result['switch_MNm_'+side]=result['elastic_'+side]/result['stroke_'+alt]
            safe=math.floor(result['input_N_lower']*10)/10
            result['admitted_N']=safe
            result['force_ceiling_N']=safe*result['elastic_upper']
            result['travel_ceiling_mm']=safe*result['stroke_upper']/1000
            result['tension_floor_N']=TENSION-result['force_ceiling_N']
            need(0<result['force_ceiling_N']<=18000 and 0<result['travel_ceiling_mm']<=5
                 and result['tension_floor_N']>0,'Combined constraints')
            out.append(result)
    return out

def run(folder,commands,jobs,small):
    commands=policy(commands)
    with tempfile.TemporaryDirectory() as tmp:
        geom,z,rv=systems(N,Path(tmp),576,500,(8,))
    need(abs(geom.report['tension_N']/TENSION-1)<1.e-12 and rv==1.07,'Preload')
    tasks=[(route,omega,z.system[i][omega],z.sets[i],rv,commands[route],small)
           for i,route in enumerate('PQ') for omega in SPEEDS]
    if small:tasks=tasks[2:3]
    if jobs==1 or small:
        fresh=[channel_task(t)for t in tasks]
    else:
        with ProcessPoolExecutor(max_workers=min(6,jobs))as workers:
            fresh=list(workers.map(channel_task,tasks))
    folder.mkdir(parents=True,exist_ok=True)
    for i,label in enumerate(('bounds','witnesses','vertices','frequency','interpolation')):
        rows=[d for task in fresh for d in task[i]]
        output(folder,label,rows)
        if i==0:output(folder,'limits',setlimits(rows))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--commands',type=Path,default=DATA/'loaded_tuning'/'commands.csv')
    parser.add_argument('--jobs',type=int,default=4,choices=range(1,7))
    parser.add_argument('--pilot',action='store_true')
    o=parser.parse_args()
    if o.output.resolve().is_relative_to(DATA):raise ValueError('Use a separate destination')
    run(o.output,o.commands,o.jobs,o.pilot)

