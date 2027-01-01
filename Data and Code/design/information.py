from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from itertools import product
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from joint import geometry,optimizer,fixed_cover,need,reference,sectorname,limits,mm,eg,band,SPEEDS,save,jobs

R=100
E=1000
RADII=(0,10,17,18,25,50,53,54,75,100)
POLICIES=('shared','identified')
BLOCKS=('information','policy_ends','policy_support','policy_cuts','policy_boxes','policy_channels','policy_vertices','policy_segments')

def clip(reading,b):
    if not 0<=b<=R or abs(reading)>R+b:raise ValueError('Incompatible reading or radius')
    return max(b-R,min(R-b,reading))

def command(z,b,minus,plus):
    t=.5 if b==R else .5+.5*clip(z,b)/(R-b)
    return np.array(minus)*(1.-t)+np.array(plus)*t

def test_clip():
    count=0
    for b in range(R+1):
        for y in range(-R-b,R+b+1):
            c=clip(y,b)
            lo=max(-R,y-b)
            hi=min(R,y+b)
            need(-R<=c-b<=lo<=hi<=c+b<=R,'Posterior containment')
            if y==c:need((lo,hi)==(c-b,c+b),'Attainment')
            count+=1
    need(count==30401,'Configuration count')
    for y,b in ((101,0),(0,101),(0,-1),(-126,25)):
        try:clip(y,b)
        except ValueError:pass
        else:raise ValueError('Invalid reading accepted')
    print('Interval cases',count,flush=True)

def endpoints(b):
    return (b-R,R-b)if b<R else (0,)

def estimate(cfg):
    b,policy=cfg
    rows=[]
    for index in (['shared'] if policy=='shared'else ['P','Q']):
        pol='common'if index=='shared'else index
        for c in endpoints(b):
            x,g,items,a,f=optimizer('both',pol,E,b,c)
            u=[float(format(v,'.4f')) for v in x]
            need(0<u[0]<2000 and 80<u[1]<210,'Parameter range')
            rows.append(dict(b=b,policy=policy,path=index,c=c,proposal_k=x[0],proposal_d=x[1],k=u[0],d=u[1],
                     indicator=g/a.ref[1],omega1=items[0][3],omega2=items[1][3]))
    return rows

def bound_lower(r):
    b,c=r['b'],r['c']
    method=r['policy']
    param='P' if method=='identified'else 'common'
    x,g,items,m,f=optimizer('both',param,E,b,c)
    need(r['path']in ('shared','P')and np.max(abs(x-np.array([r['proposal_k'],r['proposal_d']])))<1.e-7,'Nominal command')
    pairs=[(*u[:-1],s.ref[1])for u,s in zip(items,(m,f),strict=True)]
    need(all(abs(v[-2]-c)<=b and abs(v[-2])<=R for v in pairs),'Adversarial data')
    record,info=fixed_cover(m.y,m.p,x,pairs,g/m.ref[1],0,3.e-8,other=f)
    head=dict(b=b,policy=method,c=c)
    return dict(**head,**record,lower_ppm=1.e6*(record['lower']-1.)),[dict(**head,**t)for t in info]

def get_ends(rows,i):
    ends=sorted((q for q in rows if q['path']in ('shared','PQ'[i])),key=lambda q:q['c'])
    need(tuple(q['c']for q in ends)==endpoints(rows[0]['b']),'Endpoint centres')
    return np.array([[q['k'],q['d']]for q in (ends[0],ends[-1])])

def signed(b):
    return (-b,b)if b else (0,)

def bound_upper(job):
    rows,div,i=job
    model=geometry(div)
    return enclose(rows,model,i,reference(model))

def enclose(rows,model,i,ref):
    b=rows[0]['b']
    lo,hi=get_ends(rows,i)
    k,d=(lo+hi)*.5
    kd=np.array([k,d])
    policy=rows[0]['policy']
    head=dict(b=b,policy=policy,n=model.n,H=model.H)
    base=dict(**head,path='PQ'[i])
    vertices=[]
    for c,residual,ek,ed in product(endpoints(b),signed(b),signed(E),signed(E)):
        x=command(c,b,lo,hi)
        actual=c+residual
        need(abs(actual)<=R,'Inertance domain')
        _,bands=band(model.y,model.p,i,x,0,(ek,ed,actual),tol=1.e-8)
        for q in bands:
            vertices.append(dict(**head,**q,c=c,residual_ppm=residual,k_control=x[0],d_control=x[1]))
    p=model.p[i]
    half=abs(hi-lo)*.5
    extent=half+(kd+half)*E*1.e-6
    radii=np.r_[extent,p.mi*mm.rv*R*1.e-6]
    need(562<=k-extent[0]<=k+extent[0]<=573 and 114<=d-extent[1]<=d+extent[1]<=116 and R<=250,'Stability envelope')
    channels=[]
    slabs=[]
    for om,j in product(SPEEDS,range(3)):
        fields=dict(**base,Omega=om,sector=sectorname(j))
        v=[z for z in vertices if z['Omega']==om and z['sector']==sectorname(j)]
        need(len(v)==(8 if b in (0,R)else 16),'Corner count')
        s=limits.System(model.y[i,om],p,1.,mm.rv,k,d,j)
        intervals=eg.cover(s,p.kc,ref[0]*1.1e-5,radii=radii)
        slabs.extend(dict(**fields,**a)for a in intervals)
        inc=max(a['increment']for a in intervals)
        winner=max(v,key=lambda a:a['lower'])
        gap=winner['lower']-max(a['upper']for a in v if a is not winner)
        unique=gap>4.*inc
        upper=winner['upper'] if unique else max(a['upper']for a in v)+inc
        channels.append(dict(**fields,lower=winner['lower'],upper=upper,gap=gap,remainder=inc,dominant=int(unique),
                              c=winner['c'],dk=winner['dk'],dd=winner['dd'],dm=winner['dm'],carrier=winner['midpoint'],slabs=len(intervals)))
    peak=max(channels,key=lambda t:t['upper'])
    val=max(t['lower']for t in channels)
    summary=dict(**base,km=lo[0],dmn=lo[1],kp=hi[0],dpl=hi[1],dk_max=radii[0],dd_max=radii[1],dm_max=radii[2],
                 ref_lo=ref[0],ref_hi=ref[1],gain_lower=val,gain_upper=peak['upper'],
                 lower_at_policy=1.e6*(val/ref[1]-1),upper_ppm=1.e6*(peak['upper']/ref[0]-1),
                 sector=peak['sector'],Omega=peak['Omega'],dominant=peak['dominant'],c=peak['c'],carrier=peak['carrier'])
    print(policy,b,summary['path'],model.n,round(summary['upper_ppm'],6),summary['dominant'],flush=True)
    return [summary],channels,vertices,slabs

def evaluate(small=False):
    tasks=list(product((25,)if small else RADII,POLICIES))
    data={k:[]for k in BLOCKS}
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        ends=list(pool.map(estimate,tasks))
        for group in ends:data['policy_ends']+=group
        proofs=[pool.submit(bound_lower,r) for r in data['policy_ends'] if r['path']!='Q']
        order=[(g,n,i)for g in ends for n in (16,12)for i in (0,1)]
        checks=[pool.submit(bound_upper,arg)for arg in order]
        for job in proofs:
            lower,cuts=job.result()
            data['policy_support'].append(lower)
            data['policy_cuts']+=cuts
        for job in checks:
            for group,k in zip(job.result(),BLOCKS[4:],strict=True):data[k]+=group
    for b,policy in tasks:
        def get(key):
            return [z for z in data[key]if z['b']==b and z['policy']==policy]
        below=max(get('policy_support'),key=lambda z:z['lower_ppm'])
        above=max(get('policy_boxes'),key=lambda z:z['upper_ppm'])
        lower,upper=below['lower_ppm'],above['upper_ppm']
        need(upper>=lower and len(get('policy_boxes'))==4,'Ordered bounds')
        q=dict(b=b,policy=policy,prior=R,tuning=E,lower_ppm=lower,upper_ppm=upper,width_ppm=upper-lower,
               possible=int(upper<=1000),excluded=int(lower>1000),support_c=below['c'],route=above['path'],
               n=above['n'],sector=above['sector'],Omega=above['Omega'],upper_c=above['c'])
        data['information'].append(q)
        print('Bracket',b,policy,lower,upper,flush=True)
    for k,rows in data.items():save(k+'.csv',rows)
    return data

if __name__=='__main__':
    test_clip()
    if '--module'not in sys.argv:evaluate('--small'in sys.argv)
