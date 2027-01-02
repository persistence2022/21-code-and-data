from envelope import *
from time import monotonic
from pathlib import Path
import pickle

def evaluate(div, tag, root):
    f=Path(root)/str(48*div)
    with (f/'beam.bin').open('rb') as fp:
        a,b,m=pickle.load(fp)
    named=load(f/(tag+'_reference.csv'))[0]
    val=a if tag=='nodal' else b
    need(float(named['alpha'])==val,'Damping definition')
    ref=np.array([float(named[k]) for k in ('lower','upper')])
    if a!=val: switch(m,val)
    t=monotonic()
    summary=[]
    blocks=[]
    meta=dict(n=m.n,H=m.H,calibration=tag)
    for i,om,j in product(range(2),SPEEDS,range(3)):
        data,leaves=bound(m,i,om,j,ref)
        summary.extend(dict(**meta,**r) for r in data)
        blocks.extend(dict(**meta,**r) for r in leaves)
    write_csv(f,tag+'_channels',summary)
    write_csv(f,tag+'_blocks',blocks)
    result=[]
    for policy,rad,*_ in profiles(0):
        sub=[q for q in summary if q['policy']==policy and q['b']==rad]
        lo=max((q for q in sub if q['lower_ppm']!=''),key=lambda q:q['lower_ppm'])
        hi=max(sub,key=lambda q:q['upper_ppm'])
        result.append(dict(**meta,policy=policy,b=rad,lower_at_policy=lo['lower_ppm'],upper_ppm=hi['upper_ppm'],
                        path=hi['path'],Omega=hi['Omega'],sector=hi['sector'],slabs=sum(q['slabs'] for q in sub)))
    write_csv(f,tag+'_bounds',result)
    print('Coverage',m.n,tag,round(monotonic()-t,1),len(blocks),[(round(z['lower_at_policy'],4),round(z['upper_ppm'],4)) for z in result],flush=True)
