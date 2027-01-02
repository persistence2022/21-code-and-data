from pathlib import Path
import csv
import os
import sys
import numpy as np
from itertools import product

SOURCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SOURCE / 'design'))
from damping_transfer import alpha, Speed, Trial, Model, mm, need, SPEEDS, fixed_cover, band
from receiving import selected, specifications
from information import enclose, signed, command, get_ends
from joint import load

GRIDS = ((12, 8), (16, 10), (20, 12), (24, 14), (30, 14), (36, 14), (42, 14), (48, 14))

def write_csv(folder, name, data):
    target = Path(folder) / (name + '.csv')
    with target.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, list(data[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)

def switch(m, a):
    for y in m.y.values():
        y.alpha = a
        y.b = dict(y.b, alpha=a)
    for i,om,j in product((0,1),SPEEDS,range(3)):
        m.s[i,om,j] = Speed(Trial(m.y[i,om],m.p[i],mm.rv,*m.pt,nm=10),j)

def reference(model):
    data=[]
    for i,path in enumerate("PQ"):
        kd,g,items,err=model.propose(0,0,path,0)
        best,peaks=band(model.y,model.p,i,kd,0,tol=9.e-9)
        need(best['low']-1.e-6<=g<=best['high']+1.e-6 and err<2.e-6,'Nominal solution')
        if i == 0:
            ref,cuts=fixed_cover(model.y,model.p,kd,items,g,0,3.e-8)
            ref.update(k_P=kd[0],d_P=kd[1],upper=best['high'],
                       width_ppm=1.e6*(best['high']/ref['lower']-1.))
        else:
            need(best['high']<ref['lower']<=ref['upper'] and 0<ref['width_ppm']<.1,'Nominal bracket')
            ref.update(k_Q=kd[0],d_Q=kd[1],upper_Q=best['high'])
        data += peaks
    return [ref],cuts,data

def assemble(div, folder):
    from time import monotonic
    import pickle
    t = monotonic()
    h = dict(GRIDS)[div]
    m=Model(div,h,keep=8)
    a=m.y[0,.75].alpha
    b=alpha(div)
    print('Beam',m.n,a,b,monotonic()-t,flush=True)
    f = Path(folder)/str(48*div)
    f.mkdir(exist_ok=True)
    with (f/'beam.bin').open('wb') as fp:
        pickle.dump((a,b,m),fp,protocol=5)
    for tag,p in [('nodal',a),('curvature',b)]:
        if p != a: switch(m,p)
        data=reference(m)
        headers=dict(n=m.n,H=h,calibration=tag,alpha=p)
        for lab,block in zip(('reference','witness','nominal'),data,strict=True):
            write_csv(f,tag+'_'+lab,[dict(**headers,**r) if 'H' not in r else dict(**r,n=m.n,calibration=tag,alpha=p) for r in block])
        print('Reference',m.n,tag,data[0][0]['lower'],data[0][0]['upper'],monotonic()-t,flush=True)
    return m.n
