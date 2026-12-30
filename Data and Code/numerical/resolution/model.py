from pathlib import Path
import sys,os,csv,json,time,functools,hashlib
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'fixed_anchors'))
from locked import basis,pairdata,table,st,actions,values,CFG
from evaluate import Bound,params,mm,sr,dyn,shared_configuration,dump
import bandcover as bc,limits,mechanics
from types import SimpleNamespace as NS
import numpy as np
from scipy.linalg import lu_factor,lu_solve
from time import perf_counter as tic

def records(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))

def save(dest,name,rows):
    if not rows:raise ValueError('Cannot store empty output '+name)
    dest.mkdir(exist_ok=True,parents=True)
    fp=dest/(name+'.csv')
    dyn.save(fp,rows)
    return fp

def locked(home,div=12,integral=True):
    record=table(home/'anchor_results'/'selection','winner')[0]
    return pairdata(basis(5,div),record,integral,'refined'if div==12 else 'primary')[0]

def ports_at(y,w,j,p,U,k,d):

    n=y.orders;v=w+y.om*n
    pick=(n+(0,1,-1)[j])%3==0
    link=(abs(n[:,None]-n)==1).astype(float)[:,pick]
    R=sr.rfac(p,v[pick])
    T=U[:,2::3]@link
    G=np.eye(len(R))-R[:,None]*(link.T@T[2::3])
    W=U+T@np.linalg.solve(G,R[:,None]*(link.T@U[2::3]))

    scale=bc.beta/y.b['rest_slope']
    H=W[::3,::3]
    C=W[::3,1::3]*scale
    A=W[1::3,1::3]*scale**2
    denom=p.kc+1000*k-(mm.rv*p.mi+2*p.mc)*v**2+1j*1000*d*v
    D=p.kc-2*p.mc*v**2-(p.kc+p.mc*v**2)**2/denom
    Q=np.linalg.solve(np.eye(y.L)+D[:,None]*A,np.diag(D))
    closed=H-C@Q@C.T
    response=closed[:,y.N]*1.e6
    gain=float(np.linalg.norm(response))
    ref=limits.Point(y,p,U,w,j,1.,mm.rv,1.,1.).gain(np.array([[k,d]]))[0]
    if not np.isfinite(gain) or abs(gain/ref-1.)>1.e-10:raise ArithmeticError((gain,ref))
    return NS(H=H,C=C,A=A,Q=Q,D=D,closed=closed,response=response,gain=gain,discrepancy=abs(gain/ref-1.))

