from pathlib import Path
from functools import lru_cache
from time import perf_counter
import hashlib,io,os,json,sys,platform,contextlib,uuid,zipfile
import numpy as np
import scipy

def feed(h,a):
    a=np.ascontiguousarray(a)
    if a.dtype.hasobject:raise ValueError('Object array in a port operator')
    h.update(repr((a.dtype.str,a.shape)).encode('ascii'))
    h.update(a.data)

@lru_cache(None)
def context(code):
    f=io.StringIO()
    with contextlib.redirect_stdout(f):
        np.show_config()
        if hasattr(np,'show_runtime'):np.show_runtime()

    import re
    runtime=re.sub(r'0x[0-9a-fA-F]+','address',f.getvalue())
    fp=[hashlib.sha256(Path(b).read_bytes()).hexdigest()for b in (code,__file__)]
    return repr((fp,platform.platform(),platform.processor(),sys.version,sys.byteorder,
                 np.__version__,scipy.__version__,runtime,
                 [os.getenv(k)for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS')])).encode('utf8')

def key(y,w,beta,method):
    h=hashlib.sha256(context(method.__code__.co_filename))
    for x in (y.full_P,y.full_G,y.full_mu,y.orders,y.L,w,y.om,y.alpha,y.b['rest_slope'],beta):
        feed(h,x)
    return h.hexdigest()

def check(k,U,test):
    h=hashlib.sha256(k.encode('ascii'))
    feed(h,U);feed(h,test)
    return h.hexdigest()

def reuse(root,y,w,beta,method):
    start=perf_counter()
    k=key(y,w,beta,method)
    folder=root/k[:2]
    folder.mkdir(exist_ok=True,parents=True)
    file=folder/(k+'.npz')
    status='miss'
    if file.is_file():
        try:
            with np.load(file,allow_pickle=False)as z:
                U=z['operator'];t=z['defects']
                if str(z['digest'])!=check(k,U,t) or U.shape!=(3*y.L,3*y.L) or U.dtype!=np.complex128 or \
                   not np.isfinite(U).all() or t.shape!=(2,) or not np.logical_and(t>=0,t<1.e-10).all():
                    raise ValueError('Inconsistent matrix or residual')
                status='hit'
        except (OSError,KeyError,ValueError,EOFError,zipfile.BadZipFile):
            status='repair'
    if status!='hit':
        U,r,d=method(y,w)
        t=np.array([r,d])
        if not np.isfinite(U).all() or not np.logical_and(t>=0,t<1.e-10).all():
            raise ArithmeticError('Unusable result')
        temp=file.with_suffix('.'+uuid.uuid4().hex+'.partial')
        with temp.open('wb')as f:
            np.savez(f,operator=U,defects=t,digest=check(k,U,t))
        try:os.replace(temp,file)
        except PermissionError:


            if not file.exists():raise
            temp.unlink()
            status+='_collision'
    elapsed=perf_counter()-start
    with (root/('events_'+str(os.getpid())+'.csv')).open('a',encoding='ascii')as log:
        print(k,status,len(y.full_mu),y.L,repr(float(w)),repr(float(y.om)),elapsed,sep=',',file=log)
    return U,t[0],t[1]
