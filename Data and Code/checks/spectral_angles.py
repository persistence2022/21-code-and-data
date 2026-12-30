import math
import numpy as np


REL_MARGIN = 2.e-11

def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)

def masks(H=8):

    from itertools import combinations
    n = np.arange(-H, H+1)
    labels = [('complete', 0, 0), ('carrier', 0, 0)]
    rows = [np.ones_like(n, dtype=bool), n == 0]
    for test in ['omit', 'one']:
        for k in n[n != 0]:
            labels.append((test, int(k), 0))
            rows.append(n != k if test == 'omit' else ((n == 0) | (n == k)))
    for i, j in combinations(n[n != 0], 2):
        labels.append(('two', int(i), int(j)))
        rows.append((n == 0) | (n == i) | (n == j))
    return labels, np.asarray(rows)

def circle_max(z):






    z = np.asarray(z, dtype=np.complex128)
    require(z.ndim == 1 and np.all(np.isfinite(z)), 'Finite vector required')
    orders = np.flatnonzero(z)
    if len(orders) <= 1:
        return float(np.abs(z).sum()), 0., 0., 0
    z = z[orders[0]:orders[-1]+1]
    if len(orders) == 2:
        phi = float(np.angle(z[0]*z[-1].conjugate())/(len(z)-1))
        return float(np.abs(z).sum()), phi, 0., 2*(len(z)-1)
    scale = np.abs(z).sum()
    v = z/scale
    n = np.arange(len(z), dtype=float)
    poly = np.correlate(v, v, 'full')*np.arange(1-len(z), len(z))
    coeff = poly[::-1]
    root = np.roots(coeff/np.max(np.abs(coeff)))
    root = root[np.isfinite(root) & (root != 0.)]
    require(len(root) > 0, 'No stationary candidates')
    theta = np.angle(root)
    close = int(np.sum(abs(abs(root)-1.) < 1.e-5))

    for _ in range(3):
        exp = np.exp(1j*theta[:,None]*n)
        y, yp, ypp = exp@v, exp@(1j*n*v), exp@(-n*n*v)
        g = (yp*y.conj()).real
        curv = (ypp*y.conj()).real+abs(yp)**2
        take = np.abs(g) < .012*np.abs(curv)
        theta[take] -= g[take]/curv[take]
    exp = np.exp(1j*theta[:,None]*n)
    k = int(np.argmax(np.abs(exp@v)))
    val = exp[k]@v
    r = abs(2.*((exp[k]@(1j*n*v))*val.conj()).real)
    return float(abs(val)*scale), float(theta[k]), float(r), close

def cubic_peak(left, at, right, after):

    c0 = at
    c1 = (right-left)*.5
    c2 = (right+left)*.5-at
    c3 = ((after-left)-3.*(right-at))/6.
    c1 -= c3
    ans = np.maximum(at,right)

    disc = c2*c2 - 3.*c3*c1
    q = -c2 - np.copysign(np.sqrt(np.maximum(disc,0.)),c2)
    for num, den in ((q,3.*c3),(c1,q)):
        active = (disc >= 0.) & (den != 0.) & (np.abs(num) <= np.abs(den))
        t = np.zeros_like(q)
        np.divide(num,den,where=active,out=t)
        t = np.clip(t,0.,1.)
        ans = np.maximum(ans, ((c3*t+c2)*t+c1)*t+c0)
    return ans

def cubic_bounds(values, angles=256):








    z = np.asarray(values,dtype=np.complex128)
    require(z.ndim == 2 and len(z)>0 and angles>2*z.shape[1] and
            np.all(np.isfinite(z)), 'Finite spectra and resolved phase grid')
    size, depth = z.shape
    raw = abs(z)
    unit = raw.sum(axis=1)
    low,high = unit.copy(),unit.copy()

    sel = (raw>0).sum(axis=1)>2
    if np.any(sel):
        a = raw[sel]/unit[sel,None]
        gap = (np.arange(depth)[None,:]-np.arange(depth)[:,None])**2
        b2 = ((a@gap)*a).sum(axis=1)
        b4 = ((a@(gap*gap))*a).sum(axis=1)
        s = z[sel]/unit[sel,None]
        f = abs(np.fft.fft(s,n=angles,axis=-1))**2
        best = f.max(axis=1)
        step = 2.*math.pi/angles
        support = (best - b2*(step**2/8) - REL_MARGIN)[:,None]
        row,j = np.nonzero(np.maximum(f,np.roll(f,-1,axis=1))>=support)
        test = cubic_peak(f[row,j-1],f[row,j],f[row,(j+1)%angles],f[row,(j+2)%angles])
        cubic = best.copy()
        np.maximum.at(cubic,row,test)
        error = (3.*step**4/128)*b4
        low[sel] = unit[sel]*np.sqrt(np.maximum(best,cubic-error))
        high[sel] = unit[sel]*np.sqrt(np.minimum(1.,cubic+error))
    low = np.maximum(0.,low-unit*REL_MARGIN)
    high = high+unit*REL_MARGIN
    require(np.all(high>=low) and np.all(np.isfinite(high)), 'Inverted angle interval')
    return low,high

def test():

    rng=np.random.default_rng(48513)
    lab,keep=masks(8)
    require(len(lab)==154 and len(np.unique(keep,axis=0))==154, 'Signed order inventory')
    n=np.arange(-8,9)
    base=np.exp(-np.abs(n)*1.4)
    samples=[np.zeros(17,complex),base*np.exp(-1j*.201*n)]
    for count in (3,5,17):
        for _ in range(18):
            x=rng.normal(size=17)+1j*rng.normal(size=17)
            x[rng.choice(17,size=17-count,replace=False)]=0.
            samples.append(x)
    for _ in range(2):
        x=(rng.normal(size=17)+1j*rng.normal(size=17))*base
        samples.extend(x[None,:]*keep)
    coeff=np.stack(samples)
    stat=np.array([circle_max(x)[:3] for x in coeff])
    require(abs(stat[1,0]-sum(base))<1.e-12, 'Off-grid aligned maximum')
    assert abs(stat[0,0])==0.
    rows=[]
    for k in (64,128,256,512):
        lo,hi=cubic_bounds(coeff,k)
        scale=np.maximum(stat[:,0],1.e-20)
        require(np.all(lo<=stat[:,0]+scale*2.e-12) and
                np.all(hi>=stat[:,0]-scale*2.e-12), 'Angular enclosure versus roots')
        rows.append(dict(grid=k,series=len(coeff),widest=max((hi-lo)/scale),
                         root_residual=max(stat[:,2]),known_peak_error=abs(stat[1,0]-sum(base))))
    require(rows[0]['widest']>1000*rows[-1]['widest'],'Angular convergence')
    return rows

if __name__=='__main__':
    for row in test():
        print(row)

