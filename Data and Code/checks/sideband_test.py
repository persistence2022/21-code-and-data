import csv
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, isqrt, lcm, pi, tan
from pathlib import Path
import numpy as np

N = 65536
SCALE = 10**10
MODES = ('carrier', 'first_pair', 'no_first_pair', 'all',
         'lower_only', 'upper_only', 'no_lower', 'no_upper')


def need(value, message):
    if not value:
        raise ArithmeticError(message)


def table(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def keep(mode, order):
    return {
        'carrier': order == 0,
        'first_pair': abs(order) <= 1,
        'no_first_pair': abs(order) != 1,
        'all': True,
        'lower_only': order in (0, -1),
        'upper_only': order in (0, 1),
        'no_lower': order != -1,
        'no_upper': order != 1,
    }[mode]


@lru_cache(None)
def factors(h, n):

    terms = []
    for j in range(2*h+1):
        value = sum(comb(h+n, k)*comb(h-n, j-k)*(-1)**(j-k)
                    for k in range(max(0, j-h+n), min(h+n, j)+1))
        terms.append(value*(-1)**(j//2))
    return tuple(terms)


def numerator(terms, h, sign):
    real = [0]*(2*h+1)
    imag = real.copy()
    for n, (a, b) in terms.items():
        if sign == -1 and n % 2:
            a, b = -a, -b
        for j, c in enumerate(factors(h, n)):
            real[j] += c*(-b if j % 2 else a)
            imag[j] += c*(a if j % 2 else b)
    return real, imag


@lru_cache(None)
def transform(m):


    mult = lcm(*(comb(m, j) for j in range(m+1)))
    first = [[(-1)**(k-j)*2**j*comb(k, j) if k >= j else 0
              for k in range(m+1)] for j in range(m+1)]
    second = [[mult//comb(m, j)*comb(i, j) for j in range(i+1)]
              for i in range(m+1)]
    return [[sum(a*first[j][k] for j, a in enumerate(row))
             for k in range(m+1)] for row in second]


def split(values):

    degree = len(values)-1
    low, high, line = [], [], values
    for n in range(degree, -1, -1):
        low.append(line[0] << n)
        high.append(line[-1] << n)
        line = [x+y for x, y in zip(line, line[1:])]
    return low, high[::-1]


def positive(poly):
    control = [sum(a*b for a, b in zip(row, poly, strict=True))
               for row in transform(len(poly)-1)]
    waiting = [(control, 0)]
    count = depth = 0
    while waiting:
        v, j = waiting.pop()
        if min(v) >= 0:
            count += 1
            depth = max(depth, j)
            continue
        need(min(v[0], v[-1]) >= 0 and j < 40, 'Global upper bound unresolved')
        waiting.extend((s, j+1) for s in split(v))
    return count, depth


def evaluate(poly, u, v):

    val, power = poly[-1], 1
    for x in reversed(poly[:-1]):
        power *= v
        val = val*u+x*power
    return val


def certificate(terms, h, den, bound):
    leaves = depth = 0
    for sign in (1, -1):


        a, b = numerator(terms, h, sign)
        poly = [0]*(4*h+1)
        for j in range(2*h+1):
            poly[2*j] += 3*(bound*den)**2 * comb(2*h, j)
            for k in range(2*h+1):
                poly[j+k] -= SCALE**2 * (a[j]*a[k]+b[j]*b[k])
        count, dep = positive(poly)
        leaves += count
        depth = max(depth, dep)
    return leaves, depth


def enclose(terms):

    den = lcm(*(x.denominator for v in terms.values() for x in v))
    ints = {n: tuple(int(t*den) for t in v) for n, v in terms.items()}
    h = max(abs(n) for n in terms)

    trial = np.zeros(N, complex)
    for n, (a, b) in terms.items():
        trial[n] = complex(a, b)
    j = int(np.argmax(np.abs(np.fft.ifft(trial)))) if h else 0
    sign = 1 if j <= N//4 or j >= 3*N//4 else -1
    loc = j if j <= N//4 else (j-N if j >= 3*N//4 else j-N//2)
    v = 2**30
    u = int(round(v*tan(pi*loc/N)))
    need(abs(u) <= v, 'Half-circle coordinate')
    a, b = numerator(ints, h, sign)
    modulus = evaluate(a,u,v)**2 + evaluate(b,u,v)**2
    sq = (SCALE**2*modulus)//(3*den**2*(u*u+v*v)**(2*h))
    lo = isqrt(sq)
    hi = lo+1+(lo//10**8 if h else 0)
    leaves, depth = certificate(ints, h, den, hi)
    return lo, hi, leaves, depth


def checks():


    for terms, power in [({0:(3,4)},25), ({-2:(0,5)},25),
                         ({0:(1,0),1:(-2,0)},9),
                         ({-1:(0,1),0:(2,0),1:(0,-1)},16),
                         ({-3:(1,0),2:(0,1)},4)]:
        terms = {n:(Q(a),Q(b)) for n,(a,b) in terms.items()}
        lo, hi, _, _ = enclose(terms)
        need(3*lo**2 <= power*SCALE**2 <= 3*hi**2, 'Analytic comparison')
    try:
        certificate({0:(1,0),1:(-2,0)},1,1,SCALE)
    except ArithmeticError:
        pass
    else:
        raise ArithmeticError('An invalid trial bound was accepted')

    need(positive([0,0,1]) == (2,1), 'Interior contact')
    for x in range(-8,9):
        need(sum(keep(mode,x) for mode in ['upper_only','no_upper']) == 1+(x==0),
             'Order convention')


def ticks(value):
    a, b = divmod(abs(value), SCALE)
    return ('-' if value < 0 else '')+str(a)+'.'+str(b).zfill(10)


def ppm(a, b, up):


    z = (a-b)*10**12
    k = -((-z)//b) if up else z//b
    return ('-' if k < 0 else '')+str(abs(k)//10**6)+'.'+str(abs(k)%10**6).zfill(6)


def labels(row):
    return tuple(row[k] for k in ('method','owner','receiver','k_kNm','d_kNsm','omega','Omega','sector'))


def calculate(data, pairs, cases=None):
    checks()
    values = []
    for p in pairs:
        case = p['case']
        if cases and case not in cases:
            continue
        src = Path(data)/'balance_results'/case
        waves = table(src/'harmonics.csv')
        tips = table(src/'spring.csv')
        channels = {}
        for j in (0,1):
            code = 'PQ'[j]
            f, = [r for r in tips if (int(r['method']),int(r['owner']),int(r['receiver'])) ==
                  (int(p['method']), int(p['owner']), j)]
            need(all(Q(f[t])==Q(p[k]) for t,k in [
                ('k_kNm','k_kNm'),('d_kNsm','d_kNsm'),('omega','carrier_'+code),
                ('Omega','speed_'+code),('sector','sector_'+code)]),'Command and carrier identity')
            rows = [x for x in waves if labels(x) == labels(f)]
            h = int(case.split('_')[1][1:])
            need(len(rows)==2*h+1 and {int(z['order']) for z in rows}==set(range(-h,h+1)),
                 'Missing or repeated harmonic')
            channels[j] = f, rows
        for mode in MODES:
            out = {key:p[key] for key in ['case','method','owner','matched_joint','k_kNm','d_kNsm',
                       'carrier_P','carrier_Q','speed_P','speed_Q','sector_P','sector_Q']}
            out['terms'] = mode
            total = maxdepth = 0
            for field, name, scale, unit in [('elastic','force',1,'N_per_N'),('u','stroke',10**6,'um_per_N')]:
                first = []
                for j in (0,1):
                    peak, rows = channels[j]
                    seq = {int(row['order']):tuple(scale*Q(row[field+s]) for s in ('_Re','_Im'))
                           for row in rows if keep(mode,int(row['order']))}
                    lo, hi, leaves, depth = enclose(seq)
                    total += leaves
                    maxdepth = max(maxdepth, depth)
                    need(lo>0 and hi>lo,'Positive enclosure')
                    first.append((lo,hi))
                    prefix = name+'_'+'PQ'[j]+'_'
                    out[prefix+'low_'+unit] = ticks(lo)
                    out[prefix+'high_'+unit] = ticks(hi)
                    if mode=='all':
                        key = 'spring' if field=='elastic' else 'stroke'
                        left, right = [Q(peak[key+'_'+z+'_'+unit]) for z in ('low','high')]
                        need(left<=Q(hi,SCALE) and Q(lo,SCALE)<=right, 'Disjoint envelope estimates')
                (a,b),(c,d) = first
                need(b<c or d<a, 'Unresolved path order')
                out[name+'_ratio_low_ppm'] = ppm(a,d,False)
                out[name+'_ratio_high_ppm'] = ppm(b,c,True)
                out[name+'_larger'] = 'P' if d<a else 'Q'
                if mode in ('carrier','all'):
                    existing = Q(str(p[name+('_P_over_Q' if mode=='carrier' else '_PQ_at_max')]))

                    tol = Q(1,10**7) if mode=='all' else Q(1,10**12)
                    need(Q(a,d)-tol<=existing<=Q(b,c)+tol,'Stored comparison')
            out['opposite'] = int(out['force_larger']!=out['stroke_larger'])
            out['cells'] = total
            out['depth'] = maxdepth
            values.append(out)
    return values

