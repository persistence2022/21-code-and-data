from fractions import Fraction as Q
from pathlib import Path
from math import isqrt
import csv
import numpy as np

CONFIGURATIONS = ((384, 6, 100), (384, 6, 500), (576, 8, 100),
                  (576, 8, 500), (768, 8, 500))
FIELDS = 'method owner receiver k_kNm d_kNsm omega Omega sector'.split()
N_PHASE = 16384
UNIT = 10**48


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def norm_bounds(square):

    require(square >= 0, 'Nonnegative square')
    q = (square.numerator * UNIT**2) // square.denominator
    z = isqrt(q)
    return Q(z, UNIT), Q(z + 1, UNIT)


def multiplier(k, d, m, c, x):





    return ((k-m*x)**2+d*d*x)/(1+c*x)**2


def gradient(k, d, m, c, x):

    a = d*d-2*k*m
    return (a-2*c*k*k+(2*m*m-c*a)*x)/(1+c*x)**3


def column(r, prefix):
    return Q(r[prefix+'_Re']), Q(r[prefix+'_Im'])


def modulus(z):
    return norm_bounds((z[0]*z[0] + z[1]*z[1])/3)


def enclosing(levels, r, field, scale):


    exact = {n: modulus(v) for n, v in levels.items()}
    lo, hi = exact[0]
    side = sum(b for n, (_, b) in exact.items() if n)
    floor = max(0, lo-side)*scale
    ceiling = (hi+side)*scale
    angles = 2*np.pi*np.arange(N_PHASE)/N_PHASE
    response = np.zeros(N_PHASE, dtype=np.complex128)
    for n, (x, y) in levels.items():
        response += complex(x, y)*np.exp(1j*n*angles)
    sample = np.abs(response).max()*scale/np.sqrt(3)
    curvature = float(sum(n*n*b for n, (_, b) in exact.items())*scale)
    error = .5*(np.pi/N_PHASE)**2*curvature
    units = 'N_per_N' if field == 'spring' else 'um_per_N'
    a, b = [float(r[field+'_'+suffix+'_'+units]) for suffix in ('low','high')]
    tol = max(b, sample)*2e-12
    require(0 < a <= b and max(a, sample) <= min(b, sample+error)+tol,
            'Peak enclosures disagree for '+str(r))
    require(float(floor)-tol <= sample <= float(ceiling)+tol,
            'Inconsistent triangle bounds')
    return dict(carrier=lo*scale, side=side*scale, floor=floor, ceiling=ceiling,
                sample=sample, upper=sample+error, difference=sample-a)


def trial(data, n, h, micro):
    label = f'n{n}_H{h}_T{micro}'
    base = data/'balance_results'/label
    meta, = read(base/'result.csv')
    require(int(meta['n_el']) == n and int(meta['H']) == h
            and int(meta['micro']) == micro, label)
    devices = {t['role']: t for t in read(base/'device.csv')}
    require(set(devices) == {'0','1'}, label)
    require(all(devices['0'][f] == devices['1'][f] for f in ('kc_Nm','mc_kg','mi_kg')),
            'Device differs across paths')
    waves = read(base/'harmonics.csv')
    peaks = read(base/'spring.csv')
    optimum = {x['owner']: x for x in read(base/'optimum.csv')}
    require(set(optimum)=={'0','1','2'}, label)
    require(len(waves) == 8*(2*h+1) and len(peaks) == 8, label)
    groups = {}
    results = []
    for r in peaks:
        method, owner, path = (int(r[f]) for f in FIELDS[:3])
        key = (method, owner)
        matches = [t for t in waves if all(t[f] == r[f] for f in FIELDS)]
        terms = {int(t['order']): t for t in matches}
        require(len(terms) == len(matches) and set(terms) == set(range(-h,h+1)), label)
        p = devices[str(path)]
        k, d = Q(r['k_kNm'])*1000, Q(r['d_kNsm'])*1000
        kc, mc, mi = (Q(p[f]) for f in ('kc_Nm','mc_kg','mi_kg'))

        m, c = mi+3*mc, mc/kc
        w, speed = Q(r['omega']), Q(r['Omega'])
        require(5 <= w <= 9 and min(k, d, kc, mc, mi) > 0, 'Operating point')
        displacement = {j: column(t, 'u') for j,t in terms.items()}
        force = {j: column(t, 'elastic') for j,t in terms.items()}
        residual = Q(0)
        squares = Q(0)
        for j, (x, y) in displacement.items():
            nu = w+j*speed
            a, b = k-m*nu*nu, d*nu
            den = 1+c*nu*nu
            f, g = force[j]
            residual += (f-(a*x-b*y)/den)**2 + (g-(a*y+b*x)/den)**2
            squares += f*f+g*g
        require(residual*10**20 < squares, 'Elastic force reconstruction')
        err = norm_bounds(residual/squares)[1]
        ratio = norm_bounds(multiplier(k,d,m,c,w*w))[0]


        slopes = [gradient(k,d,m,c,z*z) for z in (5,9)]
        s = enclosing(force,r,'spring',1)
        y = enclosing(displacement,r,'stroke',10**6)
        require(abs(float(ratio*y['carrier']/10**6/s['carrier'])-1) < 1e-10,
                'Carrier conversion')
        if method == 0:
            require(all(Q(r[f]) == Q(optimum[r['owner']][f]) for f in ['k_kNm','d_kNsm']),
                    'Archived command and optimal witness mismatch')
        if key == (0, 2):

            require(all(float(r[f]).hex() == float(meta[f]).hex() for f in ['k_kNm','d_kNsm']),
                    'Joint tuning mismatch')
        record = dict(case=label, tension_N=meta['tension_N'], **{f:r[f] for f in FIELDS},
                      orders=len(terms), residual_upper=float(err),
                      gain_MN_per_m=float(ratio/10**6),
                      slope_at_5=float(slopes[0]), slope_at_9=float(slopes[1]),
                      increasing=int(min(slopes)>0))
        for prefix, v in [('force_N_per_N',s), ('stroke_um_per_N',y)]:
            for field, value in v.items():
                record[prefix+'_'+field]=float(value)
        results.append(record)
        require(path not in groups.setdefault(key,{}), 'Duplicate result')
        groups[key][path] = (r, s, y, ratio, slopes)
    require(set(groups) == {(0,0),(0,1),(0,2),(1,2)}, label)
    pairs = []
    for key, val in sorted(groups.items()):
        p, f, u, a, gp = val[0]
        q, g, v, b, gq = val[1]
        require(all(p[s] == q[s] for s in ('k_kNm','d_kNsm')), label)
        require(gp == gq, 'Frequency multiplier mismatch')
        gap_f = f['floor']-g['ceiling']
        gap_y = v['floor']-u['ceiling']
        driven = u['carrier']/v['carrier']
        converted = a/b
        ratio = f['carrier']/g['carrier']
        require(abs(driven*converted-ratio)*10**10 < ratio, 'Ratio factorization')
        pairs.append(dict(case=label, tension_N=meta['tension_N'],
                          method=key[0], owner=key[1], matched_joint=int(key==(0,2)),
                          k_kNm=p['k_kNm'], d_kNsm=p['d_kNsm'],
                          carrier_P=p['omega'], carrier_Q=q['omega'],
                          sector_P=p['sector'], sector_Q=q['sector'],
                          speed_P=p['Omega'], speed_Q=q['Omega'],
                          increasing=int(min(gp)>0),
                          stroke_P_over_Q=float(driven), multiplier_P_over_Q=float(converted),
                          force_P_over_Q=float(ratio),
                          force_P_minus_Q_lower_N_per_N=float(gap_f),
                          stroke_Q_minus_P_lower_um_per_N=float(gap_y),
                          force_P_minus_Q_peak_N_per_N=float(f['sample']-g['sample']),
                          stroke_Q_minus_P_peak_um_per_N=float(v['sample']-u['sample']),
                          force_PQ_bound_low=float(f['floor']/g['ceiling']),
                          force_PQ_bound_high=float(f['ceiling']/g['floor']),
                          stroke_PQ_bound_low=float(u['floor']/v['ceiling']),
                          stroke_PQ_bound_high=float(u['ceiling']/v['floor']),
                          force_PQ_at_max=float(f['sample']/g['sample']),
                          stroke_PQ_at_max=float(u['sample']/v['sample']),
                          separated=int(min(gap_f,gap_y)>0)))
    curve = []
    if (n,h,micro) == (576,8,500):
        p = devices['0']
        k, d = (Q(optimum['2'][s])*1000 for s in ('k_kNm','d_kNsm'))
        kc, mc, mi = (Q(p[f]) for f in ('kc_Nm','mc_kg','mi_kg'))
        m, c = mi+3*mc, mc/kc
        contacts = {Q(groups[0,2][i][0]['omega']): code for i,code in enumerate('PQ')}
        for w in sorted({5+Q(i,20) for i in range(81)} | set(contacts)):
            lo, hi = norm_bounds(multiplier(k,d,m,c,w*w))
            curve.append(dict(case=label, carrier_rad_s=float(w), witness=contacts.get(w,'curve'),
                              gain_MN_per_m=float((lo+hi)/(2*10**6)),
                              derivative_scaled=float(gradient(k,d,m,c,w*w)/10**12)))
    return results, pairs, curve


def calculate(data):
    results, pairs, curves = [], [], []
    for n,h,tension in CONFIGURATIONS:
        a, b, curve = trial(Path(data),n,h,tension)
        results.extend(a)
        pairs.extend(b)
        curves.extend(curve)
    require(len(results) == 40 and sum(x['orders'] for x in results) == 616
            and len(pairs) == 20, 'Witness inventory')
    require(len(curves)==83 and all(v['derivative_scaled']>0 for v in curves), 'Carrier curve')
    return results, pairs, curves

