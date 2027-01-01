from pathlib import Path
import argparse
import csv
import json
import math
import os

for name in ('MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

base = Path(__file__).resolve().parent
source = base / 'numerical'


def read(name):
    with (source / name).open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream, strict=True))


def save(file, data):
    with file.open('x', encoding='utf-8-sig', newline='') as stream:
        out = csv.DictWriter(stream, fieldnames=list(data[0]))
        out.writeheader()
        out.writerows(data)


def require(flag, msg):
    if not flag:
        raise ValueError(msg)


def parameters():
    data = read('input/blade5.csv')
    model = json.loads((source/'config/study.json').read_text(encoding='utf-8-sig'))['model']
    coeff = [float(x) for x in read('input/shapes.csv')[0].values()]
    phi = Polynomial([0., 0.] + coeff) / sum(coeff)
    require(abs(phi(1.)-1.) < 5.e-14 and phi(0.) == phi.deriv()(0.) == 0., 'Beam normalization')
    radius = np.array([float(r['radius_m']) for r in data])
    require(len(radius) == 49 and np.all(np.diff(radius) > 0.), 'Station order')
    length = radius[-1] - radius[0]
    x, w = leggauss(12)
    dr = np.diff(radius)[:, None]
    r = radius[:-1,None]+dr*(1.+x)/2
    y = (r-radius[0])/length

    def field(key):
        return np.interp(r, radius, [float(row[key]) for row in data])

    def integral(a):
        return math.fsum((dr*.5*w*a).ravel())

    mu = field('mass_kgpm')*model['scale5']
    stiffness = field('edge_Nm2')
    acc_slope_sq = (phi.deriv()**2).integ()(y)/length
    M = integral(mu*phi(y)**2)
    K = integral(stiffness*(phi.deriv(2)(y)/length**2)**2)
    area = math.pi*model['diameter_m']**2/4
    return dict(total=integral(mu), M=M, K=K, H=integral(mu*phi(y)),
                G=model['gravity_m_s2']*integral(mu*acc_slope_sq),
                S=integral(mu*r*acc_slope_sq)-M, C=2*model['zeta5']*math.sqrt(M*K),
                MT=model['M_T_kg'], KT=model['K_T_N_m'], CT=model['C_T_N_s_m'],
                mc=model['cable_density']*area*length/6, kc=model['E_Pa']*area/length,
                mi=model['mi_kg'], beta=math.sqrt(model['beta_in']*model['beta_out']))


def solve(p, key, freq, cutoff=8, device=False):
    ratio, k, d, speed, sector = key
    order = np.arange(-cutoff, cutoff+1)
    active = np.flatnonzero((order+sector) % 3 == 0)
    n = order.size
    size = 2*n+len(active)
    ix = np.arange(n)
    y = ix+n
    rhs = np.zeros((len(freq), size, 1), dtype=complex)
    rhs[:, cutoff, 0] = 1.
    A = np.zeros((len(freq), size, size), dtype=complex)
    omega = freq[:,None]+order*speed
    beta, mc, kc = p['beta'], p['mc'], p['kc']
    A[:, ix, ix] = p['K']+p['S']*speed**2+beta**2*kc-(p['M']+2*beta**2*mc)*omega**2+1j*p['C']*omega
    A[:, ix, y] = A[:, y, ix] = -beta*(kc+mc*omega**2)
    A[:, y, y] = kc+k-(ratio*p['mi']+2*mc)*omega**2+1j*d*omega
    for j, t in enumerate(active):
        z = 2*n+j
        u = omega[:, t]
        A[:, z, z] = p['KT']-p['MT']*u*u+1j*p['CT']*u
        for b in (t-1,t+1):
            if 0 <= b < n:
                A[:, b, z] = A[:, z, b] = -math.sqrt(3.)*.5*p['H']*u*u
    sol = []
    residual = 0.
    for eta in (0., 1., -1.):
        neighbours = ix[:-1]
        A[:, neighbours, neighbours+1] = A[:, neighbours+1, neighbours] = -.5*eta*p['G']
        response = np.linalg.solve(A, rhs)
        defect = np.linalg.norm(A @ response - rhs, axis=(1,2))
        scale = np.linalg.norm(A, axis=(1,2))*np.linalg.norm(response, axis=(1,2))+1.
        residual = max(residual, np.max(defect/scale))
        sol.append(response[:, :n, 0].copy())
        if device and eta == 1.:
            travel = response[:, y, 0].copy()
            elastic = kc*(beta*sol[-1]-travel)
    odd = (order % 2) != 0
    norm = lambda x: np.linalg.norm(x, axis=1)
    parity = np.max(norm(sol[1]-sol[2]*np.where(odd,-1.,1.))/norm(sol[1]))
    require(np.all(np.isfinite(sol)) and parity < 1.e-9 and residual < 1.e-12, (key,parity,residual))
    if device:
        return travel*1.e6, elastic
    return norm(sol[0]), norm(sol[1]), norm(sol[1][:,odd]), norm(sol[1][:,~odd]), residual, parity


def peak(p, key, intervals):
    values = np.linspace(5., 9., intervals+1)
    A = [solve(p,key,f) for f in np.array_split(values, math.ceil(len(values)/160))]
    g, q, h, v = (np.concatenate([row[k] for row in A]) for k in range(4))
    i, j = np.argmax(g), np.argmax(q)
    odd = (h[j]/g[i])**2
    even = (v[j]**2-g[j]**2)/g[i]**2
    move = (g[j]**2-g[i]**2)/g[i]**2
    delta = (q[j]/g[i])**2 - 1.
    defect = abs(odd+even+move-delta)
    require(defect < 3.e-12, (key, defect))
    return dict(no_gravity=1.e6*g[i],full=1.e6*q[j],omega_no_rad_s=values[i],omega_full_rad_s=values[j],
                max_relative_change=max(abs(q/g-1.)),odd_fraction=max(h/q),change_pct=100*(q[j]/g[i]-1.),
                odd_sq=odd,even_change_sq=even,frequency_shift_sq=move,total_change_sq=delta,
                even_at_original_sq=(v[i]/g[i])**2-1.,odd_at_original_sq=(h[i]/g[i])**2,
                closure_error=defect,max_residual=max(t[4] for t in A),parity_error=max(t[5] for t in A))


def policies():
    groups = {}
    for row in read('results/speed_sweep.csv'):
        speed = float(row['Omega'])
        if speed not in (.75,1.,1.27):
            continue
        for sector in [0,1,-1]:
            key = (*[float(row[k]) for k in ('ratio','k','d')],speed,sector)
            groups.setdefault(key, []).append(int(row['method']))
    require(sum(map(len,groups.values()))==108, 'Rule combinations')
    return groups


def run(folder, smoke):
    folder = folder.resolve()
    require(not folder.is_relative_to(base.parent) and not base.parent.is_relative_to(folder), 'Use a separate work directory')
    folder.mkdir(parents=True,exist_ok=True)
    require(not list(folder.iterdir()), 'Use an empty work directory')
    p = parameters()
    prm, = [x for x in read('results/rotors.csv') if x['MW']=='5']
    test = [dict(term=k,assembled=v,stored=float(prm[k]),error=abs(v/float(prm[k])-1.)) for k,v in p.items()]
    print('Projection terms',len(test),'maximum relative difference',max(x['error']for x in test), flush=True)
    require(max(x['error'] for x in test) <= 3.e-11, 'Modal integrals')
    save(folder/'projection.csv',test)
    groups = policies()
    selected = list(groups)
    if smoke:
        selected = [selected[0],selected[25],selected[-1]]
    cases = []
    all_rows = []
    tags = ['ratio','k','d','Omega','sector']
    for n,key in enumerate(selected,1):
        query = dict(zip(tags,key))
        data = peak(p,key,800)
        finer = peak(p,key,1600)
        for label in ['no_gravity','full']:
            require(finer[label] >= data[label]*(1.-1.e-12), (key,label))
        cases.append({**query,'methods':' '.join(map(str,groups[key])),**data,
                      **{'fine_'+k:v for k,v in finer.items()}})
        if n%15==0 or n==len(selected):
            print('Distinct curves',n,'of',len(selected),flush=True)
    save(folder/'curves.csv',cases)
    expected = read('results/gravity_bounds.csv')
    for case in cases:
        key = tuple(case[tag]for tag in tags)
        matches = [x for x in expected if all(float(x[tag])==case[tag]for tag in tags)]
        require(sorted(int(x['method']) for x in matches)==sorted(groups[key]), key)
        for b in matches:
            errors = {k:abs(case[k]/float(b[k])-1.) for k in ('no_gravity','full')}
            errors.update({k:abs(case[k]-float(b[k])) for k in ('max_relative_change','odd_fraction')})
            require(max(errors.values()) < 5.e-10, (key, b['method'], errors))
            all_rows.append({**dict(zip(tags,key)),'method':b['method'],**errors})
    save(folder/'comparison.csv',all_rows)
    print(len(all_rows),'source rows compared with independent solutions')
    for k in ('change_pct','fine_change_pct','max_residual','fine_max_residual','parity_error','fine_parity_error','closure_error','fine_closure_error'):
        x = [v[k] for v in cases]
        print(k,min(x),max(x))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--work',type=Path,required=True)
    parser.add_argument('--smoke',action='store_true')
    options = parser.parse_args()
    run(options.work, options.smoke)
