from pathlib import Path
import csv
import json
import math
import sys

import numpy as np
from scipy.linalg import eigh, qr
from scipy.optimize import brentq
from numpy.linalg import norm, solve

G = Path(__file__).resolve().parents[1] / 'numerical'


def tab(path):
    with path.open(encoding='utf-8-sig', newline='') as fp:
        return list(csv.DictReader(fp, strict=True))


def save(path, header, rows):
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open('w', encoding='utf-8', newline='') as fp:
        wr = csv.writer(fp, lineterminator='\n')
        wr.writerow(header.split())
        wr.writerows(rows)


def beam(div):
    stations = np.loadtxt(G / 'input/blade5.csv', delimiter=',', skiprows=1)
    r, m, f = stations[:, :3].T
    r = r - r[0]
    m *= 1.04536
    x = np.r_[np.concatenate([np.linspace(a, b, div, endpoint=False)
                              for a, b in zip(r, r[1:])]), r[-1]]
    h = np.diff(x)
    u = (x[1:] + x[:-1]) / 2
    g, w = np.polynomial.legendre.leggauss(5)
    r0 = u[:, None] + h[:, None] * g[None, :] / 2
    v = np.stack([np.ones_like(g), g / 2], axis=1)
    weights = (h / 2)[:, None] * w[None, :]
    Ks = np.einsum('ij,jp,jq->ipq', np.interp(r0, r, f) * weights, v, v)

    def deflection(val):
        d = val[:, None] - x[:-1]
        a = np.minimum(h[None, :], np.maximum(0, d))
        c0 = d * a - a**2 / 2
        c1 = (d * a**2 / 2 - a**3 / 3) / h - c0 / 2
        return np.stack([c0, c1], axis=-1).reshape(len(val), -1)

    V = deflection(r0.ravel())
    N = np.sqrt((np.interp(r0, r, m) * weights).ravel())[:, None] * V
    tip = deflection(np.array([x[-1]]))[0]
    slope = np.stack([h, h * 0], axis=1).ravel()
    compliance_blocks = np.linalg.inv(Ks)

    def compliance(load):
        return (compliance_blocks @ load.reshape(-1, 2, 1)).flatten()

    p = compliance(tip)
    for _ in range(60):
        p = p / (tip @ p)
        pu = compliance(N.T @ (N @ p))
        if norm(pu / (tip @ pu) - p) <= 1.e-13 * norm(p):
            break
        p = pu
    else:
        raise ArithmeticError('Stationary mode did not converge')
    frequency = 1 / (math.sqrt(tip @ pu) * 2 * np.pi)
    rho = slope @ p
    z = slope - rho * tip
    T = tip @ compliance(tip)
    Y = tip @ compliance(z)
    Z = z @ compliance(z)
    assert T * Z > Y * Y and Y > 0

    def project(xs, es):
        y = np.zeros((len(h), 2))
        for i in range(len(xs) - 1):
            dl = np.maximum(x[:-1], xs[i])
            dr = np.minimum(x[1:], xs[i + 1])
            jac = np.maximum(0, dr - dl) / 2
            mid = (dl + dr) / 2
            dx, de = xs[i + 1] - xs[i], es[i + 1] - es[i]
            arg = mid[:, None] + jac[:, None] * g
            arm = (es[i] * dx + de * (arg - xs[i])) / np.hypot(dx, de)
            y[:, 0] += jac * (arm @ w)
            y[:, 1] += jac * ((arm * (arg - u[:, None])) @ w) / h
        return y.ravel()

    return dict(x=x, project=project, compliance=compliance, rho=rho, T=T,
                Y=Y, Z=Z, tip=tip, mode=p, frequency=frequency, N=N, V=V,
                Ks=Ks, mu=m, r=r, h=h, u=u, r0=r0, w=w, g=g)


def contacts(folder):
    out = []
    for name, div in [('primary', 8), ('refined', 12)]:
        b = beam(div)
        x, c, p, t = b['x'], b['compliance'], b['mode'], b['tip']
        T, Y, Z, rho = b['T'], b['Y'], b['Z'], b['rho']
        pattern = G / 'acquisition_results' / name
        for source in sorted(pattern.glob('*/*/contact.csv')):
            d = tab(source)[0]
            rows = tab(source.with_name('geometry.csv'))
            arms = []
            for j in ['0', '1']:
                src = [r for r in rows if r['profile'] == j]
                points = np.array([(float(r['x_m']), float(r['e_m'])) for r in src])
                arm = b['project'](*points.T)
                arms.append(np.array([arm @ p, arm @ c(arm), arm @ c(t)]))
            expected = np.array([[float(d[a + '_' + q]) for q in ['beta', 'aa', 'ta']]
                                 for a in ['guided', 'alt']])
            err = np.max(np.abs(np.array(arms) / expected - 1))
            beta, aa, cr = arms[0]
            m, n = {'reported': (1, 1), 'separate': (2, 2), 'common': (0, 2)}[d['kind']]

            def gap(e):
                scale = (1 + e) / (1 - e)
                coupling = beta * scale
                disc = aa * scale**m - coupling**2 * T
                h0 = (np.sqrt((coupling * Y)**2 + Z * disc) - coupling * Y) / Z
                assert 0 <= h0 <= coupling * x[-1] / (x[-1] * rho - 1)
                assert abs(coupling - h0 * rho) < 1
                return (coupling * T + h0 * Y) * scale**n / cr - 1

            hi = .00001
            while gap(hi) < 0:
                hi *= 1.05
                if hi > .2:
                    raise ArithmeticError('No root in the intended range')
            eps = brentq(gap, 0., hi, xtol=1.e-16)
            residual = 100 * eps - float(d['critical_pct'])
            a1, a2, a3 = np.log(arms[1] / arms[0])
            rr = np.log((1 + eps) / (1 - eps))
            radii = [abs(a1), abs(a2), abs(a3)]
            if m != 1:
                radii = [abs(a1), abs(a2) / 2, abs(a3) / 2]
                if m == 0:
                    radii.append(abs(a2 - a3) / 2)
            out.append([name, div * 48, b['frequency'], d['case'], d['kind'], err,
                        float(d['critical_pct']), eps * 100, residual, max(radii) - rr,
                        gap(eps - 1e-8), gap(eps + 1e-8)])
    assert len(out) == 12
    assert all(row[5] < 1e-9 and abs(row[8]) < 1e-8 and abs(row[9]) < 1e-9
               and row[10] < 0 < row[11] for row in out)
    save(folder / 'contact.csv',
         'mesh elements frequency_Hz layout protocol max_relative_difference '
         'reference_pct reconstructed_pct change_pp log_residual gap_below gap_above', out)


def configuration():
    root = G / 'anchor_results/locked/refined'
    coefficients = tab(root / 'optimum.csv')[-1]
    rv = tab(root / 'geometry.csv')
    arms = [np.asarray([[float(z['x_m']), float(z['e_m'])] for z in rv
                        if z['profile'] == pr]) for pr in ('0', '1')]
    k = float(coefficients['k_kNm']) * 1000
    d = float(coefficients['d_kNsm']) * 1000
    length = sum(np.hypot(*np.diff(arms[0], axis=0).T))
    cfg = json.loads((G / 'config/study.json').read_text(encoding='utf-8-sig'))['model']
    area = np.pi * cfg['diameter_m']**2 / 4
    mc = cfg['cable_density'] * area * length / 6
    kc = cfg['E_Pa'] * area / length
    mi = cfg['mi_kg'] * 1.07
    mt, kt, dt = (cfg[x] for x in ['M_T_kg', 'K_T_N_m', 'C_T_N_s_m'])
    return arms, (k, d, mc, kc, mi, mt, kt, dt)


def basis(b, arms, nd):
    h, x, mu, r = b['h'], b['x'], b['mu'], b['r']
    r0, g, w, V = b['r0'], b['g'], b['w'], b['V']
    m = len(h)
    kg = np.linalg.inv(np.linalg.cholesky(b['Ks']).transpose(0, 2, 1))

    def trans(a):
        return np.einsum('eni,nij->enj', a.reshape((-1, m, 2)), kg).reshape((-1, m * 2))

    mt = trans(b['N'])
    M = mt.T @ mt
    val, X = eigh(M, subset_by_index=[2 * m - nd, 2 * m - 1])
    assert abs(1 / (2 * np.pi * np.sqrt(val[-1])) - b['frequency']) < 1e-11
    weights = (h[:, None] * w[None, :] * np.interp(r0, r, mu) / 2).flatten()
    forces = trans(np.vstack([b['tip'], b['project'](*arms[0].T),
                              b['project'](*arms[1].T), V.T @ weights])).T
    U = qr(np.hstack([X[:, ::-1], forces]), mode='economic')[0]
    M = U.T @ M @ U
    UU = np.einsum('nij,njp->nip', kg, U.reshape(m, 2, -1))
    theta = np.cumsum(h[:, None] * UU[:, 0, :], axis=0)
    left = np.vstack([np.zeros((1, theta.shape[1])), theta[:-1]])
    a = (1 + g) / 2
    D = left[:, None, :] + h[:, None, None] * (
        a[None, :, None] * UU[:, None, 0, :] +
        (a*a - a)[None, :, None] * UU[:, None, 1, :] / 2)
    D = D.reshape(V.shape[0], -1)

    initial = np.interp(x[:-1], r, mu)
    st = (np.interp(x[1:], r, mu) - initial) / h
    mlocal = initial * h + st * h**2 / 2
    qloc = (x[:-1] + 1.5) * mlocal + initial * h**2 / 2 + st * h**3 / 3
    z = h[:, None] * a[None, :]
    loss = initial[:, None] * z + st[:, None] * z*z / 2
    tw = loss * (x[:-1, None] + 1.5) + initial[:, None]*z*z / 2 + st[:, None]*z**3 / 3
    out = np.cumsum(mlocal[::-1])[::-1, None] - loss
    rad = np.cumsum(qloc[::-1])[::-1, None] - tw
    W = h[:, None] * (w / 2)[None, :]

    def geom(v):
        return D.T @ ((v * W).ravel()[:, None] * D)

    return U.T @ forces, M, geom(rad) - M, geom(out) * 9.81



def response(blocks, parameters, alpha, N, rotor, omega, sector):
    F, M, S, D = blocks
    k, d, mc, kc, mi, MT, KT, DT = parameters
    dof = len(F)
    orders = np.arange(-N, N + 1)
    nn = len(orders)
    nu = omega + orders * rotor
    K = np.eye(dof) + S * rotor**2
    diag = K[None, :, :] + (1j * nu * alpha - nu**2)[:, None, None] * M[None, :, :]
    off = -D / 2

    back = []
    rhs = np.kron(np.eye(nn), F).reshape(nn, dof, -1).astype(complex)
    for j in range(nn):
        step = solve(diag[j], np.hstack([off, rhs[j]]))
        back.append(step[:, :dof])
        rhs[j] = step[:, dof:]
        if j < nn - 1:
            diag[j+1] -= off @ back[-1]
            rhs[j+1] -= off @ rhs[j]
    for j in range(nn-2, -1, -1):
        rhs[j] -= back[j] @ rhs[j+1]
    H = (F.T @ rhs).reshape(nn * 4, nn * 4)
    shift = (0, 1, -1)[sector-1]
    ids = np.flatnonzero((orders + shift) % 3 == 0)
    side = (np.abs(orders[None, :] - orders[ids, None]) == 1).astype(float)
    B = np.zeros((nn * 4, len(ids)))
    B[3::4] = side.T * (np.sqrt(3) * nu[ids]**2 / 2)[None, :]
    Lp = H @ B
    tower = KT - MT * nu[ids]**2 + 1j * DT * nu[ids]
    T = H + Lp @ solve(np.diag(tower) - B.T @ Lp, B.T @ H)

    def port(i):
        C = T[0::4, i::4]
        R = T[i::4, i::4]
        z11 = kc - 2 * mc * nu**2
        z22 = kc + k - (mi + 2 * mc) * nu**2 + 1j * d * nu
        z12 = -kc - mc * nu**2
        comp = z22 / (z11 * z22 - z12**2)
        Y = solve(R + np.diag(comp), np.eye(nn))
        return C, R, Y, T[0::4, 0::4] - C @ Y @ C.T

    C0, _, Y0, P0 = port(1)
    C1, _, Y1, Q0 = port(2)
    v, q = P0[:, N], Q0[:, N]
    p0, q0 = norm(v), norm(q)

    def term(X):
        return np.real(np.vdot(v + q, X[:, N])) / (p0 + q0)

    xx = C1 @ (Y1 - Y0) @ C0.T
    self_term = (term(xx) + term(xx.T)) / 2
    cc = C1 @ Y1 @ (C0 - C1).T + (C0 - C1) @ Y0 @ C0.T
    cross = -(term(cc) + term(cc.T)) / 2
    assert abs(self_term + cross - p0 + q0) < 1.e-16
    return np.array([p0, q0, self_term, cross]) * 1.e6


def damping(b):
    cfg = json.loads((G / 'config/study.json').read_text(encoding='utf-8-sig'))['model']
    return 4 * cfg['zeta5'] * np.pi * b['frequency']


def contrasts(folder):
    here = G.parent / 'Article/Section_5'
    conds = tab(here / 'Data and Code/Inputs/Port_conditions.csv')
    ref = tab(here / 'Figures/Figure_11/data/contrast_check.csv')
    test = tab(here / 'Figures/Figure_11/data/port_witness.csv')
    arms, param = configuration()
    result, peaks, coef = [], [], []
    sys.path.insert(0, str(G / 'extension'))
    import second_rotor
    for elements in [384, 576, 768]:
        div = elements // 48
        b = beam(div)
        a = damping(b)
        a0 = second_rotor.beam(5, div)['alpha']
        coef.append([elements, b['frequency'], a, a0, 1e6 * (a0 / a - 1)])
        runs = [r for r in conds if int(r['elements']) == elements and
                (r['group'] == 'switch' or r['peak'] == '1')]
        for nd in (24, 48, 96):
            F = basis(b, arms, nd)
            for variant, alpha in [('curvature', a), ('matched', a0)]:
                data = {}
                for row in runs:
                    key = (int(row['H']), float(row['Omega']), float(row['omega']),
                           int(row['sector']))
                    data[key] = response(F, param, alpha, *key)
                if elements == 576:
                    for r in test:
                        res = data[8, float(r['Omega']), float(r['omega']), int(r['sector'])]
                        base = np.array([float(r[k]) for k in ['P_um_N', 'Q_um_N', 'A_um_N', 'C_um_N']])
                        peaks.append([variant, elements, nd, r['Omega'], r['sector'], r['omega'],
                                      *res, *base, np.max(np.abs(res - base))])
                for r in ref:
                    if int(r['elements']) != elements:
                        continue
                    H, om = int(r['H']), float(r['Omega'])
                    upper = data[H, om, float(r['omega_upper']), 3]
                    collective = data[H, om, float(r['omega_collective']), 1]
                    delta = upper - collective
                    fields = ['fixed_P', 'fixed_Q', 'self_contrast', 'cross_contrast']
                    expected = np.array([float(r[v]) for v in fields])
                    result.append([variant, elements, H, nd, om, r['upper_reference'],
                                   r['collective_reference'], *delta, *expected,
                                   np.max(np.abs(delta - expected))])
    assert len(result) == 192 and len(peaks) == 12
    assert all(r[7] > 0 > r[8] and r[9] > -r[10] > 0 for r in result)
    for group in ('curvature', 'matched'):
        mx = max([r[-1] for r in result if r[0] == group and r[3] == 96] +
                 [r[-1] for r in peaks if r[0] == group and r[2] == 96])
        print(group, 'maximum absolute difference at order 96 in um/N', mx, flush=True)
        assert mx < 5.e-5
    save(folder / 'damping.csv',
         'elements frequency_Hz alpha_curvature_s_inv alpha_assembled_s_inv relative_ppm', coef)
    fields = 'self cross original_P original_Q original_self original_cross max_abs_um_N'
    save(folder / 'switch.csv', 'calibration elements H modes speed_rad_s upper_source '
         'collective_source P_gap Q_gap ' + fields, result)
    save(folder / 'peaks.csv', 'calibration elements modes speed_rad_s sector carrier_rad_s '
         'P Q ' + fields, peaks)


def quadrature(folder):
    from scipy.sparse import issparse
    from scipy.sparse.linalg import norm as sparse_norm
    sys.path.insert(0, str(G / 'extension'))
    import second_rotor
    import ports
    import modal_check
    rows = []
    for div in (8, 12):
        a = ports.assemble_rotor(div)
        b = second_rotor.beam(5, div)
        rule = modal_check.leggauss
        def eight(count):
            if count != 6:
                raise ArithmeticError('Unexpected number of Gauss points')
            return rule(8)
        try:
            modal_check.leggauss = eight
            c = ports.assemble_rotor(div)
        finally:
            modal_check.leggauss = rule
        for method, result in [('rule', c), ('assembly', b)]:
            for key in ['M', 'K', 'S', 'G', 'H', 'bare', 'alpha', 'rest_slope']:
                size = sparse_norm if issparse(a[key]) else norm
                error = size(a[key] - result[key]) / size(a[key])
                limit = 2.e-11 if key in ('M', 'K', 'S', 'G', 'H') else 2.e-4
                if not 0 <= error < limit:
                    raise ArithmeticError((div, method, key, error))
                rows.append([48*div, method, key, error, a['bare']/(2*np.pi),
                             result['bare']/(2*np.pi)])
    save(folder / 'quadrature.csv',
         'elements comparison quantity relative_difference six_Hz eight_Hz', rows)


def output():
    if len(sys.argv) != 2:
        raise ValueError('Supply an output directory')
    out = Path(sys.argv[1]).resolve()
    package = G.parents[1]
    if out.is_relative_to(package) or package.is_relative_to(out):
        raise ValueError('Choose a directory outside the inputs')
    out.mkdir(parents=True, exist_ok=False)
    return out


if __name__ == '__main__':
    target = output()
    contacts(target)
    contrasts(target)
    quadrature(target)
