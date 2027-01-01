from functools import lru_cache
import math
import numpy as np
from numpy.linalg import norm


def ensure(ok, message):
    if not ok:
        raise ValueError(message)


@lru_cache(None)
def kinematics(H):

    n = np.arange(-H, H + 1)
    angles = 2.0 * np.pi * np.arange(3) / 3.0
    z = np.exp(1j * angles)
    C = (z[:, None, None] * np.eye(len(n), k=-1)
         + z.conj()[:, None, None] * np.eye(len(n), k=1)) / 2.0
    return n, angles, C


def multiply_by_cosine(u, H):

    n, phi, _ = kinematics(H)
    L = 2 * H + 5
    x = np.zeros((3, L) + u.shape[2:], complex)
    x[:, n % L] = u
    cosines = np.cos(phi[:, None] + 2.0 * np.pi * np.arange(L) / L)
    a = np.fft.ifft(x, axis=1)
    a *= cosines.reshape((3, L) + (1,)*(x.ndim-2))
    return np.fft.fft(a, axis=1)[:, n % L]


def drive(phi, sector):
    ensure(sector in (0, 1, 2), 'Expected collective, lower or upper travelling load')
    return np.exp(1j * (0, 1, -1)[sector] * phi) / math.sqrt(len(phi))


def real_operator(a, G):

    z = np.ascontiguousarray(a).reshape(-1, G.shape[0])
    both = np.vstack((z.real, z.imag)) @ G
    m = len(z)
    return (both[:m] + 1j*both[m:]).reshape(a.shape)


def solve_physical(y, par, inertia_kg, k, d, sector, w, *, misplaced=False, state=False, external=False, amplitudes=None):

    H = int(y.N)
    n, angles, C = kinematics(H)
    L = len(n)
    nu = w + n * y.om
    sq = nu**2
    tip, cable, tower = y.full_P.T
    G = np.ascontiguousarray(y.full_G)
    D = 1.0 / (1.0 + (1j*y.alpha*nu - sq)[:, None]*y.full_mu)
    kc, mc = par.kc, par.mc
    coupling = kc + mc * sq

    terminal = k + kc + 1j*nu*d - (inertia_kg + 2.0*mc)*sq
    factor = coupling / terminal
    impedance = kc - 2.0*mc*sq - coupling*factor
    Da = D * cable
    correction = impedance / (1.0 + impedance*(Da @ cable))

    def blade_inverse(load):
        ans = D * load
        return ans - ((ans @ cable)*correction)[..., None]*Da


    response = blade_inverse(tower)
    W = C.reshape(3*L, L) * sq[None, :]
    back = W.conj().T.copy()
    if misplaced:
        back = C.reshape(3*L, L).conj().T * np.tile(sq, 3)[None, :]
    diag = par.KT - par.MT*sq + 1j*par.CT*nu
    R = np.diag(diag) - back @ (np.tile(response @ tower, 3)[:, None]*W)
    transfer = np.linalg.solve(R, back)

    def unmodulated(rhs):
        q0 = blade_inverse(rhs)
        tower_amp = transfer @ (q0 @ tower).ravel()
        q0 += (W @ tower_amp).reshape(3, L, 1)*response
        return q0, tower_amp

    force = np.zeros((3, L, len(tip)), complex)
    values = drive(angles, sector) if amplitudes is None else np.asarray(amplitudes, complex)
    ensure(values.shape == (3,) and norm(values) > 0., 'Three blade loads required')
    force[:, H] = values[:, None]*tip
    scale = norm(tip)*norm(values)
    base, tower0 = unmodulated(force)
    extra = C[:, :, H].T @ values if external else np.zeros(L, complex)
    if external:
        direct = np.linalg.solve(R, extra)
        tower0 += direct
        base += (W @ direct).reshape(3, L, 1)*response

    def gravity(q):
        return C @ real_operator(q, G)



    q, tower_amp = base.copy(), tower0.copy()
    delta = base
    method = 'series'
    for iterations in range(1, 25):
        load = gravity(delta)
        delta, tx = unmodulated(load)
        q += delta
        tower_amp += tx
        if norm(delta) <= 2.e-14*norm(q) and norm(load) <= 2.e-14*scale:
            break
    else:
        from scipy.sparse.linalg import LinearOperator, gmres
        method = 'Krylov'
        steps = []

        def apply(v):
            return v - unmodulated(gravity(v.reshape(force.shape)))[0].ravel()

        A = LinearOperator((force.size, force.size), matvec=apply, dtype=complex)
        result, info = gmres(A, base.ravel(), rtol=8.e-15, atol=0., restart=20,
                             maxiter=10, callback=steps.append, callback_type='pr_norm')
        ensure(not info, ('Krylov iteration', info))
        q, tower_amp = unmodulated(force + gravity(result.reshape(base.shape)))
        if external:
            tower_amp += direct
            q += (W @ direct).reshape(3, L, 1)*response
        iterations += len(steps)

    b = q @ cable
    stroke = b * factor
    elastic = kc * (b - stroke)
    outputs = np.array([(q @ tip)*1.e6, elastic, stroke*1.e6])
    if state:
        return q, stroke, tower_amp


    p = elastic - mc * sq*(2.0*b + stroke)
    tank = (k + 1j*d*nu - inertia_kg*sq)*stroke - elastic - mc*sq*(b+2.0*stroke)
    gravity_check = multiply_by_cosine(real_operator(q, G), H)
    acc = multiply_by_cosine(np.tile(-sq*tower_amp, (3, 1)), H)
    blade = q*(1.0 + (1j*y.alpha*nu - sq)[:, None]*y.full_mu)
    blade += p[..., None]*cable + acc[..., None]*tower
    blade -= gravity_check + force
    hub = multiply_by_cosine(q @ tower, H).sum(axis=0)
    tower_left = diag*tower_amp
    tower_right = sq*hub + extra
    tower_scale = max(1.0, norm(tower_left), norm(tower_right))
    errors = (norm(blade)/scale, norm(tank)/norm(elastic),
              norm(tower_left-tower_right)/tower_scale)
    ensure(np.isfinite(outputs).all() and np.isfinite(errors).all(), 'Finite physical coefficients')
    return outputs, method, iterations, errors


def dense(y, par, inertia_kg, k, d, sector, w, *, external=False, amplitudes=None):

    H = y.N
    n, phi, _ = kinematics(H)
    L, m = len(n), len(y.full_mu)
    N = 3*L*(m+1)
    M = np.zeros((N+L, N+L),complex)
    f = np.zeros(N+L,complex)
    tip, a, h = y.full_P.T
    nu = w + y.om*n
    sq = nu**2
    mc, kc = par.mc, par.kc
    M[N:, N:] = np.diag(par.KT - par.MT*sq + 1j*par.CT*nu)
    points = 2*np.pi*np.arange(9*L)/(9*L)
    E = np.exp(1j*np.outer(points,n))
    values = drive(phi, sector) if amplitudes is None else np.asarray(amplitudes, complex)
    for j, off in enumerate(phi):
        if external:
            f[N:] += E.conj().T @ (np.cos(points + off)*values[j])/len(points)
        C = E.conj().T @ (np.cos(points + off)[:,None]*E) / len(points)
        for i in range(L):
            pos = (j*L+i)*(m+1)
            b, s = slice(pos, pos+m), pos+m
            M[b,b] = (np.diag(1+(1j*y.alpha*nu[i]-sq[i])*y.full_mu)
                       + (kc-2*mc*sq[i])*np.outer(a,a))
            M[b,s] = M[s,b] = -(kc+mc*sq[i])*a
            M[s,s] = k + kc + 1j*d*nu[i] - (inertia_kg+2*mc)*sq[i]
            if n[i]==0:
                f[b] = values[j]*tip
            for t in range(L):
                z = (j*L+t)*(m+1)
                M[b,z:z+m] -= C[i,t]*y.full_G
                M[b,N+t] -= h*C[i,t]*sq[t]
                M[N+t,b] -= h*C[t,i]*sq[t]
    x = np.linalg.solve(M, f)
    block = x[:N].reshape(3,L,m+1)
    return block[:,:,:m], block[:,:,-1], x[N:]


def unit():
    from types import SimpleNamespace as obj
    rng = np.random.default_rng(215021)
    ntests, largest, negative = 0, 0., []
    for H in (1,2,4):
        n,phi,C = kinematics(H)
        B = np.column_stack([drive(phi,j) for j in range(3)])
        ensure(norm(B.conj().T @ B - np.eye(3)) < 2.e-15, 'Load basis')
        amp = rng.normal(size=(3,len(n),6)) + 1j*rng.normal(size=(3,len(n),6))
        ensure(norm(C @ amp-multiply_by_cosine(amp,H))<3.e-14, 'Phase multiplication')
        m = 5
        t = rng.standard_normal(m)
        a = 7.e-4*rng.standard_normal(m)
        h = rng.standard_normal(m)*0.09
        g = rng.standard_normal((m,m))
        g = (g.T+g)*.003
        mu = np.linspace(.04,.0002,m)
        p = obj(kc=4.e5,mc=.7,MT=7.,KT=410.,CT=3.)
        parts = (13.,4.5e4,7.2e3)
        for mode in ('decoupled','no_tower','no_gravity','coupled'):
            y = obj(N=H,om=1.27,full_mu=mu,alpha=.04,
                    full_G=g if mode in ('no_tower','coupled') else g*0,
                    full_P=np.array([t,a,h if mode in ('no_gravity','coupled') else h*0]).T)
            for j in range(3):
                for w in (2.15, 6.87):
                    key = (y,p,*parts,j,w)
                    actual = solve_physical(*key,state=True)
                    target = dense(*key)
                    for component,(u,v) in enumerate(zip(actual,target)):
                        err = norm(u-v)/max(1.e-11,norm(v),norm(actual[0])*1.e-3)
                        ensure(err<1.e-9,('Full matrix',mode,H,j,w,component,err))
                        largest=max(largest,err)
                    if mode=='decoupled':
                        ensure(norm(actual[0][:,n!=0])==0 and norm(actual[2])==0,'Unforced sidebands')
                    if mode=='coupled' and j==1:
                        wrong = solve_physical(*key,misplaced=True,state=True)[0]
                        rev = solve_physical(y,p,*parts,2,w,state=True)[0]
                        diffs = [norm(alt-target[0])/norm(target[0])
                                 for alt in (wrong,rev,actual[0]*math.sqrt(3.))]
                        ensure(min(diffs)>1.e-6,('Negative control',diffs))
                        negative.extend(diffs)
                    ntests += 1
    print('Dense three-blade cases',ntests,'largest error',largest,
          'negative controls',len(negative),'least response to a control',min(negative),flush=True)
    return ntests,largest,min(negative)


if __name__=='__main__':
    unit()
