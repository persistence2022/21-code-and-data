import numpy as np
from spectral_angles import require, cubic_bounds

GRID = 512
MARGIN = 4.e-11
LIMIT = 14


def direction(rows, grid=GRID):

    m = np.arange(rows.shape[1], dtype=float)
    theta = (2. * np.pi / grid) * np.argmax(abs(np.fft.ifft(rows, n=grid, axis=1)), axis=1)
    for _ in range(3):
        waves = np.exp(1j * theta[:, None] * m)
        val = waves * rows
        f = val.sum(axis=1)
        df = val @ (1j * m)
        ddf = val @ (-m * m)
        slope = (df * f.conjugate()).real
        curve = (ddf * f.conjugate()).real + abs(df)**2
        use = (curve < 0.) & (np.abs(slope) <= np.abs(curve) * (2. * np.pi / grid))
        theta[use] -= slope[use] / curve[use]
    unit = np.exp(1j * theta[:, None] * m)
    phase = np.angle((unit * rows).sum(axis=1))
    return unit * np.exp(-1j * phase[:, None])


def controls(Z, error, keep, grid=GRID):






    require(Z.shape[1] == keep.shape[1] and keep.dtype == bool and
            error >= 0 and np.isfinite(error), 'Control inputs')
    projected = direction(Z[0] * keep, grid) * keep
    low = np.real(projected @ Z.T)
    size = np.max(np.abs(Z).sum(1))
    high = np.empty_like(low)
    for start in range(0, len(keep), 12):
        sl = slice(start, start + 12)
        raw = (keep[sl, None, :] * Z[None, :, :]).reshape(-1, Z.shape[1])
        high[sl] = cubic_bounds(raw, grid)[1].reshape(-1, len(Z))
    low -= error + MARGIN * size
    high += error + MARGIN * size
    require(np.isfinite(low).all() and np.isfinite(high).all() and np.all(low <= high),
            'Control support or phase cap')
    return low, high


def quotient(A, B):






    pa, pb = A
    qa, qb = B
    require(pa.shape == pb.shape == qa.shape == qb.shape and pa.ndim == 2
            and (pa <= pb).all() and (qa <= qb).all(), 'Matched controls required')
    ok = (pa > 0.).all(axis=1) & (qa > 0.).all(axis=1)
    answers = np.full((len(pa), 4), np.nan)
    if np.any(ok):
        x, y, a, b = (v[ok] for v in (pa, pb, qa, qb))
        answers[ok] = np.column_stack(((x / b).min(1), (y / a).max(1),
                                       x.min(1) / b.max(1), y.max(1) / a.min(1)))
        g, h, u, v = answers[ok].T
        require(np.all((0. < u) & (u <= g) & (g <= h) & (h <= v)), 'Ratio inclusion')
    return ok, 1.e6 * (answers - 1.)


def test():

    import math
    from spectral_angles import circle_max
    rng = np.random.default_rng(872310)
    L = 7
    masks = np.array([[True] * L, [False, False, True, True, False, True, False],
                      [False, False, False, True, False, False, False],
                      [False, True, False, True, False, False, False]])
    x = np.zeros((10, L), complex)
    x[:, 3] = np.linspace(2., 4., 10)
    ok, band = quotient(controls(x * 1.00025, 0., masks), controls(x, 0., masks))
    require(ok.all() and ((band[:, 0] < 250.) & (band[:, 1] > 250.)
            & (band[:, 2] < 0.) & (band[:, 3] > 0.)).all(), 'Proportional response')
    ok, _ = quotient(controls(x, 0., masks), controls(x, 6., masks))
    require(not ok.any(), 'Denominator positivity')
    count = 0
    for _ in range(10):
        def example():
            t = rng.normal(size=x.shape) + 1j * rng.normal(size=x.shape)
            return x + .035 * t
        P, Q = example(), example()
        good, b = quotient(controls(P, 0., masks), controls(Q, 0., masks))
        require(good.all(), 'Synthetic case positivity')
        for s in np.linspace(0., 1., 13):
            weights = np.array([math.comb(9, i) * s**i * (1.-s)**(9-i) for i in range(10)])
            for k, m in enumerate(masks):
                ratio = circle_max((weights @ P)*m)[0] / circle_max((weights @ Q)*m)[0]
                require(b[k, 0] <= 1.e6*(ratio-1.) <= b[k, 1], 'Tested ratio outside interval')
                count += 1
    print('Checked proportional control ratios, loss of positivity and', count, 'sampled ratios')
    return count


if __name__ == '__main__':
    test()

