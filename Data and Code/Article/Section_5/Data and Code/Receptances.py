from pathlib import Path
import csv
from itertools import product
import numpy as np
from numpy.linalg import norm, solve

root = Path(__file__).resolve().parent
sources = root / "Inputs"
figures = root.parent / "Figures"
output = root / "Rendered" / "Analysis"


def table(path):
    with path.open("r", encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write(name, rows):
    output.mkdir(parents=True, exist_ok=True)
    with (output / name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def check(actual, expected, tolerance=1e-8):
    np.testing.assert_allclose(actual, float(expected), rtol=0.0, atol=tolerance)
    return abs(actual - float(expected))


def symmetric_part(x):
    return (x + x.T) / 2


def parameters(row):
    h = int(row["H"])
    orders = np.arange(-h, h + 1)
    l = (0, 1, -1)[int(row["sector"]) - 1]
    admitted = orders[(orders + l) % 3 == 0]
    carrier = float(row["omega"])
    rotor = float(row["Omega"])
    nu = carrier + rotor * orders
    mu = carrier + rotor * admitted
    mt, dt, kt, kc, mc, mi = (float(row[key]) for key in ("M_T", "D_T", "K_T", "k_c", "m_c", "m_i"))
    k, d = 1000 * float(row["k_kNm"]), 1000 * float(row["d_kNsm"])
    adjacent = (np.abs(orders[:, None] - admitted) == 1).astype(float)
    tower = kt - mt * mu**2 + 1j * dt * mu
    alpha = kc - 2 * mc * nu**2
    beta = kc + mc * nu**2
    device = kc + k - (mi + 2 * mc) * nu**2 + 1j * d * nu
    return adjacent, mu, tower, alpha, beta, device


def condense(beam, p):
    adjacent, mu, tower, alpha, beta, device = p
    n = len(alpha)
    R = 0.75 * mu**4 / tower
    incidence = np.zeros((3 * n, len(mu)))
    incidence[2::3] = adjacent
    feedback = (incidence * R) @ incidence.T
    coupled = solve(np.eye(3 * n) - beam @ feedback, beam)
    H = coupled[::3, ::3]
    A = coupled[1::3, 1::3]
    C = coupled[::3, 1::3]
    Z = np.diag(alpha - beta**2 / device)
    W = solve(np.eye(n) + Z @ A, Z)
    Y = H - C @ W @ C.T
    return H, A, C, W, Y


def retain_coordinates(beam, p):
    adjacent, mu, tower, alpha, beta, device = p
    n = len(device)
    t = 3 * n
    b = 4 * n
    size = b + len(tower)
    lhs = np.eye(size, dtype=complex)
    rhs = np.zeros((size, n), dtype=complex)
    rhs[:t] = beam[:, ::3]
    lhs[:t, 1:t:3] += beam[:, 1::3] * alpha
    lhs[:t, t:b] = -beam[:, 1::3] * beta
    lhs[:t, b:] = -(beam[:, 2::3] @ adjacent) * mu**2 / 2
    lhs[t:b, 1:t:3] = -np.diag(beta)
    lhs[t:b, t:b] = np.diag(device)
    lhs[b:, 2:t:3] = -1.5 * mu[:, None]**2 * adjacent.T
    lhs[b:, b:] = np.diag(tower)
    scale = np.max(abs(lhs), axis=0)
    scaled = lhs / scale
    weight = np.max(abs(scaled), axis=1, keepdims=True)
    x = solve(scaled / weight, rhs / weight) / scale[:, None]
    return x[:t:3]


def signed_gain(ports, row):
    p = parameters(row)
    a, b = [condense(v, p) for v in ports]
    h, ap, cp, wp, yp = a
    hq, aq, cq, wq, yq = b
    assert norm(h - hq) < 1e-10 * norm(h)
    da = symmetric_part(cq @ wq @ (ap - aq) @ wp @ cp.T)
    dc = -symmetric_part((cp - cq) @ wp @ cp.T + cq @ wq @ (cp - cq).T)
    mid = int(row["H"])
    xp, xq = yp[:, mid], yq[:, mid]
    gp, gq = norm(xp), norm(xq)
    direction = (xp + xq) / (gp + gq)
    def project(matrix):
        return float(np.vdot(direction, matrix[:, mid]).real * 1e6)
    sa, sc = project(da), project(dc)
    total = float((gp - gq) * 1e6)
    mismatch = abs(total - sa - sc) / (1e6 * (gp + gq))
    assert mismatch < 1e-10
    difference = max(norm(retain_coordinates(v, p) - y) / norm(y) for v, y in zip(ports, (yp, yq)))
    assert difference < 1e-10
    return dict(P_um_N=float(gp * 1e6), Q_um_N=float(gq * 1e6), A_um_N=sa, C_um_N=sc,
                delta_um_N=total, gain_residual=mismatch, matrix_relative=difference)


def ports():
    data = figures / "Figure_11" / "data"
    cases = table(sources / "Port_conditions.csv")
    sweep = table(data / "port_sweep.csv")
    values = []
    errors = []
    near = {}
    with np.load(sources / "Blade_receptances.npz", allow_pickle=False) as file:
        assert len(file.files) == len(cases) == 356
        for row in cases:
            idx = int(row["index"])
            arr = file[f"U{idx:03d}"]
            size = (2 * int(row["H"]) + 1) * 3
            assert arr.shape == (2, size, size) and np.all(np.isfinite(arr))
            z = signed_gain(arr, row)
            values.append(dict(**row, **z))
            if row["group"] == "band":
                ref = sweep[idx - 1]
                for k in ["Omega", "omega", "sector", "d_kNsm", "k_kNm"]:
                    check(float(row[k]), ref[k], 1e-11)
                for k in ["P_um_N", "Q_um_N", "A_um_N", "C_um_N", "delta_um_N"]:
                    errors.append(check(z[k], ref[k]))
            else:
                code = (int(row["elements"]), int(row["H"]), float(row["Omega"]),
                        int(row["sector"]), row["reference"])
                assert code not in near
                near[code] = z
    assert len(sweep) == 324 and len(near) == 32
    write("Gain_components.csv", values)
    comparison = []
    items = table(data / "contrast_check.csv")
    band = table(sources / "Sector_bounds.csv")
    for ref in items:
        case = int(ref["elements"]), int(ref["H"]), float(ref["Omega"])
        a = near[case + (3, ref["upper_reference"])]
        b = near[case + (1, ref["collective_reference"])]
        r = {k: ref[k] for k in ("elements", "H", "Omega", "upper_reference", "collective_reference")}
        for name, key in [("fixed_P", "P_um_N"), ("fixed_Q", "Q_um_N"), ("self_contrast", "A_um_N"),
                          ("cross_contrast", "C_um_N"), ("net_fixed", "delta_um_N")]:
            r[name] = a[key] - b[key]
        peaks = {(int(d["route"]), int(d["sector"])): d for d in band
                 if (int(d["n_el"]), int(d["H"]), float(d["speed"])) == case}
        assert len(peaks) == 6
        for label, opposite in [("lower", "upper"), ("upper", "lower")]:
            r["peak_shift_" + label] = (float(peaks[0, 3][label]) - float(peaks[0, 1][opposite])
                                        - float(peaks[1, 3][opposite]) + float(peaks[1, 1][label]))
            r["frequency_adjustment_" + label] = r["peak_shift_" + label] - r["net_fixed"]
        for key, val in r.items():
            if not isinstance(val, str):
                errors.append(check(val, ref[key]))
        comparison.append(r)
    assert len(comparison) == 32
    write("Sector_contrasts.csv", comparison)
    print("Carrier pairs", len(cases), "gap contrasts", len(comparison))
    print("Largest absolute change from plotted data in micrometres per newton", max(errors))
    subset = [r for r in values if r["group"] == "switch" or r["peak"] == "1"]
    assert len(subset) == 34
    print("Largest relative matrix difference over 34 paired checks", max(r["matrix_relative"] for r in subset))
    print("Largest relative matrix difference over all 356 pairs", max(r["matrix_relative"] for r in values))
    print("Largest normalized gain residual", max(r["gain_residual"] for r in values))


if __name__ == "__main__":
    ports()
