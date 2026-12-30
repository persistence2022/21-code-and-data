import sys
from fractions import Fraction

from curvature_study import G, beam, damping, output, tab

sys.path.insert(0, str(G))
import cross_grid as cg
import peak_budget


class Archive:
    def __truediv__(self, name):
        return G if name == 'run' else G / name


def recalibrate(m, alpha):
    for systems in m.rot.system:
        for model in systems.values():
            model.alpha = alpha
            model.b['alpha'] = alpha
    rebuilt = m.z.model.alternative

    def alternative(i, om):
        model = rebuilt(i, om)
        model.alpha = alpha
        return model

    m.z.model.alternative = alternative
    m.rot.tol = 1.e-8
    m.rot.cut_tol = 4.e-8


def bounds(m):
    z = m.rot
    z.bound(0, m.seed)
    cg.export_reference(z, m.root)
    latest, = tab(m.root / 'optimum.csv')
    m.ref = cg.limits_at(latest)
    qrow = tab(G / 'peak_results' / m.label / 'denominators.csv')[1]
    qpt = cg.parameters(qrow)
    _, high, lines, *_ = z.scan(1, qpt)
    assert high < float(m.ref[0])
    cg.write(m.root / 'Q_bands.csv', lines)
    for i in range(2):
        z.estimates[i] = tuple(map(float, m.ref))
    return dict(grid=m.g, case=m.label, alpha_s_inv=z.system[0][.75].alpha,
                lower_P=float(m.ref[0]), upper_P=float(m.ref[1]),
                Q_setting_k=qpt[0], Q_setting_d=qpt[1], upper_Q=high)


def test_command(m, folder, pt, radius, proposal):
    sub = folder / m.g
    sub.mkdir(parents=True)
    cg.fresh_controls(m, sub, pt)
    metrics = tab(sub / 'metric.csv')
    assert len(metrics) == 12
    ceiling = max(float(s['rho_ceiling']) for s in metrics)
    assert ceiling < 1.
    data = tab(sub / 'slabs.csv')
    result, allbands, details = [], [], []
    for i in [0, 1]:
        inc = max(Fraction(t['increment']) for t in data if int(t['route']) == i)
        box = {}
        for j, key in enumerate(cg.CORNERS):
            point = cg.realized(pt, key, radius)
            row, lines, _ = cg.scan_vertex(m, i, point, proposal, 2000 + i*10 + j)
            details.append(row)
            allbands.extend(lines)
            box[key] = cg.rownum(row, 'gain_low', 'gain_high')
        lead, gap, strict, bound = cg.winner(box, inc)
        assert strict and lead == cg.SIGNS[i][:2]
        lo, hi, decision = cg.decide(box[lead][0], bound, m.ref)
        result.append(dict(case=m.label, grid=m.g, route=i, ppm=radius,
                           k_kNm=pt[0], d_kNsm=pt[1], u=lead[0], v=lead[1],
                           gap=cg.disp(gap), four_remainders=cg.disp(4*inc),
                           lower_ppm=cg.disp(lo), upper_ppm=cg.disp(hi),
                           decision=decision, multiplier_bound=ceiling))
        print(m.label, m.g, i, float(lo), float(hi), decision, flush=True)
    assert len(details) == 8 and len(allbands) == 72
    cg.write(sub / 'corners.csv', details)
    cg.write(sub / 'channels.csv', allbands)
    cg.write(sub / 'decision.csv', result)
    return result


def evaluate(base, label, alphas):
    folder = base / label / 'joint'
    models, refs, verdict = {}, [], []
    for g in ('C', 'F'):
        m = cg.create(Archive(), base / label, label, g)
        recalibrate(m, alphas[g])
        refs.append(bounds(m))
        models[g] = m
    tr = tab(G / 'cross_results' / label / 'joint/trials.csv')[-1]
    radius = int(tr['ppm'])
    command = (tr['k_kNm'], tr['d_kNsm'])
    proposal = cg.propose(models, folder, 'joint')
    assert radius < float(proposal[0]['ppm']) < radius + 1
    for i, row in enumerate(proposal):
        m = models[row['grid']]
        div, _, _ = cg.specs(label, m.g)
        m.basis = cg.cc.roots(div, G)
        om = float(row['Omega'])
        independent = cg.cc.assemble(m.basis, m.base, i, om)
        independent.alpha = alphas[m.g]
        m.points = {(i, om): independent}
    right = cg.exclude(models, folder, proposal)
    assert right == radius + 1
    domain = tab(folder / 'domains.csv')[-1]
    assert int(domain['pending']) == 0 and int(domain['excluded']) == 1
    for m in models.values():
        verdict.extend(test_command(m, folder, command, radius, proposal))
    assert len(verdict) == 4 and all(r['decision'] == 'pass' for r in verdict)
    summary = dict(case=label, pass_ppm=radius, fail_ppm=right,
                   local_ppm=proposal[0]['ppm'], leaves=domain['leaves'],
                   excluded_minimum=domain['minimum'],
                   smallest_pass_margin_ppm=-max(float(r['upper_ppm']) for r in verdict))
    return refs, verdict, summary


def main(out):
    alphas = {key: damping(beam(div)) for key, div in [('C', 12), ('F', 16)]}
    refs, corners, summaries = [], [], []
    for level in ['0', '100', '500']:
        label = 'n576_H8_load' + level
        r, c, summary = evaluate(out, label, alphas)
        refs.extend(r)
        corners.extend(c)
        summaries.append(summary)
    cg.write(out / 'references.csv', refs)
    cg.write(out / 'decisions.csv', corners)
    cg.write(out / 'radii.csv', summaries)


if __name__ == '__main__':
    main(output())
