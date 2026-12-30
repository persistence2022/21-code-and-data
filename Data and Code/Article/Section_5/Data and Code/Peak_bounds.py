from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from Receptances import table, write, check, figures, sources


def bounded_sectors():
    rows = table(figures / "Figure_10" / "data" / "channels.csv")
    assert len(rows) == 792
    data = {(int(r["owner"]), int(r["route"]), float(r["speed"]), int(r["sector"])): r for r in rows}
    assert len(data) == len(rows)
    speeds = sorted(set(float(r["speed"]) for r in rows))
    ranking = []
    for i in range(2):
        winners = []
        for speed in speeds:
            r = {s: data[2, i, speed, s] for s in (1, 2, 3)}
            lead = max(r, key=lambda s: float(r[s]["low"]))
            margin = float(r[lead]["low"]) - max(float(r[s]["high"]) for s in r if s != lead)
            assert margin > 0
            ranking.append(dict(path="PQ"[i], speed=speed, leader=lead, margin=margin,
                                gap_low=float(r[3]["low"]) - float(r[1]["high"]),
                                gap_high=float(r[3]["high"]) - float(r[1]["low"])))
            winners.append(lead)
        print("Path", "PQ"[i], "sector counts", dict(Counter(winners)))
    write("Sector_ordering.csv", ranking)
    band = table(sources / "Sector_bounds.csv")
    groups = defaultdict(list)
    for r in band:
        key = tuple(r[t] for t in ["n_el", "H", "speed", "route"])
        groups[key].append(r)
        check(abs(float(r["mbc"]) / float(r["full"]) - 1), r["rel"], 1e-13)
    assert len(groups) == 64
    independent = []
    for key, records in groups.items():
        assert len(records) == 3
        lead = max(records, key=lambda t: float(t["lower"]))
        assert float(lead["lower"]) > max(float(t["upper"]) for t in records if t is not lead)
        mb = max(records, key=lambda t: float(t["mbc"]))
        assert lead["sector"] == mb["sector"]
        independent.append(dict(elements=key[0], H=key[1], speed=key[2], path="PQ"[int(key[3])],
                                leader=lead["sector"], multiblade=mb["sector"],
                                largest_relative_difference=max(float(v["rel"]) for v in records)))
    write("Coordinate_comparison.csv", independent)
    print("Coordinate comparisons", len(groups), "largest relative difference", max(float(r["rel"]) for r in band))
    initial = {int(x["owner"]): x for x in table(sources / "Individual_and_joint.csv")}
    allsets = []
    for ref in table(sources / "Speed_sets.csv"):
        intervals = int(ref["intervals"]) or 1
        members = sorted({1.0} | {float(Fraction(75 * intervals + 52 * j, 100 * intervals)) for j in range(intervals + 1)})
        assert len(members) == int(ref["speeds"])
        def upper(owner, route):
            return max(float(data[owner, route, v, s]["high"]) for v in members for s in (1, 2, 3))
        scale = min([1.0] + [float(initial[i]["upper"]) / upper(i, i) for i in (0, 1)])
        lower = (max(1.0, float(initial[2]["lower"]) * scale) - 1) * 100
        high = (max(upper(2, i) / float(initial[i]["lower"]) for i in (0, 1)) - 1) * 100
        check(lower, ref["inherited_lower_pct"], 1e-9)
        check(high, ref["candidate_upper_pct"], 1e-9)
        allsets.append(dict(count=len(members), scale=scale, loss_lower_pct=lower, loss_upper_pct=high))
    write("Nested_speeds.csv", allsets)


def transfers():
    folder = figures / "Figure_12" / "data"
    presets = table(folder / "controls.csv")
    raw = table(sources / "Path_peaks.csv")
    bands = defaultdict(list)
    for v in table(sources / "Exchange_bands.csv"):
        bands[v["model"], v["run"]].append(v)
    assert len(raw) == len(bands) == 64
    cmd = defaultdict(list)
    for x in raw:
        b = bands[x["model"], x["scan"]]
        assert len(b) == 9 and len({(r["sector"], r["Omega"]) for r in b}) == 9
        lo, hi = (max(float(r[t]) for r in b) for t in ("lo", "hi"))
        check(lo, x["gain_low"])
        check(hi, x["gain_high"])
        lower = 100 * max(0, lo / float(x["best_hi"]) - 1)
        upper = 100 * (hi / float(x["best_lo"]) - 1)
        check(lower, x["loss_low_pct"])
        check(upper, x["loss_high_pct"])
        cmd[x["model"], int(x["method"])].append((lower, upper, float(x["k_kNm"]), float(x["d_kNsm"])))
    out = []
    for t in sorted({r["target"] for r in presets}):
        for j, r in enumerate(v for v in presets if v["target"] == t):
            arr = cmd[t, j]
            assert len(arr) == 2
            for _, _, k, d in arr:
                check(k, r["k_kNm"])
                check(d, r["d_kNsm"])
            a, b = (max(q) for q in list(zip(*arr))[:2])
            check(a, r["lower_pct"], 1e-9)
            check(b, r["upper_pct"], 1e-9)
            if r["test"] == "display":
                assert b <= float(r["displayed_upper_pct"])
            out.append(dict(receiver=t, k_source=r["k_source"], d_source=r["d_source"],
                            setting=r["test"], lower_pct=a, upper_pct=b))
    assert len(out) == 32
    write("Exchanges.csv", out)
    cells = {r["case"]: r for r in table(folder / "cells.csv")}
    matrix = table(folder / "matrix.csv")
    assert {(q["source"], q["target"]) for q in matrix} == set(product(cells, repeat=2))
    comparisons = []
    for q in matrix:
        rec = cells[q["target"]]
        check(float(cells[q["source"]]["k_kNm"]), q["k_kNm"])
        check(float(cells[q["source"]]["d_kNsm"]), q["d_kNsm"])
        a = max(0., float(q["low_pct"]) - float(rec["upper_pct"]))
        b = float(q["high_pct"]) - float(rec["lower_pct"])
        check(a, q["extra_low_pp"], 1e-9)
        check(b, q["extra_high_pp"], 1e-9)
        comparisons.append(dict(source=q["source"], receiver=q["target"], lower_pp=a, upper_pp=b))
    write("Additional_loss.csv", comparisons)
    def loss(k):
        return float(cells[k]["lower_pct"]), float(cells[k]["upper_pct"])
    def minus(x, y):
        return x[0] - y[1], x[1] - y[0]
    effects = dict(gravity_given_no_tower=minus(loss("G1T0"), loss("G0T0")),
                   gravity_given_tower=minus(loss("G1T1"), loss("G0T1")),
                   tower_given_no_gravity=minus(loss("G0T1"), loss("G0T0")),
                   tower_given_gravity=minus(loss("G1T1"), loss("G1T0")))
    effects["interaction"] = minus(effects["gravity_given_tower"], effects["gravity_given_no_tower"])
    for v in table(folder / "effects.csv"):
        if v["setting"] == "retuned":
            a, b = effects[v["effect"]]
            check(a, v["lower_pp"], 1e-9)
            check(b, v["upper_pp"], 1e-9)
    write("Retuned_effects.csv", [dict(effect=k, lower_pp=a, upper_pp=b) for k, (a, b) in effects.items()])
    readings = table(sources / "Stationary_readings.csv")
    gaps = []
    for data in table(folder / "preload.csv"):
        key = data["condition"]
        x, y = sorted((r for r in readings if r["condition"] == key), key=lambda q: int(q["role"]))
        z = dict(condition=key, tension_kN=float(x["tension_N"]) / 1000)
        for var, name in zip(("beta", "Caa", "Cta"), ("beta_ppm", "A_ppm", "R_ppm")):
            z[name] = (float(x[var]) / float(y[var]) - 1) * 1e6
            check(z[name], float(data[var + "_signed_pct"]) * 1e4, 1e-8)
        gaps.append(z)
    write("Pretension_readings.csv", gaps)
    print("Joint setting comparisons", len(out), "receiving path peaks", len(raw), "sector bands", sum(map(len, bands.values())))


if __name__ == "__main__":
    bounded_sectors()
    transfers()
