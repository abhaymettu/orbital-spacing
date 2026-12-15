"""Reconcile the plots against every usable period fit by bottleneck path minimization.

A good fit identifies a star. It emphatically does not establish which publication or
measurement supplied each value. A whole host either matches or it does not.
"""

from candidates import records, asof, usable, byperiod, blocks, ratios, DATE
from pathlib import Path
import csv, math, json, itertools, statistics
from collections import defaultdict, Counter


def kics():
    names = defaultdict(set)
    for r in csv.DictReader(open("raw/keplernames.csv")):
        if r["kepid"]:
            names[r["pl_name"]].add(r["kepid"])
    return names


def accepted(r):
    return usable(r) and r["cb_flag"] != "1"


def prering(ps):
    order = byperiod(ps)
    series = []
    for pl in order:
        vals = sorted({float(r["pl_orbper"]) for r in ps[pl] if accepted(r)})
        if not vals:
            return None
        series.append([(math.log(p), p) for p in vals])
    return order, series


def fit(target, seq, stop):
    # State = previous fitted period. Sum-of-squares cannot replace minimax here.
    tail = [(0.0, u, (p,)) for u, p in seq[0]]
    for want, options in zip(target, seq[1:]):
        nxt = []
        for logper, per in options:
            val, prev = min(
                (max(err, abs(logper - last - want)), path) for err, last, path in tail
            )
            if val <= stop:
                nxt.append((val, logper, prev + (per,)))
        if not nxt:
            return None
        tail = nxt
    return min((err, path) for err, _, path in tail)


def options(sets, relax=False):
    cand = defaultdict(list)
    for name, ps in sets.items():
        if len(ps) < 3:
            continue
        u = prering(ps)
        if not u:
            continue
        order, series = u
        # For broadened dictionary some planets may have entered or left.
        for size in range(3 if relax else len(order), len(order) + 1):
            for idx in itertools.combinations(range(len(order)), size):
                # Fig 7 has only 3-planet runs in four 4-planet systems. One outside ratio must fail there.
                for n in [3, 4] if size == 4 else [size]:
                    for sub in range(size - n + 1):
                        used = idx[sub : sub + n]
                        cand[size, n].append(
                            (
                                name,
                                [order[i] for i in idx],
                                sub,
                                [series[i] for i in used],
                            )
                        )
    return cand


def score(rows, sets, opts, stop=0.04):
    label = int(rows[0]["multiplicity"])
    n = len(rows) + 2
    want = ratios(rows).tolist()
    choices = {}
    for h, planets, sub, seq in opts[label, n]:
        y = fit(want, seq, stop)
        if not y:
            continue
        err, path = y
        if label != n:
            extra = planets[0 if sub else -1]
            others = [float(r["pl_orbper"]) for r in sets[h][extra] if accepted(r)]
            if sub and path[0] / min(others) < 25:
                continue
            if not sub and max(others) / path[-1] < 25:
                continue
        tie = (err, h, planets, sub, path)
        if h not in choices or tie < choices[h]:
            choices[h] = tie
    return sorted(choices.values())


def catalogue(sets, relax=False, stop=0.04):
    op = options(sets, relax)
    return {i: score(rr, sets, op, stop) for i, rr in blocks().items()}


def describe(fits):
    for tol in [3e-5, 0.0001, 0.0003, 0.001, 0.003, 0.01]:
        hit = Counter(sum(p[0] < tol for p in s) for s in fits.values())
        print(tol, hit)
    assign = defaultdict(list)
    for i, s in fits.items():
        if s:
            assign[s[0][1]].append(i)
    print("duplicate nearest", [(h, q) for h, q in assign.items() if len(q) > 1])


def readkic(lookup, pl):
    ids = {k for z in pl for k in lookup[z]}
    assert len(ids) <= 1
    return next(iter(ids), "")


def main():
    allsets = records()
    dated = asof(allsets)
    kc = kics()
    people = blocks()
    out = {}
    for tag, db, flex in [
        ("historic", dated, False),
        ("broader", dated, True),
        ("current", allsets, True),
    ]:
        fit0 = catalogue(db, flex, stop=0.05)
        describe(fit0)
        out[tag] = fit0
        with open("results/" + tag + "-matches.csv", "w") as handle:
            w = csv.writer(handle, lineterminator="\n")
            w.writerow(
                [
                    "component",
                    "right",
                    "n",
                    "closest",
                    "KIC",
                    "delta",
                    "second",
                    "delta2",
                    "orders_of_magnitude",
                    "planets",
                    "periods_days",
                    "first",
                    "snum",
                ]
            )
            for i, s in fit0.items():
                rr = people[i]
                head = [i, int(any(r["fig8"] for r in rr)), rr[0]["multiplicity"]]
                if not s:
                    w.writerow(head + [""] * 10)
                    continue
                e, h, p, j, z = s[0]
                other = s[1][:2] if len(s) > 1 else ("", "")
                w.writerow(
                    head
                    + [
                        h,
                        readkic(kc, p),
                        e,
                        other[1],
                        other[0],
                        math.log10(other[0] / e) if other[0] else "",
                        "|".join(p),
                        "|".join(str(k) for k in z),
                        j,
                        db[h][p[0]][0]["sy_snum"],
                    ]
                )
    Path("results/candidates.json").write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
