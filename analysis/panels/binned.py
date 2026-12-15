"""Independent marginal constraints on the historical period sample from Figs. 1, 2, 5, 6."""

from pathlib import Path
import csv, json, re, math
from collections import Counter, defaultdict
import numpy as np
from catalogue import retro, output
from identify import accepted
from itertools import combinations, product
from sourcepoints import coords


def bars(label, top, expected):
    src = Path("work/Hist_" + label + ".bin").read_text()
    rect = re.findall(
        r"(?m)^([.0-9]+) ([.0-9]+) m\n([.0-9]+) ([.0-9]+) l\n([.0-9]+) ([.0-9]+) l\n([.0-9]+) ([.0-9]+) l\nh\n\nB",
        src,
    )
    mask = re.search("([.0-9]+) ([.0-9]+) ([.0-9]+) ([.0-9]+) re W n", src)
    x0, y0, w, h = map(float, mask.groups())
    assert len(rect) == expected * 4 + 4, len(rect)
    # Last four bars are the legend. Others are ordered by multiplicity, then x.
    v = np.array(rect[: expected * 4], float).reshape(4, expected, 8)
    assert np.all(v[:, :, 0] == v[:1, :, 0]) and np.all(v[:, 1:, 0] == v[:, :-1, 2])
    assert np.all(v[1:, :, 1] == v[:-1, :, 5])
    y = (v[:, :, 5] - v[:, :, 1]) * top / h
    assert abs(y - np.round(y)).max() < 1.0e-5
    X = np.r_[v[0, :, 0], v[0, -1, 2]]
    if label == "period_npl":
        # Plot labels 1 and 1e5 at evenly spaced powers of ten
        axis = (114.8872678902, 94.5630944517)
        X = 10 ** ((X - axis[0]) / axis[1])
    elif label == "pratio_npl25":
        X = 26 ** ((X - x0) / w)
    else:
        X = 1 + (X - x0) * 0.25 / (120.8277938742 - x0)
    print(label, "minimum and maximum edges", X[0], X[-1], "counts", y.round().sum(1))
    return X, np.round(y).astype(int)


def constraints():
    sets = [
        bars("period_npl", 65, 74),
        bars("pratio_npl25", 70, 74),
        bars("pratio_npl4", 54, 68),
    ]
    # Separate numerical precision of bar extraction from period rounding.
    assert [y.sum() for x, y in sets] == [991, 695, 611]
    return sets


def slot(x, q):
    if q < x[0] * (1 - 1e-8) or q > x[-1] * (1 + 1e-8):
        return -1
    return min(max(int(np.searchsorted(x, q, side="right") - 1), 0), len(x) - 2)


def slots(sets, periods):
    return [
        (i, slot(sets[i][0], q))
        for i, x in enumerate(
            [
                periods,
                [b / a for a, b in zip(periods, periods[1:]) if b / a < 25],
                [b / a for a, b in zip(periods, periods[1:]) if b / a < 4],
            ]
        )
        for q in x
    ]


def seen():
    rows = defaultdict(list)
    for r in csv.DictReader(open("results/planets.csv")):
        rows[r["host"]].append(float(r["days"]))
    return rows


def remaining(sets, verbose=True):
    M = [x[1].copy() for x in sets]
    errors = []
    for h, ps in seen().items():
        for i, j in slots(sets, ps):
            if j < 0:
                errors.append((h, ps, i))
                continue
            M[i][min(len(ps), 6) - 3, j] -= 1
    if verbose:
        print("misses", errors[:5])
        for i, (m, (e, q)) in enumerate(zip(M, sets)):
            for j, v in enumerate(m):
                if np.any(v):
                    print(
                        i,
                        j + 3,
                        "residual",
                        sum(v),
                        [
                            (k, round(e[k], 5), round(e[k + 1], 5), int(u))
                            for k, u in enumerate(v)
                            if u
                        ],
                    )
    return M


def alternatives(db):
    matched = seen()
    extra = {}
    for h, pl in db.items():
        if h in matched or len(pl) < 3:
            continue
        bypl = {
            k: sorted({float(r["pl_orbper"]) for r in rows if accepted(r)})
            for k, rows in pl.items()
        }
        arr = []
        for p in combinations(bypl, 3):
            for vals in product(*(bypl[k] for k in p)):
                days, names = zip(*sorted(zip(vals, p)))
                a, b = days[1] / days[0], days[2] / days[1]
                r = max(a, b)
                s = min(a, b)
                if 1.16 < s < 25 <= r < 2670:
                    arr.append((s, r, days, names))
        if arr:
            extra[h] = sorted(arr)
    return extra


def main():
    sets = constraints()
    M = remaining(sets)
    for mode in ["pub", "all"]:
        d = retro(mode)
        possible = alternatives(d)
        print("allow", mode)
        for h, vs in sorted(possible.items()):
            es = set()
            for s, r, ps, names in vs:
                z = tuple(slots(sets, ps))
                if all(j >= 0 and M[i][0, j] >= c for (i, j), c in Counter(z).items()):
                    es.add(tuple(j for i, j in z))
            if es:
                print(h, len(d[h]), len(es), sorted(es)[:3])


if __name__ == "__main__":
    main()
