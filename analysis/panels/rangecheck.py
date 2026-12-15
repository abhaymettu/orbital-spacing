"""Conservative bounds on the uncut log correlation over all hidden-period choices.

For each of the fourteen noncharted portions, the feasible rows are discrete. Any
combination of solutions sharing its assigned bins is admissible for the histograms.
Take independent extrema of contributions to the sufficient statistics. Directed
padding covers floating-point roundoff at this scale (validated by independent extrema on the component
sums and an unrelated Monte Carlo witness). This is an outer range of reconstructions, not
a confidence interval for an underlying population.
"""

import numpy as np, math, csv, json
from collections import Counter, defaultdict
from pathlib import Path
from parent import reconcile, edges
from catalogue import output
from sourcepoints import coords
from candidates import blocks
from union import index, locate
from parent import bin_ct, signature
from inference import rmat


def suff(ps):
    x, y = np.array(edges(ps)).T
    return np.array([len(x), sum(x), sum(y), x @ x, y @ y, x @ y])


def interval(total, lo, hi):
    a, b = total + lo - 1.0e-9, total + hi + 1.0e-9
    n = round(a[0])
    assert round(b[0]) == n

    # all logarithms of ratios are positive.
    def cross(i, j, k):
        return [n * a[k] - b[i] * b[j], n * b[k] - a[i] * a[j]]

    xx, yy, xy = cross(1, 1, 3), cross(2, 2, 4), cross(1, 2, 5)
    assert min(xx + yy + xy) > 0
    return [xy[0] / np.sqrt(xx[1] * yy[1]), xy[1] / np.sqrt(xx[0] * yy[0])]


def rangeone(mode):
    S, db, groups, covers, known, names = reconcile(mode)
    assert len(covers) == 1
    missing = dict(covers[0])
    M = sum(suff(list(known[h].values())) for h in known if h not in missing)
    vectors = []
    n = 1
    for h, sig in missing.items():
        candidate = []
        for pl, t in groups[h][sig]:
            seq = known[h] | dict(zip(pl, t))
            candidate.append(suff([seq[p] for p in names.get(h, pl)]))
        vectors.append(np.array(candidate))
        n *= len(candidate)
    lower = sum(v.min(0) for v in vectors)
    upper = sum(v.max(0) for v in vectors)
    band = interval(M, lower, upper)
    # The sensitivity below is descriptive, independent of the guaranteed outer band.
    rng = np.random.default_rng(20261215)
    sample = np.tile(M, (50000, 1))
    for v in vectors:
        sample += v[rng.integers(0, len(v), size=len(sample))]
    r = rmat(sample)
    assert min(r) >= band[0] and max(r) <= band[1]
    out = dict(
        minmax=band, host_options=n, empirical_range=[float(min(r)), float(max(r))]
    )
    print(mode, out)
    return out


def ambiguity():
    S, db, _, _, _, names = reconcile("pub")
    prefix = {
        int(a["component"]): a["host"]
        for a in csv.DictReader(open("results/hosts.csv"))
    }
    v = coords(7)
    idx = index(db)
    seen = []
    byhost = []
    for i, rr in blocks().items():
        h = prefix[i]
        c = int(rr[0]["multiplicity"])
        q = v[[int(z["fig7"]) - 1 for z in rr]]
        want = [q[0, 0]] + list(q[:, 1])
        options = set()
        a, b, d = locate(idx, want, c, 3e-5, solutions=options)
        assert len(a) == 1 and b == 1 and h == a[0][1]
        nominal = signature(bin_ct(S, a[0][3], min(c, 6)))
        categories = set()
        for pl, ps in options:
            profile = signature(bin_ct(S, ps, min(c, 6)))
            categories.add(profile)
        diff = set(
            (k1, k2)
            for keys in categories
            for (k1, k2, s), z in set(keys) ^ set(nominal)
        )
        e = dict(
            component=i,
            host=h,
            settings=d,
            partitions=len(categories),
            types=",".join(map(str, sorted(diff))),
        )
        byhost.append(e)
        if len(categories) > 1:
            seen.append(e)
    output("results/ambiguity.csv", byhost)
    print("visible set with alternatives", seen[:12], len(seen))
    return seen


def main():
    out = {k: rangeone(k) for k in ["strict", "pub", "all"]}
    out["ambiguity"] = ambiguity()
    Path("results/range.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
