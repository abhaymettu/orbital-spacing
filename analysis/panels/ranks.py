"""Recompute ranks on each whole-star resample, giving ties their mid-ranks."""

from pathlib import Path
import numpy as np
from scipy.stats import spearmanr, norm
from inference import unpack, groups, holm
from downstream import series
from catalogue import output
from arrange import SEED, B


def prepare(rows, universe, round_y=None):
    keys = {k: j for j, k in enumerate(universe)}
    ix = np.array([keys[r["key"]] for r in rows])
    x, y = np.array([(float(r["x"]), float(r["y"])) for r in rows]).T
    if round_y is not None:
        y = y.round(round_y)

    def scale(v):
        p = v.argsort(kind="stable")
        inv = p.argsort()
        a = np.r_[0, 1 + np.flatnonzero(np.diff(v[p]) != 0)]
        grp = np.cumsum(np.isin(np.arange(len(v)), a)) - 1

        def fn(w):
            if len(a) == len(v):
                f = w[:, p]
            else:
                f = np.add.reduceat(w[:, p], a, axis=1)
            # centring is done with the same total as the response
            ranks = np.cumsum(f, 1) - 0.5 * f
            return ranks[:, grp[inv]]

        return fn

    rank1, rank2 = map(scale, [x, y])

    def compute(freq):
        w = freq[:, ix]
        shift = 0.5 * w.sum(axis=1, keepdims=True)
        t = rank1(w) - shift
        u = rank2(w) - shift
        return (w * t * u).sum(1) / np.sqrt((w * t * t).sum(1) * (w * u * u).sum(1))

    # Compare weights against explicit replay of the occurrences on a subset.
    rng = np.random.default_rng(SEED)
    a = rng.integers(0, 4, size=(3, len(keys)))
    for r, p in zip(a, compute(a)):
        use = np.repeat(np.arange(len(x)), r[ix])
        assert abs(p - spearmanr(x[use], y[use]).statistic) < 1.0e-12
    return compute


def calc(name, L, R, places):
    ids = sorted(set(groups(L) + groups(R)))
    n = len(ids)
    methods = [prepare(v, ids, places) for v in (L, R)]

    def both(w):
        a, b = (fn(w) for fn in methods)
        return np.c_[a, b, b - a]

    point = both(np.ones((1, n)))[0]
    loo = both(1 - np.eye(n))
    jack = np.std(loo, axis=0) * np.sqrt(n - 1)
    z = []
    rng = np.random.default_rng(SEED)
    for start in range(0, B, 500):
        f = rng.multinomial(n, np.full(n, 1.0 / n), size=min(B - start, 500))
        z.append(both(f))
    boot = np.concatenate(z)
    assert np.isfinite(boot).all()
    rec = []
    for i, label in enumerate(("left", "right", "diff")):
        a, b = np.percentile(boot[:, i], [2.5, 97.5])
        rec.append(
            dict(
                test=name,
                quantity=label,
                observed=point[i],
                lo=a,
                hi=b,
                jack=jack[i],
                min_delete=loo[:, i].min(),
                max_delete=loo[:, i].max(),
                p=2 * norm.sf(abs(point[i] / jack[i])),
            )
        )
    return rec


def main():
    l, r = unpack("left"), unpack("right")
    a, m = series("radius"), series("mass")
    common = sorted(a.keys() & m.keys())
    s = list(a.values())
    t = [z for z in s if z["y"] >= 1]
    rows = []
    for name, x, y, d in [
        ("period", l, r, None),
        ("literal", [q for q in l if q["bridge"] == "0"], r, None),
        (
            "shared",
            [q for q in l if q["key"] in groups(r)],
            [q for q in r if q["key"] in groups(l)],
            None,
        ),
        ("size", s, t, 6),
        ("size4", [z for z in s if z["x"] < 4], [z for z in t if z["x"] < 4], 6),
        ("size_mass", [a[k] for k in common], [m[k] for k in common], 6),
    ]:
        rows += calc(name, x, y, d)
    for k in ("left", "right", "diff"):
        holm({q["test"]: q for q in rows if q["quantity"] == k}, "p")
    output("results/rank_sensitivity.csv", rows)
    for r in rows:
        if r["quantity"] == "diff":
            print(
                r["test"],
                *[round(r[k], 6) for k in ("observed", "lo", "hi", "p", "holm_p")],
            )


if __name__ == "__main__":
    main()
