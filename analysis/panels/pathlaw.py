"""Exact law on ordered ranks. Pure combinatorics, independent of either catalogue."""

import collections, csv, hashlib, itertools as it, json, math
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.optimize import brentq


def path(r):
    return sum(abs(b - a) for a, b in zip(r, r[1:]))


def ranks(q):
    s = sorted(q)
    return [s.index(v) + 1 for v in q]


@lru_cache(None)
def step(m):
    # Integer polynomial by subset and last rank, counting oriented Hamiltonian paths.
    ds = {}
    for mask in range(1, 1 << m):
        for j in range(m):
            if not (mask >> j) & 1:
                continue
            prev = mask ^ (1 << j)
            h = collections.Counter()
            if not prev:
                h[0] = 1
            for i in range(m):
                if not (prev >> i) & 1:
                    continue
                for score, n in ds[prev, i].items():
                    h[score + abs(i - j)] += n
            ds[mask, j] = h
    total = sum((ds[2**m - 1, j] for j in range(m)), collections.Counter())
    assert sum(total.values()) == math.factorial(m)
    assert sum(t * n * 3 for t, n in total.items()) == math.factorial(m) * (m * m - 1)
    if m <= 8:
        assert total == collections.Counter(
            path(seq) for seq in it.permutations(range(m))
        )
    return total


@lru_cache(None)
def law(counts):
    h = {0: 1}
    for m, count in counts:
        for _ in range(count):
            r = collections.Counter()
            for z, n in step(m).items():
                for s, a in h.items():
                    r[s + z] += n * a
            h = dict(r)
    return dict(sorted(h.items()))


def infer(mset, d, ci=True):
    hist = law(tuple(sorted(collections.Counter(mset).items())))
    total = sum(hist.values())
    left = F(sum(f for i, f in hist.items() if i <= d), total)
    right = F(sum(f for i, f in hist.items() if i >= d), total)
    exact = min(F(1), 2 * min(left, right))
    expected = F(sum(m * m - 1 for m in mset), 3)
    x = np.array(list(hist), float)
    log = np.array([math.log(v) for v in hist.values()])

    def tilt(t):
        w = log + t * x
        u = np.exp(w - w.max())
        return u / u.sum()

    r = dict(
        D=d,
        E=float(expected),
        smoother=float(1 - d / expected),
        p=float(exact),
        p_exact=str(exact),
        short=float(left),
        long=float(right),
    )
    if ci:

        def bound(lower):
            region = x >= d if lower else x <= d
            if region.all():
                return (None, min(x) if lower else max(x))
            root = brentq(
                lambda t: tilt(t)[region].sum() - 0.025, -1000, 1000, xtol=1e-14
            )
            return root, float(x @ tilt(root))

        a, b = bound(True), bound(False)
        r["theta95"] = [a[0], b[0]]
        r["reduction95"] = [float(1 - w / float(expected)) for w in (b[1], a[1])]
    return r
