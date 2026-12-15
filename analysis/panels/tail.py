"""Do wide gaps follow other wide gaps? Include all low-low triples too."""

import math, itertools
from collections import Counter
from pathlib import Path
import numpy as np
from scipy.stats import fisher_exact
from arrange import samples, SEED, read
from inference import holm
from catalogue import output
from functools import lru_cache


@lru_cache(None)
def law(n, h):
    a = Counter()
    for occupied in itertools.combinations(range(n), h):
        a[sum(v - u == 1 for u, v in zip(occupied, occupied[1:]))] += 1
    assert sum(a.values()) == math.comb(n, h)
    return a


def count(P, t, first=False):
    cutoff = math.log(t)
    counts = []
    ids = []
    for h, q in sorted(P.items()):
        high = q >= cutoff
        m = len(q)
        z = high[:-1].astype(int) * 2 + high[1:].astype(int)
        if first:
            z = z[:1]
        counts.append(np.bincount(z, minlength=4))
        if 3 in z:
            ids.append(h)
    return np.array(counts), ids


def score(N):
    a, b, c, d = N.T
    den1 = c + d
    den0 = a + b
    return np.divide(
        d, den1, out=np.full_like(d, np.nan, dtype=float), where=den1 > 0
    ) - np.divide(b, den0, out=np.full_like(d, np.nan, dtype=float), where=den0 > 0)


def check(P, cut, first=False):
    Z, ids = count(P, cut, first)
    a, b, c, d = map(int, Z.sum(0))
    observed = float(score(Z.sum(0)))
    sym = d / (d + 0.5 * (b + c)) - 0.5 * (b + c) / (a + 0.5 * (b + c))
    # Independent host bootstrap via distinct row-pattern counts.
    rng = np.random.default_rng(SEED)
    s, w = np.unique(Z, axis=0, return_counts=True)
    v = score(rng.multinomial(len(Z), w / len(Z), size=50000) @ s)
    lo, hi = np.nanpercentile(v, [2.5, 97.5])
    # A host bootstrap cannot create a success in a zero cell. Do not report a degenerate interval.
    if not min(a, b, c, d):
        lo = hi = None
    p = fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue
    out = dict(
        cut=cut,
        first=int(first),
        low_low=a,
        low_high=b,
        high_low=c,
        high_high=d,
        high_high_hosts=len(ids),
        independent_expected=(b + d) * (c + d) / (a + b + c + d),
        risk_high=d / (c + d),
        risk_low=b / (a + b),
        delta=observed,
        lo=lo,
        hi=hi,
        usable=int(np.isfinite(v).sum()),
        sym_delta=sym,
        nominal_fisher_p=p,
        high_hosts="|".join(ids),
    )
    if first:
        return out
    # Exactly permute the binary exceedance indicators among all gaps within
    # each host. Retain the integer count of high-high comparisons.
    cts = {0: 1}
    ex = 0
    active = 0
    for q in P.values():
        n = len(q)
        k = int(sum(q >= math.log(cut)))
        ex += k * (k - 1) / n
        part = law(n, k)
        active += int(len(part) > 1)
        new = Counter()
        for a0, b0 in cts.items():
            for x, y in part.items():
                new[a0 + x] += b0 * y
        cts = new
    total = sum(cts.values())
    assert d in cts
    p0 = sum(n for i, n in cts.items() if i <= d) / total
    p1 = sum(n for i, n in cts.items() if i >= d) / total
    assert abs(ex - sum(i * n for i, n in cts.items()) / total) < 1.0e-11
    out.update(
        informative=active,
        conditional_mean=ex,
        minimum=min(cts),
        maximum=max(cts),
        p_lower=p0,
        p_upper=p1,
        two_sided=min(1.0, 2 * min(p0, p1)),
    )
    return out


def main():
    W, P = samples()
    thresholds = (1.7, 2, 2.5, 4, 6, 10, 25)
    a = {t: check(P, t) for t in thresholds}
    b = {t: check(P, t, True) for t in thresholds}
    holm(a, "two_sided")
    for z in (a, b):
        holm(z, "nominal_fisher_p")
    output("results/tail.csv", list(a.values()))
    output("results/tail_first.csv", list(b.values()))
    for k, r in a.items():
        print(
            k,
            *[
                round(r[t], 5) if r[t] is not None else "sparse"
                for t in (
                    "low_low",
                    "low_high",
                    "high_low",
                    "high_high",
                    "independent_expected",
                    "delta",
                    "lo",
                    "hi",
                    "informative",
                    "conditional_mean",
                    "two_sided",
                    "holm_two_sided",
                )
            ],
        )
    # Every hidden gap is known to cross 25. No three-planet host can be
    # absent solely because both exceed 25, since the spare 10 low gaps
    # in Fig 5 require one in each of the ten such systems.
    assert a[4]["low_low"] == 331 and a[25]["low_low"] == 413


if __name__ == "__main__":
    main()
