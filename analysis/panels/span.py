"""Geometric spacing regularity at fixed span, separate from the order test.

For m gaps with total log span s, simulate uniform positions in the (m−1)
dimensional bounded simplex a <= q <= b. Its conditional mean squared
deviation also has a closed inclusion/exclusion sum. This reference does
not model planet formation, stability or real survey selection.
"""

import math, numpy as np, json
from pathlib import Path
from collections import Counter
from arrange import samples, read, split, SEED, B, pval
from detect import properties
from inference import holm
from catalogue import output


def exact_mean(m, s, a, b):
    """Use inclusion/exclusion on a unit box, reflected for numerical stability."""
    w = b - a
    t = min(s - m * a, m * b - s) / w
    assert t > 0
    z = []
    terms = []
    for j in range(min(math.floor(t), m) + 1):
        v = t - j
        c = (-1) ** j * math.comb(m, j) * v ** (m - 1)
        z.append(c)
        terms.append(c * (2 * v * v / (m + 1) + 2 * j * v / m + j))
    # sum of squares of m log gaps relative to their own mean, divided by m
    return (math.fsum(terms) / math.fsum(z) - t * t / m) * w * w / m


def draw(m, s, a, b, n, g, limits=None):
    """Dirichlet(1,...,1) on the smaller translated/reflected simplex, reject excesses."""
    w = b - a
    left = s - m * a
    right = m * b - s
    r = min(left, right)
    assert r > 0
    total = 0
    pos = 0
    A = np.empty(n)
    use = 0
    while pos < n:
        size = min(100000, max(1024, n - pos))
        u = g.exponential(size=(size, m))
        u *= r / u.sum(1, keepdims=True)
        ok = u.max(1) < w
        if limits is not None:
            loggaps = a + u if left < right else b - u
            ok &= (np.cumsum(loggaps, axis=1)[:, :-1] < limits[:-1]).all(1)
        values = u[ok][: n - pos]
        A[pos : pos + len(values)] = np.mean((values - r / m) ** 2, axis=1)
        total += size
        pos += len(values)
        use += sum(ok)
    return A, float(use / total)


def run(name, d, floor, rng, detail, detect=None, extra=None):
    a = math.log(floor)
    b = math.log(4)
    obs = 0.0
    E = 0.0
    nm = 0
    S = np.zeros(B)
    D = 0.0
    Dn = 0
    SD = np.zeros(B)
    track = {}
    exact = 0
    acc = []
    for h, u in d:
        if min(u) < a:
            continue
        cond = None
        mu = exact_mean(len(u), sum(u), a, b)
        if detect is not None:
            p, rad, lim = detect[h]
            if np.any(p >= lim) or p[-1] > 1071:
                continue
            cond = np.log(lim[1:] / p[0])
            if np.all(cond[:-1] >= sum(u)):
                cond = None
        o = float(np.var(u))
        v, z = draw(len(u), sum(u), a, b, B, rng, cond)
        acc.append(z)
        if cond is None:
            exact += 1
        obs += o
        nm += 1
        S += v
        E += mu
        if extra is not None and h in extra:
            D += o
            SD += v
            Dn += 1
        detail.append(
            dict(
                group=name,
                floor=floor,
                host=h,
                m=len(u),
                observed=o,
                expect_unrestricted=mu,
                sim_mean=v.mean(),
                accept=z,
                eligibility_restricted=int(cond is not None),
            )
        )
        track[h] = v.mean() - o
    stat = pval(obs / nm, S / nm)
    stat["draws"] = stat.pop("n")
    out = dict(
        n=nm,
        observed=obs / nm,
        analytic_unrestricted=E / nm,
        ratio=(obs / nm) / stat["mean"],
        constraints=nm - exact,
        accept_min=min(acc),
        **stat,
    )
    out["positive_hosts"] = int(sum(d > 0 for d in track.values()))
    if not nm - exact:
        assert abs(S.mean() - E) < S.std() / math.sqrt(B) * 6
    if extra is not None:
        chk = pval(D / Dn, SD / Dn)
        chk["draws"] = chk.pop("n")
        out["subset"] = dict(n=Dn, observed=D / Dn, ratio=(D / Dn) / chk["mean"], **chk)
    return out


def main():
    W, P = samples()
    props = properties()
    left = split(W, 4, "intact")
    right = split(P, 4, "intact")
    old = {r["host"] for r in read("right") if r["overlap"] == "1"}
    extra = {h for h, q in right if h not in old}
    rng = np.random.default_rng(SEED)
    detail = []
    out = {}
    for t in [1.17, 1.0, 1.3]:
        for k, v in [("W", left), ("P", right), ("Wsnr", left)]:
            name = k + "-" + str(t)
            a = run(
                k,
                v,
                t,
                rng,
                detail,
                props if k == "Wsnr" else None,
                extra if k == "P" else None,
            )
            out[name] = a
            if "subset" in a:
                out["Pnew-" + str(t)] = a.pop("subset")
    holm(out, "p")
    for name, a in out.items():
        print(
            name,
            a["n"],
            *[round(a[k], 7) for k in ["observed", "mean", "ratio", "p", "holm_p"]],
            a.get("constraints"),
        )
    output("results/hostspans.csv", detail)
    Path("results/span.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
