"""Uncertainty of two marginal correlations with within- and cross-panel dependence.

These are sampling approximations for the observed mix of host systems, not estimates
of an unbiased distribution of physical planetary architectures.
"""

import numpy as np
from pathlib import Path
from scipy.stats import norm, pearsonr, spearmanr, t, rankdata
from collections import Counter
import csv, json

B = 50000
SEED = 20261215


def unpack(where):
    data = list(csv.DictReader(open(f"results/{where}.csv")))
    for r in data:
        r["key"] = "KIC" + r["kic"] if r["kic"] else "Host:" + r["host"]
    return data


def groups(rows):
    return sorted({r["key"] for r in rows})


def prepare(rows, scale="log", weighted=False):
    h = np.array([r["key"] for r in rows])
    x = np.array([[float(q[k]) for q in rows] for k in ["x", "y"]])
    if scale == "log":
        x = np.log(x)
    elif scale == "rank":
        x = rankdata(x, axis=1)
    elif scale != "raw":
        raise ValueError(scale)
    ct = Counter(h)
    w = np.array([(1 / ct[s]) if weighted else 1.0 for s in h])
    u, v = x
    data = np.column_stack([w, u * w, v * w, u * u * w, v * v * w, u * v * w])
    return h, data


def rmat(a):
    n, x, y, s, q, d = np.moveaxis(a, -1, 0)
    return (n * d - x * y) / np.sqrt((n * s - x * x) * (n * q - y * y))


def moments(rows, keys, scale="log", weighted=False):
    h, x = prepare(rows, scale, weighted)
    by = {k: i for i, k in enumerate(keys)}
    out = np.zeros((len(keys), 6))
    np.add.at(out, [by[k] for k in h], x)
    return out


def inf(a):
    n, x, y, s, q, xy = a.sum(0)
    u = x / n
    v = y / n
    xx = s / n - u * u
    yy = q / n - v * v
    z, b, c, d, e, f = a.T
    r = rmat(a.sum(0))
    # Per-cluster influence for the point-weighted correlation, centred at the sample.
    adj = (
        (f - v * b - u * c + z * u * v) / np.sqrt(xx * yy)
        - 0.5
        * r
        * ((d - 2 * u * b + z * u * u) / xx + (e - 2 * v * c + z * v * v) / yy)
    ) / n
    g = sum(z > 0)
    assert abs(adj.sum()) < 1e-11
    return adj * np.sqrt(g / (g - 1))


def infer(a):
    n = int(round(a.sum(0)[0]))
    r = float(rmat(a.sum(0)))
    g = int(sum(a[:, 0] > 0))
    sigma = np.linalg.norm(inf(a))
    loo = rmat(a.sum(0) - a[a[:, 0] > 0])
    z = np.arctanh(r)
    phi = sigma / (1 - r * r)
    return dict(
        hosts=g,
        r=r,
        se=sigma,
        waldCI=(r + np.array([-1, 1]) * sigma * 1.959963984540054).tolist(),
        fisherCI=np.tanh(z + np.array([-1, 1]) * phi * 1.959963984540054).tolist(),
        leave_one=[float(loo.min()), float(loo.max())],
        waldP=2 * norm.sf(abs(r / sigma)),
        fisherP=2 * norm.sf(abs(z / phi)),
    )


def summarize(rows, scale="log", weighted=False):
    a = moments(rows, groups(rows), scale, weighted)
    v = infer(a)
    v["marks"] = len(rows)
    if not weighted:
        nominal = pearsonr(*(prepare(rows, scale)[1][:, 1:3].T))
        v["nominal_p"] = nominal.pvalue
        v["nominal_ci"] = list(nominal.confidence_interval())
    return v


def stratified(A, B, mode):
    idx = np.arange(len(A))
    if mode == "pooled":
        return [idx]
    return [
        idx[(A[:, 0] > 0) == j][(B[:, 0][(A[:, 0] > 0) == j] > 0) == k]
        for j, k in [(True, True), (True, False), (False, True)]
    ]


def draw(a, b, random, scheme="pooled", reps=B):
    s = stratified(a, b, scheme)
    assert sum(map(len, s)) == len(a)
    # Uniform sampling of the UNION of stars. Shared weights are used on both sides.
    mats = np.column_stack([a, b])
    out = np.zeros((reps, 2))
    for i in range(0, reps, 2500):
        v = np.zeros((min(reps - i, 2500), 12))
        for ix in s:
            if not len(ix):
                continue
            count = random.multinomial(
                len(ix), np.full(len(ix), 1.0 / len(ix)), size=len(v)
            )
            v += count @ mats[ix]
        for j in range(2):
            out[i : i + len(v), j] = rmat(v[:, 6 * j : 6 * j + 6])
    assert np.isfinite(out).all()
    z = np.column_stack([out, out[:, 1] - out[:, 0]])
    return dict(
        n=reps,
        pctl=np.percentile(z, [2.5, 50, 97.5], axis=0).T.tolist(),
        sd=z.std(0, ddof=1).tolist(),
        covariance=np.cov(out.T)[0, 1],
        p_below_equal=float(np.mean(out[:, 1] <= out[:, 0])),
    )


def compare(L, R, name, scale="log", weighted=False, boot=False):
    keys = sorted(set(groups(L)) | set(groups(R)))
    a, b = [moments(rows, keys, scale, weighted) for rows in [L, R]]
    s, t0 = inf(a), inf(b)
    na, nb = int(sum(a[:, 0] > 0)), int(sum(b[:, 0] > 0))
    low = float((s * t0).sum())
    high = float((s**2 + t0**2).sum())
    diff = float(rmat(b.sum(0)) - rmat(a.sum(0)))
    err = np.linalg.norm(t0 - s)
    # All arbitrary partial one-to-one matches allowed, padding by zeros. Rearrangement inequality.
    u = np.sort(np.r_[s[a[:, 0] > 0], np.zeros(nb)])
    v = np.sort(np.r_[t0[b[:, 0] > 0], np.zeros(na)])
    se_lo = np.linalg.norm(u - v)
    se_hi = np.linalg.norm(u - v[::-1])
    assert se_lo - 1e-9 <= err <= se_hi + 1e-9
    r = dict(
        left=summarize(L, scale, weighted),
        right=summarize(R, scale, weighted),
        diff=diff,
        shared=na + nb - len(keys),
        se=err,
        covariance=low,
        se_if_disjoint=np.sqrt(high),
        robust_z=diff / err,
        robust_p=2 * norm.sf(abs(diff / err)),
        se_any_linkage=[se_lo, se_hi],
        normalCI=(diff + np.array([-1, 1]) * 1.959963984540054 * err).tolist(),
    )
    loo = rmat(b.sum(0) - b) - rmat(a.sum(0) - a)
    r["leave_one"] = [float(loo.min()), float(loo.max())]
    if not weighted:
        r["naive_independent_z"] = (
            np.arctanh(r["right"]["r"]) - np.arctanh(r["left"]["r"])
        ) / np.sqrt(1 / (len(L) - 3) + 1 / (len(R) - 3))
        r["naive_independent_p"] = 2 * norm.sf(abs(r["naive_independent_z"]))
    if boot:
        rng = np.random.default_rng(SEED)
        r["pooled"] = draw(a, b, rng, "pooled")
        r["stratified"] = draw(a, b, rng, "stratified")
    print(
        name,
        na,
        nb,
        "r",
        round(r["left"]["r"], 5),
        round(r["right"]["r"], 5),
        "diff",
        round(diff, 5),
        "se",
        round(err, 5),
        "p",
        round(r["robust_p"], 6),
    )
    if boot:
        print("CIs", r["pooled"]["pctl"])
    return r


def holm(results, field):
    p = sorted((r[field], k) for k, r in results.items())
    k = 0
    for i, (v, j) in enumerate(p):
        k = min(1, max(k, v * (len(p) - i)))
        results[j]["holm_" + field] = k


def main():
    l = unpack("left")
    m = unpack("right")
    lks = set(groups(l))
    mks = set(groups(m))
    M = [r for r in m if r["key"] in lks]
    L = [r for r in l if r["key"] in mks]
    past = list(csv.DictReader(open("results/hosts.csv")))
    excl = {q["host"] for q in past if q["flags"]}
    suspect = {q["host"] for q in past if "source withdrawn" in q["flags"]}
    strict = [r for r in l if r["bridge"] == "0"]
    block = {r["key"] for r in m if r["transit"] == "0"}
    whole = {q["host"] for q in past if int(q["fig8"]) == int(q["multiplicity"]) - 2}
    # This keeps all published positions, including W18's three bridge points.
    primary = compare(l, m, "as_plotted", boot=True)
    views = {
        "overlap": compare(L, M, "common_hosts", boot=True),
        "literal": compare(strict, m, "strict_triples", boot=True),
        "equal_weight": compare(l, m, "equal_weight", weighted=True),
        "raw": compare(l, m, "raw", scale="raw"),
        "unbroken": compare(
            [r for r in l if float(r["max_ratio"]) < 4],
            [r for r in m if r["host"] in whole],
            "unbroken",
        ),
        "no_retired": compare(
            l, [r for r in m if r["host"] not in suspect], "no_retired"
        ),
        "no_flagged": compare(
            l, [r for r in m if r["host"] not in excl], "no_reference_flags"
        ),
        "same_mission": compare(
            strict, [r for r in m if r["kepler"] == "1"], "all_Kepler"
        ),
        "disjoint": compare(
            l, [r for r in m if r["key"] not in lks], "drop_earlier_stars", boot=True
        ),
    }
    holm(views, "robust_p")
    subsets = {}
    for name, rows in {
        "left_only": [r for r in l if r["key"] not in mks],
        "right_only": [r for r in m if r["key"] not in lks],
        "right_only_unflagged": [
            r for r in m if r["key"] not in lks and r["host"] not in excl
        ],
        "common_left": L,
        "common_right": M,
        "Kepler_triples": [r for r in m if r["kepler"] == "1"],
        "Kepler_new": [r for r in m if r["kepler"] == "1" and r["key"] not in lks],
        "outside_Kepler": [r for r in m if r["kepler"] == "0"],
        "transit": [r for r in m if r["transit"] == "1"],
        "nontransit": [r for r in m if r["transit"] == "0"],
        "transit_hosts": [r for r in m if r["key"] not in block],
        "transit_discovery": [r for r in m if r["transit_discovery"] == "1"],
        "three": [r for r in m if r["n"] == "3"],
        "four_plus": [r for r in m if int(r["n"]) >= 4],
    }.items():
        v = summarize(rows)
        print(
            name,
            v["hosts"],
            len(rows),
            round(v["r"], 5),
            [round(k, 4) for k in v["waldCI"]],
        )
        subsets[name] = v
    holm(subsets, "waldP")
    Path("results/inference.json").write_text(
        json.dumps(dict(primary=primary, views=views, subsets=subsets), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
