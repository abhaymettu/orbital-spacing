"""Local ordering at fixed gap sizes. A separate question from marginal correlation."""

import csv, itertools, math, json
from pathlib import Path
from collections import Counter, defaultdict
from functools import lru_cache
import numpy as np
from pathlaw import ranks, path, infer
from sourcepoints import coords
from candidates import blocks
from catalogue import output
from inference import holm

B = 50000
SEED = 20261215


def read(name):
    return list(csv.DictReader(open("results/" + name + ".csv")))


def cks():
    d = defaultdict(list)
    for q in Path("../kepler/raw/table1.dat").read_text().splitlines():
        if q.startswith("K0"):
            d[q[:6]].append(
                (
                    float(q[68:82]),
                    float(q[83:98]),
                    float(q[40:46]),
                    float(q[47:52]),
                    float(q[53:60]),
                    q[16:25].strip(),
                    q[7:15].strip(),
                )
            )
    return {h: sorted(v) for h, v in sorted(d.items())}


def periods():
    ans = defaultdict(list)
    for r in read("parent"):
        ans[r["host"]].append(float(r["days"]))
    return {h: np.array(v) for h, v in ans.items()}


def samples():
    W = {
        k: np.diff(np.log([t[0] for t in rows]))
        for k, rows in cks().items()
        if len(rows) >= 3
    }
    P = {k: np.diff(np.log(ps)) for k, ps in periods().items()}
    # Use exact submitted spacing ratios on screen, including the two HR 8799 points.
    xy = coords(7)
    pos = {int(r["component"]): r for r in read("hosts")}
    idx = {}
    allkeys = set()
    for r in read("planets"):
        if int(r["in_wide"]):
            idx.setdefault(r["host"], int(r["slot"]))
    for i, rr in blocks().items():
        h = pos[i]["host"]
        j = idx[h]
        v = xy[[int(r["fig7"]) - 1 for r in rr]]
        q = np.r_[v[0, 0], v[:, 1]]
        assert abs(q - P[h][j : j + len(q)]).max() < 3e-5
        P[h][j : j + len(q)] = q
        allkeys.add(h)
    assert len(allkeys) == 272
    return W, P


def subcatalog(name):
    d = defaultdict(list)
    for r in read(name + "_membership"):
        d[r["host"]].append((int(r["position_within_7"]), math.log(float(r["ratio"]))))
    assert all(
        max(i for i, x in ls) - min(i for i, x in ls) + 1 == len(ls)
        for ls in d.values()
    )
    return {k: np.array([x for j, x in sorted(v)]) for k, v in sorted(d.items())}


def split(d, limit, how="runs"):
    rows = []
    for k, q in sorted(d.items()):
        good = q < math.log(limit)
        if how == "compress":
            items = [q[good]]
        elif how == "intact":
            items = [q] if good.all() else []
        elif how == "runs":
            items = [
                q[ix]
                for ix in np.split(
                    np.flatnonzero(good),
                    1 + np.flatnonzero(np.diff(np.flatnonzero(good)) > 1),
                )
            ]
        else:
            raise ValueError(how)
        rows.extend((k, a) for a in items if len(a) >= 2)
    return rows


def pairs(rows):
    return np.array([(x, y) for _, q in rows for x, y in zip(q, q[1:])])


@lru_cache(None)
def perms(n):
    return np.array(list(itertools.permutations(range(n))), dtype=int)


def moments(H, valid=None):
    x, y = H[:, :-1], H[:, 1:]
    if valid is None:
        valid = np.ones_like(x)
    return np.stack(
        [
            (a * valid).sum(1)
            for a in [np.ones_like(x), x, y, x * x, y * y, x * y, abs(x - y)]
        ],
        axis=1,
    )


def stats(M):
    n, a, b, aa, bb, ab, delta = M.T
    return (n * ab - a * b) / np.sqrt((n * aa - a * a) * (n * bb - b * b)), delta / n


def pval(obs, vals):
    tol = 1.0e-11
    tails = [int((vals <= obs + tol).sum()), int((vals >= obs - tol).sum())]
    return dict(
        mean=float(vals.mean()),
        sd=float(vals.std()),
        band=np.quantile(vals, [0.025, 0.975]).tolist(),
        le=tails[0],
        ge=tails[1],
        n=len(vals),
        p=min(1.0, 2 * (min(tails) + 1) / (len(vals) + 1)),
    )


def conditional(rows, seed=SEED, n=B, allowed=None):
    """The independent draw unit is a run. Reverse all parts of the same star together."""
    obs = np.zeros(7)
    expect = np.zeros(7)
    rng = np.random.default_rng(seed)
    g = np.zeros((n, 7))
    v = np.zeros_like(g)
    flips = {}
    diag = []
    total = 0
    mu = quad = finite = marg = 0
    for k, q in rows:
        m = len(q)
        W = m - 1
        total += W
        mu += W * q.mean()
        quad += W * q.mean() ** 2
        finite += q.var()
        marg += W * np.mean(q * q)
        u = q[perms(m)]
        mtx = moments(u)
        obs += mtx[0]
        if k not in flips:
            flips[k] = rng.integers(2, size=n, dtype=np.uint8)
        v += mtx[[0, -1]][flips[k]]
        if allowed is not None:
            mask = allowed(k, u)
            assert mask[0]
            diag.append((k, len(u), int(mask.sum())))
            mtx = mtx[mask]
        g += mtx[rng.integers(len(mtx), size=n)]
        expect += mtx.mean(0)
    orr, od = stats(obs)
    pr, pd = stats(g)
    fr, _ = stats(v)
    assert abs(np.corrcoef(pairs(rows).T)[0, 1] - orr) < 1e-11
    ed = {}
    if allowed is None:
        between = quad / total - (mu / total) ** 2
        penalty = finite / total
        var = marg / total - (mu / total) ** 2
        exp_corr = (between - penalty) / var
        assert abs(stats(expect)[0] - exp_corr) < 1.0e-10
        ed = dict(
            between=between, finite_penalty=penalty, variance=var, moment_r=exp_corr
        )
    return dict(
        r=orr,
        delta=od,
        rand=pval(orr, pr),
        diff_random=pval(od, pd),
        reverse=pval(orr, fr),
        analytic=ed,
        allowed=diag,
    )


def ranktest(rows):
    use = [q for h, q in rows if len(q) >= 3]
    assert all(len(q) == len(set(q)) for q in use)
    if not use:
        return dict(n=0, p=1.0)
    length = [len(v) for v in use]
    d = sum(path(ranks(q)) for q in use)
    return dict(n=len(use), **infer(length, d))


def recut(systems, limit, seed=SEED, n=B):
    """Selection before vs after reordering. Counts of eligible triples may vary."""
    rng = np.random.default_rng(seed)
    M = np.zeros((n, 7))
    o = np.zeros(7)
    for h, q in systems.items():
        u = q[perms(len(q))]
        valid = (u[:, :-1] < np.log(limit)) & (u[:, 1:] < np.log(limit))
        a = moments(u, valid)
        M += a[rng.integers(len(a), size=n)]
        o += a[0]
    rho, d = stats(M)
    r0, d0 = stats(o)
    return dict(
        cut=limit,
        r=r0,
        delta=d0,
        rand=pval(r0, rho),
        diff_random=pval(d0, d),
        n_in=int(o[0]),
        n_range=np.quantile(M[:, 0], [0.025, 0.975]).tolist(),
    )


def main():
    W, P = samples()
    R = subcatalog("radius")
    M = subcatalog("mass")
    old = {r["host"] for r in read("right") if r["overlap"] == "1"}
    unseen = {k: q for k, q in P.items() if k not in old}
    assert len(old) == 90 and len(split(unseen, 4)) in (127, 128)
    views = {
        "W_drawn": split(W, 4, "compress"),
        "W_triples": split(W, 4),
        "W_complete4": split(W, 4, "intact"),
        "W_uncut": split(W, np.inf),
        "P_drawn": split(P, 4),
        "P_complete4": split(P, 4, "intact"),
        "P_remove_gap_first": split(P, 4, "compress"),
        "P_broad": split(P, 25),
        "P_uncut": split(P, np.inf),
        "P_new4": split(unseen, 4),
        "P_shared4": split({h: q for h, q in P.items() if h in old}, 4),
        "radius4": split(R, 4),
        "radius25": split(R, 25),
        "mass4": split(M, 4),
    }
    assert len(pairs(views["P_drawn"])) == 331 and len(pairs(views["W_drawn"])) == 165
    out = {}
    ind = []
    for k, items in views.items():
        r = ranktest(items)
        z = conditional(items)
        out[k] = dict(
            stars=len({h for h, _ in items}),
            runs=len(items),
            triples=len(pairs(items)),
            rank=r,
            **z,
        )
        for h, q in items:
            x = tuple(ranks(q))
            ind.append(
                dict(
                    selection=k,
                    host=h,
                    n_gaps=len(q),
                    q="|".join("%.14g" % v for v in np.exp(q)),
                    ranks="|".join(map(str, x)),
                    jump=path(x),
                    E_jump=(len(q) ** 2 - 1) / 3,
                    informative=int(len(q) > 2),
                )
            )
    output("results/order_runs.csv", ind)
    for title, z, lim in [
        ("W_recut4", W, 4),
        ("P_recut4", P, 4),
        ("P_recut25", P, 25),
        ("P_new_recut4", unseen, 4),
    ]:
        out[title] = recut(z, lim)
    for field in ["rank", "rand", "diff_random", "reverse"]:
        holm({k: z[field] for k, z in out.items() if field in z}, "p")
    for k, z in out.items():
        r = z.get("rank", {})
        g = z["rand"]
        print(
            k,
            z.get("stars"),
            z.get("triples"),
            r.get("n"),
            r.get("D"),
            round(r.get("E", 0), 2),
            "path",
            round(r.get("p", 1), 5),
            "r/expected",
            round(z["r"], 4),
            round(g["mean"], 4),
            "p",
            round(g["p"], 5),
            round(g["holm_p"], 5),
            "distance",
            round(z["diff_random"]["p"], 5),
        )
    Path("results/arrange.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
