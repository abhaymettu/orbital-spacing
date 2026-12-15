"""Complete cutoff curve, supplementary shapes, and the effect of how a host is counted."""

from arrange import cks, samples, read, split, subcatalog
from residual import star_kic
from catalogue import output
from inference import summarize
from scipy.stats import spearmanr, pearsonr
import numpy as np, math


def triples(d, min_m=2):
    return [
        dict(
            key=h,
            x=np.exp(x),
            y=np.exp(y),
            i=j,
            n=len(q) + 1,
            peak=max(x, y),
            whole=np.exp(max(q)),
        )
        for h, q in d.items()
        if len(q) >= min_m
        for j, (x, y) in enumerate(zip(q, q[1:]))
    ]


def curves(rows, points, tag):
    z = []
    for t in points:
        use = [r for r in rows if r["peak"] < t]
        if len(use) < 4:
            continue
        x, y = np.log([(r["x"], r["y"]) for r in use]).T
        r, p = pearsonr(x, y)
        z.append(
            dict(
                selection=tag,
                cut_strict=np.exp(t),
                included_max=np.exp(max(q["peak"] for q in use)),
                hosts=len({q["key"] for q in use}),
                n=len(x),
                r=r,
                p=p,
                raw=pearsonr(np.exp(x), np.exp(y)).statistic,
                rho=spearmanr(x, y).statistic,
            )
        )
    return z


def main():
    W, P = samples()
    new = {a["host"]: a for a in read("hosts")}
    K = {q[0][6] for q in cks().values()}
    ids = star_kic()
    A = triples(P)
    print(
        "gap range",
        np.exp(np.min(np.concatenate(list(P.values())))),
        np.exp(np.max(np.concatenate(list(P.values())))),
    )
    thresholds = sorted(set(r["peak"] for r in A if r["peak"] >= math.log(1.7)))
    # At threshold equal to a peak, omit the block of tied triples.
    # The next distinct threshold therefore samples each attainable point set.
    grid = [
        1.7,
        1.8,
        2,
        2.5,
        3,
        3.5,
        4,
        5,
        6,
        8,
        10,
        12,
        15,
        20,
        25,
        30,
        40,
        50,
        100,
        2662,
        3000,
    ]
    rows = curves(A, thresholds + [math.log(3000)], "events")
    rows += curves(A, list(map(math.log, grid)), "grid")
    rows += curves(triples(P, 3), list(map(math.log, grid)), "multis")
    output("results/cutoffs.csv", rows)
    for kind in ["events", "grid", "multis"]:
        v = [r for r in rows if r["selection"] == kind]
        best = max(v, key=lambda r: r["r"])
        m = min([u for u in v if u["cut_strict"] <= 25.00001], key=lambda u: u["r"])
        print(
            kind,
            "maximum",
            best["n"],
            best["included_max"],
            best["cut_strict"],
            best["r"],
            "low",
            m["n"],
            m["r"],
        )
    tab = []
    for group, q in [
        ("P", P),
        ("PnonCKS", {h: v for h, v in P.items() if ids.get(h) not in K}),
        ("W", W),
        ("R", subcatalog("radius")),
    ]:
        z = triples(q)
        for limit in [1.7, 4, 25, 2662, 3000]:
            base = [t for t in z if max(t["x"], t["y"]) < limit]
            for method in [
                "all",
                "first",
                "last",
                "three",
                "four_plus",
                "intact",
                "equal_star",
                "symmetric",
            ]:
                a = base
                if method in ["first", "last"]:
                    a = list(
                        {
                            r["key"]: r
                            for r in (base if method == "last" else reversed(base))
                        }.values()
                    )
                if method == "three":
                    a = [r for r in base if r["n"] == 3]
                if method == "four_plus":
                    a = [r for r in base if r["n"] >= 4]
                if method == "intact":
                    a = [r for r in base if r["whole"] < limit]
                if method == "symmetric":
                    a = base + [dict(t, x=t["y"], y=t["x"]) for t in base]
                if len({r["key"] for r in a}) < 4:
                    continue
                s = summarize(a, weighted=method == "equal_star")
                x, y = np.log([(q["x"], q["y"]) for q in a]).T
                n = len(a) // (2 if method == "symmetric" else 1)
                tab.append(
                    dict(
                        sample=group,
                        limit=limit,
                        method=method,
                        n=n,
                        stars=s["hosts"],
                        r=s["r"],
                        se=s["se"],
                        lo=s["waldCI"][0],
                        hi=s["waldCI"][1],
                        larger_outside=int(sum(y > x)),
                        log_direction=float(np.mean(y - x)),
                    )
                )
    output("results/cutoff_sensitivity.csv", tab)
    for r in tab:
        if (
            r["limit"] in (4, 25, 2662, 3000)
            and r["sample"] in ("P", "PnonCKS")
            and r["method"] == "all"
        ):
            print(
                r["sample"],
                r["limit"],
                r["stars"],
                r["n"],
                *[round(r[k], 5) for k in ("r", "lo", "hi")],
            )


if __name__ == "__main__":
    main()
