"""Put the empirical spacing distribution back into the compact-system nulls.

The intact-host and slot-matched reallocations and feasible exchange of outer
gaps condition on different information. Report all comparisons, including
empty cells. An exchange is exact only under the stated conditional null.
"""

from collections import defaultdict
import math, json
from pathlib import Path
import numpy as np
from scipy.stats import binomtest
from arrange import samples, read, cks, split, periods, subcatalog, SEED, B, pval
from detect import properties
from catalogue import output
from inference import holm


def allocation(group, slot, seed):
    rng = np.random.default_rng(seed)
    sums = np.zeros(B)
    total = 0
    obs = mu = 0.0
    nfix = 0
    for key, rows in sorted(group.items()):
        a = np.array([v for h, v in rows])
        s, m = a.shape
        obs += a.var(1).sum()
        total += s
        if s == 1:
            nfix += 1
        # Under slot sampling, the gap in each column is independent of
        # *other columns* on a given row. Within-column draws are dependent.
        moment = (
            a.mean(0).var() + (1 - 1 / m) * a.var(0).mean()
            if slot
            else (1 - 1 / m) * a.size / (a.size - 1) * a.var()
        )
        mu += s * moment
        for j in range(0, B, 1000):
            b = min(B - j, 1000)
            if slot:
                draws = rng.permuted(np.broadcast_to(a, (b, s, m)), axis=1)
            else:
                draws = rng.permuted(
                    np.broadcast_to(a.ravel(), (b, a.size)), axis=1
                ).reshape(b, s, m)
            sums[j : j + b] += draws.var(2).sum(1)
    assert abs(sums.mean() - mu) <= 6 * sums.std() / math.sqrt(B) + 1.0e-13
    q = pval(obs / total, sums / total)
    q["n_draw"] = q.pop("n")
    return dict(
        stars=total,
        singletons=nfix,
        observed=float(obs / total),
        analytic=float(mu / total),
        **q,
    )


def swaps(group, span, inner, props, tag, rows):
    def cell(q):
        return math.floor(sum(q) / math.log(2) / span) if span else 0

    def eligible(star, q):
        if props is None:
            return True
        p = inner[star] * np.exp(np.r_[0.0, np.cumsum(q)])
        return bool(max(p) <= 1071 and (p < props[star][2]).all())

    c = defaultdict(list)
    d = defaultdict(int)
    for (m, radius), hs in sorted(group.items()):
        for h, q in hs:
            c[m, radius, cell(q)].append((h, q))
    for (m, rad, x), hs in sorted(c.items()):
        v = sorted(hs, key=lambda a: (inner[a[0]], a[0]))
        d["unpaired"] += len(v) % 2
        for (a, y), (b, z) in zip(v[::2], v[1::2]):
            d["pairs"] += 1
            sy = np.r_[y[:-1], z[-1]]
            sz = np.r_[z[:-1], y[-1]]
            delta = float(np.var(sy) + np.var(sz) - np.var(y) - np.var(z))
            # This sign is identical to the concordance of the outer log gap
            # with the mean log gap inside it. An elementary independent check.
            alt = 2 * (m - 1) / m**2 * (y[-1] - z[-1]) * (y[:-1].mean() - z[:-1].mean())
            assert abs(delta - alt) < 1.0e-12
            if cell(sy) != x or cell(sz) != x:
                result = "cut"
            elif not all(eligible(h, q) for h, q in [(a, y), (a, sy), (b, z), (b, sz)]):
                result = "snr"
            elif abs(delta) < 1.0e-12:
                result = "ties"
            elif delta > 0:
                result = "same"
            else:
                result = "swapped"
            d[result] += 1
            rows.append(
                dict(
                    group=tag,
                    span=span,
                    m=m,
                    radius=rad,
                    bin=x,
                    first=a,
                    second=b,
                    delta=delta,
                    verdict=result,
                )
            )
    n = d["same"] + d["swapped"]
    p = float(binomtest(d["same"], n).pvalue) if n else 1.0
    assert sum(map(len, group.values())) == d["unpaired"] + 2 * d["pairs"]
    return dict(
        p=p,
        informative=n,
        **{
            k: d[k]
            for k in ("pairs", "unpaired", "cut", "snr", "ties", "same", "swapped")
        },
    )


def main():
    W, P = samples()
    R = subcatalog("radius")
    props = properties()
    K = {v[0][6] for v in cks().values()}
    assert len(K) == 355
    ex = {r["host"] for r in read("hosts") if r["kic"] in K}
    assert {r["host"] for r in read("right") if r["overlap"] == "1"} <= ex
    wfirst = {h: row[0][0] for h, row in cks().items()}
    pfirst = {h: a[0] for h, a in periods().items()}
    v = {}
    w = {}
    roll = []
    detail = []
    for j, (name, data, inner) in enumerate(
        [
            ("W", W, wfirst),
            ("P", P, pfirst),
            ("Poutside", {h: q for h, q in P.items() if h not in ex}, pfirst),
        ]
    ):
        g = defaultdict(list)
        for h, q in split(data, 4, "intact"):
            rad = int(len(R.get(h, ())) == len(q)) if name != "W" else -1
            g[len(q), rad].append((h, q))
            caps = props[h][2] if name == "W" else []
            roll.append(
                dict(
                    group=name,
                    host=h,
                    m=len(q),
                    radius=rad,
                    first=inner[h],
                    q="|".join(map(str, q)),
                    limit="|".join(map(str, caps)),
                    variance=np.var(q),
                )
            )
        for mode in [0, 1]:
            v[name + ("-slots" if mode else "-all")] = allocation(
                g, mode, SEED + 2 * j + mode
            )
        for width in [0, 2, 1, 0.5]:
            w[name + "-" + str(width)] = swaps(
                g, width, inner, props if name == "W" else None, name, detail
            )
    for d in [v, w]:
        holm(d, "p")
        for k, r in d.items():
            print(
                k,
                " ".join(
                    "%s=%.6g" % (x, y)
                    for x, y in r.items()
                    if x not in {"band", "le", "ge", "n_draw", "sd"}
                ),
            )
    output("results/swaps.csv", detail)
    output("results/allocations.csv", roll)
    output("results/swap_totals.csv", [dict(name=k, **r) for k, r in w.items()])
    output(
        "results/allocation_totals.csv",
        [
            dict(name=k, **{f: x for f, x in r.items() if f != "band"})
            for k, r in v.items()
        ],
    )
    Path("results/pairing.json").write_text(
        json.dumps(dict(allocations=v, swaps=w), indent=2) + "\n"
    )


if __name__ == "__main__":
    main()
