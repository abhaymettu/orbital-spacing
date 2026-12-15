"""Complete the period catalogue conditionally on the histogram margins. No Figure 8 refitting."""

import numpy as np
from pathlib import Path
from collections import Counter, defaultdict
from scipy.stats import pearsonr, spearmanr
from itertools import combinations, product
from catalogue import output, retro, info
from candidates import DATE
from identify import accepted
from binned import constraints, slot, slots, alternatives
import math, csv, json
from sourcepoints import coords


def read(f):
    return list(csv.DictReader(open("results/" + f + ".csv")))


def backbone():
    # Most accurate measurement sequence for each identified star. For truncated systems
    # leave the hidden period free. Its period bin can be learned only from the histogram.
    direct = {r["host"]: r for r in read("unordered") if r["dictionary"] == "pub"}
    full = defaultdict(list)
    for r in read("planets"):
        full[r["host"]].append(r["planet"])
    prior = defaultdict(dict)
    for h, w in direct.items():
        prior[h].update(
            zip(w["best_planets"].split("|"), map(float, w["best_periods"].split("|")))
        )
        assert set(prior[h]) <= set(full[h])
    return full, prior


def bin_ct(S, ps, m):
    return Counter((i, m, j) for i, j in slots(S, ps))


def signature(x):
    return tuple(sorted(x.items()))


def reconcile(mode, verbose=False):
    S = constraints()
    db = retro(mode)
    target = Counter(
        {
            (i, c + 3, j): int(q)
            for i, (e, z) in enumerate(S)
            for c, row in enumerate(z)
            for j, q in enumerate(row)
        }
    )
    names, known = backbone()
    for h, d in known.items():
        target.subtract(bin_ct(S, list(d.values()), min(len(names[h]), 6)))
    assert all(j >= 0 and n >= 0 for (i, c, j), n in target.items()), [
        (k, v) for k, v in target.items() if v < 0 or k[-1] < 0
    ]
    target = +target
    needed = Counter({3: 184, 4: 65, 5: 22, 6: 11}) - Counter(
        min(len(t), 6) for t in names.values()
    )
    assert needed == {3: 10}
    assert Counter(sum(([i] * q for (i, c, j), q in target.items()), [])) == {
        0: 34,
        1: 10,
        2: 7,
    }
    # Every unrepresented system must be a triple. The histogram has 10
    # additional ratios <25 and no other multiplicity can supply any of them.
    assert all((i == 0 and c == 4) or c == 3 for i, c, j in target)
    groups = defaultdict(lambda: defaultdict(list))
    for h, vs in alternatives(db).items():
        for short, long, ps, pnames in vs:
            sig = bin_ct(S, ps, 3)
            if sig <= target:
                groups[h][signature(sig)].append((pnames, ps))
    for h, pl in names.items():
        if len(pl) == len(known[h]):
            continue
        assert len(pl) == 4 and len(known[h]) == 3
        missing = next(p for p in pl if p not in known[h])
        for v in sorted({float(r["pl_orbper"]) for r in db[h][missing] if accepted(r)}):
            hyp = dict(known[h])
            hyp[missing] = v
            x = [hyp[k] for k in pl]
            if (x[1] / x[0] if pl[0] == missing else x[3] / x[2]) < 25:
                continue
            sig = bin_ct(S, x, 4) - bin_ct(S, list(known[h].values()), 4)
            if sig <= target:
                groups[h][signature(sig)].append(((missing,), (v,)))
    if verbose:
        for h, by in sorted(groups.items()):
            print(mode, h, len(by), [len(x) for x in by.values()])

    # Solve the exact cover in bin space first. Choices in the same cells stay ambiguous.
    def walk(rem, used):
        if not rem:
            yield used
            return
        opts = defaultdict(list)
        for h, by in groups.items():
            if h in used:
                continue
            for sig in by:
                if all(rem[k] >= n for k, n in sig):
                    for k, n in sig:
                        opts[k].append((h, sig))
        k = min(rem, key=lambda k: len(opts[k]))
        for h, sig in opts[k]:
            yield from walk(rem - Counter(dict(sig)), used | {h: sig})

    covers = set(tuple(sorted(solution.items())) for solution in walk(target, {}))
    print("covers", mode, len(covers))
    return S, db, groups, sorted(covers), known, names


def edges(ps, cut=None):
    q = np.diff(np.log(ps))
    return [
        (a, b) for a, b in zip(q, q[1:]) if cut is None or max(a, b) < math.log(cut)
    ]


def panelstats(d, limit):
    pairs = np.array([p for ps in d.values() for p in edges(ps, limit)])
    r = pearsonr(*pairs.T)
    rho = spearmanr(*pairs.T)
    return dict(
        n=len(pairs),
        log=float(r.statistic),
        p=float(r.pvalue),
        rho=float(rho.statistic),
        raw=float(pearsonr(*np.exp(pairs.T)).statistic),
    )


def validate(S, known, names):
    dates = {h: tuple(known[h][p] for p in names[h]) for h in known}
    q = [(a, b, b / a, h) for h, v in dates.items() for a, b in zip(v, v[1:])]
    stats = []
    out = []
    assert len(q) == 709 and min(z[2] for z in q) > 1.17
    for cut in [None, 25, 4]:
        select = [r for r in q if cut is None or r[2] < cut]
        pairs = len(select)
        planets = {(h, z) for a, b, c, h in select for z in (a, b)}
        stars = {s[3] for s in select}
        runs = len(planets) - pairs
        m = [len(names[r[3]]) for r in select]
        y = np.array([s[2] for s in select])
        obs = panelstats(dates, cut)
        obs.update(
            cut=cut,
            pairs=pairs,
            planets=len(planets),
            stars=len(stars),
            runs=runs,
            mult_pearson_raw=float(pearsonr(m, y).statistic),
            mult_pearson_log=float(pearsonr(m, np.log(y)).statistic),
            mult_spearman=float(spearmanr(m, y).statistic),
        )
        print(
            "pairs",
            cut,
            pairs,
            len(planets),
            len(stars),
            runs,
            "triples",
            obs["n"],
            "r",
            round(obs["log"], 6),
            "multiplicity raw/log",
            round(obs["mult_pearson_raw"], 5),
            round(obs["mult_pearson_log"], 5),
        )
        stats.append(obs)
    for i, (e, v) in enumerate(S):
        for u, y in enumerate(v):
            m = u + 3
            w = [ps for h, ps in dates.items() if min(6, len(ps)) == m]
            pred = Counter(j for ps in w for k, j in slots(S, ps) if k == i)
            assert pred == Counter({j: int(c) for j, c in enumerate(y)})
            for j, c in enumerate(y):
                out.append(
                    dict(
                        figure=[2, 5, 6][i],
                        multiplicity="6+" if m == 6 else m,
                        bin=j + 1,
                        lower=e[j],
                        upper=e[j + 1],
                        published=int(c),
                        recovered=pred[j],
                    )
                )
    output("results/margins.csv", out)
    return dates, stats


def main():
    source = {}
    for mode in ["pub", "strict", "all"]:
        S, db, groups, covers, known, names = reconcile(mode, mode == "pub")
        cs = []
        for sol in covers:
            m = {h: len(groups[h][sig]) for h, sig in sol}
            cs.append(dict(counts=m, solutions=math.prod(m.values())))
        source[mode] = cs
        print(
            mode,
            "feasible host sets",
            len(set(tuple(q["counts"]) for q in cs)),
            sum(c["solutions"] for c in cs),
        )
        if mode != "pub" or not covers:
            continue
        possibilities = []
        for hn, sig in covers[0]:
            vs = groups[hn][sig]
            batch = []
            for pnames, ps in vs:
                select = []
                for pl, t in zip(pnames, ps):
                    rs = [
                        r
                        for r in db[hn][pl]
                        if accepted(r) and float(r["pl_orbper"]) == t
                    ]
                    select.append(
                        max(
                            rs,
                            key=lambda r: (
                                r["limit"] == "0",
                                r["releasedate"] <= DATE,
                                r["pl_pubdate"],
                                r["releasedate"],
                                info(r),
                            ),
                        )
                    )
                score = (
                    min(r["pl_pubdate"] or "" for r in select),
                    sum(
                        (int(r["pl_pubdate"][:4]) if r["pl_pubdate"] else 0)
                        for r in select
                    ),
                    ps,
                )
                batch.append((score, pnames, ps))
                possibilities.append(
                    dict(
                        host=hn,
                        planets="|".join(pnames),
                        days="|".join(map(str, ps)),
                        references="|".join(map(info, select)),
                    )
                )
            _, planets, days = max(batch)
            if hn not in names:
                names[hn] = list(planets)
            known[hn].update(zip(planets, days))
        output("results/hidden_candidates.csv", possibilities)
        print(
            "extension names", [h for h in known if len(names[h]) == 3 and h in groups]
        )
        dates, stats = validate(S, known, names)
        rows = []
        for h in sorted(dates):
            for m, k in enumerate(names[h]):
                d = known[h][k]
                refs = [
                    q for q in db[h][k] if accepted(q) and float(q["pl_orbper"]) == d
                ]
                r = max(
                    refs,
                    key=lambda r: (
                        r["limit"] == "0",
                        r["releasedate"] <= DATE,
                        r["pl_pubdate"],
                        r["releasedate"],
                        info(r),
                    ),
                )
                inferred = any(k in z["planets"].split("|") for z in possibilities)
                rows.append(
                    dict(
                        host=h,
                        planet=k,
                        days=d,
                        rank=m + 1,
                        multiplicity=len(names[h]),
                        outside=int(inferred),
                        discovery=r["discoverymethod"],
                        flag_transit=r["tran_flag"],
                        limit=r["limit"],
                        source=info(r),
                        published=r["pl_pubdate"],
                        released=r["releasedate"],
                        status=r.get("status", "retained"),
                    )
                )
        output("results/parent.csv", rows)
        print(
            "method",
            Counter(r["discovery"] for r in rows),
            "RV above 637",
            Counter(r["discovery"] for r in rows if r["days"] > 637),
        )
        print("median periods", np.percentile([r["days"] for r in rows], [25, 50, 75]))
        source["witness"] = stats
    Path("results/parent.json").write_text(json.dumps(source, indent=2) + "\n")


if __name__ == "__main__":
    main()
