"""Independent catalogue screens. Do not tune these to specific systems."""

import csv, itertools, json, math, re
from collections import defaultdict, Counter
from statistics import median
from pathlib import Path
import numpy as np
from graph import read
from reconstruct import recover

DATE = "2024-06-28"


def records():
    rows = list(csv.DictReader(open("raw/orbits.csv")))
    sets = defaultdict(lambda: defaultdict(list))
    for r in rows:
        sets[r["hostname"]][r["pl_name"]].append(r)
    return sets


def asof(sets, last=DATE):
    return {
        h: {
            p: [r for r in rows if r["releasedate"] and r["releasedate"] <= last]
            for p, rows in ps.items()
            if any(r["releasedate"] and r["releasedate"] <= last for r in rows)
        }
        for h, ps in sets.items()
    }


def usable(r):
    return bool(
        r["pl_orbper"] and float(r["pl_orbper"]) > 0 and r["pl_orbperlim"] in ("", "0")
    )


def byperiod(names):
    def key(k):
        xs = [float(r["pl_orbper"]) for r in names[k] if usable(r)]
        return median(xs) if xs else float("inf")

    return sorted(names, key=key)


def choice(cands, key):
    def precision(r):
        if not (r["pl_orbpererr1"] and r["pl_orbpererr2"]):
            return -1000.0
        return -(
            abs(float(r["pl_orbpererr1"])) + abs(float(r["pl_orbpererr2"]))
        ) / float(r["pl_orbper"])

    def score(r):
        d = r.get("releasedate")
        p = precision(r)
        sel = {
            "latest": (d, p),
            "default": (r.get("default_flag"), d, p),
            "precise": (p, d),
            "dated": (p > -1000, r.get("pl_pubdate"), d, p),
            "published": (r.get("pl_pubdate"), d, p),
        }
        return sel[key]

    valid = [r for r in cands if usable(r)]
    return max(valid, key=score) if valid else None


def table(sets, key="latest", stars=False):
    out = {}
    for h, p in sets.items():
        if len(p) < 3:
            continue
        sel = [choice(rs, key) for rs in p.values()]
        if None in sel:
            continue
        if any(r["cb_flag"] == "1" for r in sel):
            continue
        if stars and any(r["sy_snum"] != "1" for r in sel):
            continue
        out[h] = sorted(sel, key=lambda r: float(r["pl_orbper"]))
    return out


def events(tab, cut, rule="consecutive"):
    for h, rows in sorted(tab.items()):
        xs = np.array([float(r["pl_orbper"]) for r in rows])
        q = xs[1:] / xs[:-1]
        if rule == "whole" and max(q) >= cut:
            continue
        if rule == "compress":
            idx = np.where(q < cut)[0].tolist()
        else:
            idx = list(range(len(q)))
        for i, j in zip(idx, idx[1:]):
            if max(q[i], q[j]) < cut:
                yield h, len(xs), i, j, q[i], q[j]


def covar(a):
    return float(np.corrcoef(a.T)[0, 1])


def summary(data, ref):
    hosts = {r[0] for r in data}
    pairs = {(h, k) for h, n, i, j, x, y in data for k in (i, j)}
    planets = {(h, k) for h, n, i, j, x, y in data for k in (i, i + 1, j, j + 1)}
    logxy = np.log(np.array([r[4:] for r in data]))
    dmat = np.abs(ref[:, None, :] - logxy[None, :, :]).max(2)
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import maximum_bipartite_matching

    return dict(
        n_mark=len(data),
        n_star=len(hosts),
        n_planet=len(planets),
        n_pair=len(pairs),
        log_r=covar(logxy),
        raw_r=covar(np.exp(logxy)),
        matches=[
            int(
                (
                    maximum_bipartite_matching(csr_matrix(dmat < t), perm_type="column")
                    >= 0
                ).sum()
            )
            for t in [3e-5, 0.0003, 0.003, 0.03]
        ],
    )


def blocks():
    groups = defaultdict(list)
    for r in csv.DictReader(open("results/linkage.csv")):
        groups[int(r["component"])].append(r)
    return groups


def ratios(rows):
    return np.log([float(rows[0]["x7"])] + [float(r["y7"]) for r in rows])


def simple_match(t):
    blocks0 = blocks()
    n_exact = 0
    hits = []
    for i, rows in blocks0.items():
        c = int(rows[0]["multiplicity"])
        a = ratios(rows)
        cand = []
        for h, rr in t.items():
            n = len(rr)
            if c != n:
                continue
            xy = np.diff(np.log([float(r["pl_orbper"]) for r in rr]))
            for j in range(len(xy) - len(a) + 1):
                cand.append((max(abs(xy[j : j + len(a)] - a)), h, j))
        if not cand:
            continue
        best = min(cand)
        n_exact += best[0] < 3e-5
        hits.append((i, *best, c))
    print(
        "within 3e-5",
        n_exact,
        "worst",
        [
            (int(i), h, round(float(d), 5), c)
            for i, d, h, j, c in sorted(hits, key=lambda t: -t[1])[:13]
        ],
    )
    return hits


def main():
    sets = records()
    old = asof(sets)
    comp = defaultdict(lambda: defaultdict(list))
    for r in csv.DictReader(open("raw/composite.csv")):
        comp[r["hostname"]][r["pl_name"]].append(r)
    print(
        "all PS",
        len(sets),
        "ever-recorded rows",
        sum(len(r) for p in sets.values() for r in p.values()),
    )
    print(
        "date count>=3 with no period screen",
        Counter(len(p) for p in old.values() if len(p) >= 3),
    )
    print(
        "historical with invalid period",
        [
            (h, p)
            for h, n in old.items()
            if len(n) >= 3
            for p, rs in n.items()
            if not any(map(usable, rs))
        ],
    )
    report = {}
    for name, db, key, single in [
        ("asof-" + key, old, key, False)
        for key in ["latest", "default", "precise", "published", "dated"]
    ] + [
        ("asof-single", old, "latest", True),
        ("live-default", sets, "default", False),
        ("live-composite", comp, "latest", False),
    ]:
        tab = table(db, key, single)
        o = dict(
            hosts=len(tab),
            planets=sum(map(len, tab.values())),
            transits=sum(
                y["discoverymethod"] == "Transit" for rows in tab.values() for y in rows
            ),
        )
        for k, cut in [(7, 25), (8, 4)]:
            ref = read(k)[0]
            for rule in ["consecutive", "whole", "compress"]:
                o[str(k) + "-" + rule] = summary(list(events(tab, cut, rule)), ref)
        print(
            name,
            "hosts",
            o["hosts"],
            "planets",
            o["planets"],
            "transit",
            o["transits"],
            [
                (o[x]["n_mark"], o[x]["n_star"], o[x]["matches"])
                for x in ["7-consecutive", "8-consecutive"]
            ],
        )
        if name in ["asof-latest", "asof-default"]:
            simple_match(tab)
        report[name] = o
    Path("results/nasa-screens.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    main()
