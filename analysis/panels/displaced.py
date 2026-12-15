"""Which stars without points in the broad plot could have supplied the residual pairs?"""

from catalogue import retro
from identify import accepted
from collections import Counter, defaultdict
import csv, math
from pathlib import Path
import numpy as np, itertools


def main():
    seen = {r["host"]: r for r in csv.DictReader(open("results/hosts.csv"))}
    ns = Counter(min(6, int(r["multiplicity"])) for r in seen.values())
    print("stars by multiplicity in 7", ns)
    p = defaultdict(list)
    for r in csv.DictReader(open("results/planets.csv")):
        p[r["host"]].append(float(r["days"]))
    for z in [4, 25]:
        qs = [np.diff(np.log(w)) < np.log(z) for w in p.values()]
        print(
            z,
            "stars",
            sum(q.any() for q in qs),
            "pairs",
            sum(q.sum() for q in qs),
            "planet contributors",
            sum((q.sum() + q[0] + ((~q[:-1]) & q[1:]).sum()) for q in qs),
            "split",
            [
                (h, q.tolist())
                for h, q in zip(p, qs)
                if q.sum() and q.sum() + 1 < sum(np.r_[q, False] | np.r_[False, q])
            ],
        )
    for mode in ["strict", "pub"]:
        print(mode)
        others = {}
        for h, v in retro(mode).items():
            if h in seen or len(v) < 3:
                continue
            ps = {
                k: sorted(set(float(q["pl_orbper"]) for q in rows if accepted(q)))
                for k, rows in v.items()
            }
            candidates = []
            for seq in itertools.combinations(sorted(ps), 3):
                for periods in itertools.product(*(ps[pl] for pl in seq)):
                    x, y, z = sorted(periods)
                    a, b = y / x, z / y
                    if min(a, b) < 1.16 or max(a, b) > 2670:
                        continue
                    if min(a, b) < 25 and max(a, b) >= 25:
                        candidates.append((min(a, b), max(a, b), x, y, z))
            if candidates:
                others[h] = (
                    len(v),
                    len(candidates),
                    [min(t) for t in zip(*candidates)],
                    [max(t) for t in zip(*candidates)],
                )
        print("omissions", len(others))
        for k, (n, m, lo, hi) in sorted(others.items()):
            print(k, n, m, np.round(lo, 4), np.round(hi, 4))


if __name__ == "__main__":
    main()
