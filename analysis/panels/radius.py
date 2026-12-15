"""Identify the *stated* radius and mass samples from their own observed gaps."""

from collections import Counter, defaultdict
from pathlib import Path
import re, math, csv, json
import numpy as np
from scipy.stats import pearsonr, spearmanr
from sourcepoints import coords
from catalogue import output
from candidates import blocks


def vectors(name):
    data = Path("work/" + name + ".bin").read_text()
    start = re.search("([.0-9]+) ([.0-9]+) ([.0-9]+) ([.0-9]+) re W n", data)
    x, y, w, h = map(float, start.groups())
    xy = np.array(re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm /P0 Do", data), float)
    a, b = np.cumsum(xy, axis=0).T
    # From the tick coordinates, the x axes span 1--26 and 1--26.1.
    log_x = (a - x) / w * math.log(26.1 if name.startswith("Avgmass") else 26)
    if name.startswith("Avgradius"):
        log_y = (b - 210.930065) * math.log(2) / (331.612161 - 210.930065)
    else:
        log_y = (b - 129.896303) * math.log(100) / (429.713043 - 129.896303)
    return log_x, log_y


def members():
    link = blocks()
    wide = coords(7)
    places = {
        r["host"]: int(r["component"])
        for r in csv.DictReader(open("results/hosts.csv"))
    }
    o = {}
    for h, i in places.items():
        v = wide[[int(r["fig7"]) - 1 for r in link[i]]]
        o[h] = np.r_[v[0, 0], v[:, 1]]
    return o


def main():
    gaps = members()
    keys = [(h, i) for h, s in gaps.items() for i in range(len(s))]
    v = np.concatenate(list(gaps.values()))
    result = {}
    for kind, n in [("radius", 554), ("mass", 125)]:
        x, y = vectors("Avg" + kind + "_pratio")
        assert len(x) == n
        D = abs(x[:, None] - v)
        print(
            kind,
            "range",
            np.exp(x).min(),
            np.exp(x).max(),
            "axis residual",
            np.percentile(D.min(1), [0, 10, 25, 50, 75, 90, 99, 100]),
        )
        print("best slope", np.cov([x, v[D.argmin(1)]])[0, 1] / np.var(x, ddof=1))
        print("r and rho", pearsonr(x, y), spearmanr(x, y))
        ok = D < 1.0e-9
        print("unique on both sides", Counter(ok.sum(1)), Counter(ok.sum(0)))
        if not (np.all(ok.sum(1) == 1) and np.all(ok.sum(0) <= 1)):
            continue
        subs = defaultdict(list)
        rows = []
        for j, k in enumerate(D.argmin(1)):
            host, slot = keys[k]
            subs[host].append((slot, x[j]))
            rows.append(
                dict(
                    mark=j + 1,
                    host=host,
                    position_within_7=slot + 1,
                    ratio=np.exp(x[j]),
                    mean=np.exp(y[j]),
                    log_residual=D[j, k],
                )
            )
        output("results/" + kind + "_membership.csv", rows)
        print("hosts", len(subs), "pairs", len(rows), "max log error", D.min(1).max())
        gaps_out = []
        for h, ls in subs.items():
            a, z = zip(*sorted(ls))
            if len(z) < 2 or a[-1] - a[0] + 1 != len(z):
                gaps_out.append((h, a))
        print("nonsequential", gaps_out[:15])
        if gaps_out:
            continue
        d = {h: np.array([q for j, q in sorted(rows)]) for h, rows in subs.items()}
        rpars = {
            "size": len(d),
            "residual": D.min(1).max(),
            "order_agrees": bool(all(ls == sorted(ls) for ls in subs.values())),
        }
        for L in [25, 6, 4]:
            c = math.log(L)
            t = np.array(
                [
                    (a, b)
                    for ps in d.values()
                    for a, b in zip(ps, ps[1:])
                    if max(a, b) < c
                ]
            )
            include = [len(ps) + 1 for ps in d.values() if max(ps) < c]
            print(
                L,
                "complete",
                len(include),
                sum(include),
                "triples",
                len(t),
                pearsonr(*t.T),
            )
            rpars[str(L)] = dict(
                n=len(t),
                stars_complete=len(include),
                nplanets_complete=sum(include),
                r=pearsonr(*t.T).statistic,
                rho=spearmanr(*t.T).statistic,
            )
        result[kind] = rpars
    Path("results/catalogues.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
