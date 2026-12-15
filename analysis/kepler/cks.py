"""Recompute Figure 7 using both interpretations of the published cut."""

import collections, csv, json
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "panels"))
from pathlaw import ranks, path, infer


def get():
    hosts = collections.defaultdict(list)
    for line in Path("raw/table1.dat").read_text().splitlines():
        if line.startswith("K0"):
            hosts[line[:6]].append(
                (F(line[68:82]), F(line[146:160]), line[16:25], int(line[7:15]))
            )
    assert len(hosts) == 355 and sum(map(len, hosts.values())) == 909
    primary = {}
    reported = {}
    check = []
    for host, h in sorted(hosts.items()):
        h.sort()
        p = [row[0] for row in h]
        q = [b / a for a, b in zip(p, p[1:])]
        qr = [row[1] for row in h[1:]]
        if len(h) >= 3:
            primary[host] = q
            reported[host] = qr
        check.extend(
            [
                (host, row[2], float(z), float(row[1]), abs(float(z - row[1])))
                for row, z in zip(h, [F(0)] + q)
            ]
        )
    return primary, reported, check


def measures(systems, whole, keep_equal=False, save=False):
    points = []
    hosts = collections.Counter()
    planets = set()

    def ok(v):
        return v <= 4 if keep_equal else v < 4

    for host, q in systems.items():
        if whole and not ok(max(q)):
            continue
        for j, (a, b) in enumerate(zip(q, q[1:])):
            if ok(a) and ok(b):
                points.append((host, j, float(a), float(b)))
                hosts[host] += 1
                planets.update((host, i) for i in range(j, j + 3))
    if save:
        with open(
            "results/cks-" + ("hosts" if whole else "triples") + ".csv", "w"
        ) as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["host", "i", "x", "y"])
            w.writerows(points)
    xy = np.array([x[2:] for x in points]).T
    return dict(
        stars=len(hosts),
        planets=len(planets),
        triples=len(points),
        r=float(np.corrcoef(xy)[0, 1]),
        r_log=float(np.corrcoef(np.log(xy))[0, 1]),
        by_triples=dict(collections.Counter(hosts.values())),
    )


def shuffle(systems, whole, N=50000):
    g = np.random.default_rng(20261215)
    moments = np.zeros((6, N + 1))
    for q in systems.values():
        if whole and max(q) >= 4:
            continue
        q = np.array(q, float)
        z = np.vstack([q, q[np.argsort(g.random((N, len(q))), axis=1)]])
        x = z[:, :-1]
        y = z[:, 1:]
        include = (x < 4) & (y < 4)
        for row, z in zip(moments, (include, x, y, x * x, y * y, x * y)):
            row += (include * z).sum(axis=1)
    n = moments[0]
    a, b, c, d, e = moments[1:] / n
    r = (e - a * b) / np.sqrt((c - a * a) * (d - b * b))
    q = np.quantile(r[1:], [0.025, 0.5, 0.975])
    assert np.isclose(r[0], measures(systems, whole)["r"])
    return dict(
        r=float(r[0]),
        band=q.tolist(),
        inside=bool(q[0] <= r[0] <= q[-1]),
        n=N,
        ge=int(sum(r[1:] >= r[0])),
        le=int(sum(r[1:] <= r[0])),
    )


def main():
    p, r, checks = get()
    out = dict(
        n_stars3=len(p),
        max_discrepancy=max(z[-1] for z in checks),
        discrepant=[z for z in checks if z[-1] > 1e-6],
        equal4=sum(q.count(4) for q in p.values()),
    )
    print(len(p), len(out["discrepant"]), out["max_discrepancy"], out["equal4"])
    for sample, s in [("period", p), ("tabulated", r)]:
        for name, full in [("triples", False), ("systems", True)]:
            key = sample + "_" + name
            out[key] = measures(s, full, save=(sample == "period"))
            out[key]["allow_equal"] = measures(s, full, True)
            out[key]["shuffle"] = shuffle(s, full)
            print(key, {k: v for k, v in out[key].items() if k != "allow_equal"})
    four = [q for q in p.values() if max(q) < 4 and len(q) >= 3]
    assert all(len(q) == len(set(q)) for q in four)
    out["order"] = dict(
        n=len(four), **infer([len(q) for q in four], sum(path(ranks(q)) for q in four))
    )
    print("order", out["order"])
    Path("results/cks.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
