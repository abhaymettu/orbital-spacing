"""Determine how many links the aggregate plots support before naming any star."""

from collections import Counter
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
import json, csv


def read(k):
    raw = np.loadtxt("../chains/results/fig%d.csv" % k, delimiter=",", skiprows=1)
    return np.log(raw[:, 2:]), raw[:, 1].astype(int)


def links(a, c, eps=3e-5, colour=True, order=False):
    D = abs(a[:, 1, None] - a[None, :, 0])
    g = (D <= eps) & ~np.eye(len(a), dtype=bool)
    if colour:
        g &= c[:, None] == c[None, :]
    if order:
        g &= np.eye(len(a), k=1, dtype=bool)
    return g, D


def paths(n, E):
    start = set(range(n)) - set(E.values())
    result = []
    for i in sorted(start):
        s = [i]
        while s[-1] in E:
            assert E[s[-1]] not in s
            s.append(int(E[s[-1]]))
        result.append(s)
    assert sum(map(len, result)) == n
    return result


def main():
    out = {}
    for k, count in [(7, 272), (8, 217)]:
        a, c = read(k)
        out[str(k)] = {}
        for colour, order in [
            (False, False),
            (True, False),
            (False, True),
            (True, True),
        ]:
            table = []
            for eps in [1e-5, 3e-5, 5e-5, 1e-4]:
                ok, D = links(a, c, eps, colour, order)
                ix, iy = np.where(ok)
                match = maximum_bipartite_matching(csr_matrix(ok), perm_type="column")
                v = dict(
                    eps=eps,
                    edges=int(len(ix)),
                    max_matching=int(sum(match >= 0)),
                    single=int(sum((ok.sum(1)[ix] == 1) & (ok.sum(0)[iy] == 1))),
                    back=int(sum(iy < ix)),
                    nonconsecutive=int(sum(iy != ix + 1)),
                    error=float(max(D[ix, iy], default=0)),
                )
                table.append(v)
                if eps == 3e-5:
                    print(
                        k,
                        "col",
                        int(colour),
                        "order",
                        int(order),
                        "need",
                        len(a) - count,
                        v,
                    )
                    off = np.where(iy != ix + 1)[0]
                    if len(off) and len(off) < 12:
                        print(
                            "off",
                            [
                                (int(ix[i] + 1), int(iy[i] + 1), float(D[ix[i], iy[i]]))
                                for i in off
                            ],
                        )
                    if order:
                        q = paths(len(a), dict(zip(ix, iy)))
                        print(
                            "runs",
                            len(q),
                            "by colour and length",
                            dict(Counter((int(c[s[0]]), len(s)) for s in q)),
                        )
                        v["paths"] = [[i + 1 for i in p] for p in q]
                out[str(k)][f"colour{int(colour)}order{int(order)}"] = table
        print("panel", k, "first", (np.exp(a[:5])).round(6))
    a, c = read(7)
    b, d = read(8)
    filtered = a.max(1) < np.log(4)
    print(
        "kept indices in order",
        np.max(abs(a[filtered] - b)),
        "multiplicity changes",
        sum(c[filtered] != d),
    )
    out["ordering"] = dict(
        n_colour_changes=int(sum(c[filtered] != d)),
        max_aligned=float(np.max(abs(a[filtered] - b))),
    )
    Path("results/graph.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
