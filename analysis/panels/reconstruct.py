"""Recover planet runs using both panels. No sky catalogue, no relying on point order."""

from graph import read, links, paths
import numpy as np
import csv, json
from pathlib import Path
from collections import Counter
from scipy.stats import spearmanr, pearsonr
from scipy.spatial.distance import cdist


def graph(k, eps=3e-5):
    a, c = read(k)
    g, delta = links(a, c, eps)
    g &= c[:, None] > 3
    ix, iy = np.where(g)
    es = dict(zip(map(int, ix), map(int, iy)))
    if not (len(ix) == len(es) == len(set(es.values()))):
        return None
    q = paths(len(c), es)
    if any(len(p) > c[p[0]] - 2 for p in q):
        return None
    return q, es, delta


def recover(verbose=False):
    wide, c = read(7)
    xy, d = read(8)
    broad, e, D = graph(7)
    runs, tight, F = graph(8)
    assert len(broad) == 272 and len(e) == 141
    assert len(runs) == 218 and len(tight) == 113
    ids = np.zeros(len(wide), int)
    for j, p in enumerate(broad, 1):
        ids[p] = j
    valid = wide.max(axis=1) < np.log(4)
    mat = cdist(xy, wide, metric="chebyshev")
    # one possible home, including colour, without ordering by point number
    feasible = (mat < 3e-5) & (d[:, None] == c[None, :])
    assert np.all(feasible.sum(1) == 1) and np.all(feasible.sum(0) == valid.astype(int))
    ii = feasible.argmax(axis=1)
    assert np.array_equal(ii, np.where(valid)[0])
    fused = ids[ii]
    # split broad runs exactly at each removed link, no recompression
    sub = {v: k for k, v in enumerate(ii)}
    assert tight == {sub[i]: sub[j] for i, j in e.items() if i in sub and j in sub}
    join = Counter(int(fused[q[0]]) for q in runs)
    splits = [s for s, z in join.items() if z > 1]
    assert len(splits) == 1 and len(join) == 217
    assert len(broad[splits[0] - 1]) == 6 and sum(c == 8) == 6
    rows = []
    for n, p in enumerate(broad, 1):
        for j, i in enumerate(p):
            rows.append(
                (
                    i + 1,
                    int(sub[i]) + 1 if i in sub else "",
                    n,
                    int(c[i]),
                    j + 1,
                    *np.exp(wide[i]),
                )
            )

    def pl(components):
        return dict(
            runs=len(components),
            triples=sum(map(len, components)),
            pairs=sum(len(p) + 1 for p in components),
            planets=sum(len(p) + 2 for p in components),
        )

    out = dict(
        f7=pl(broad),
        f8=pl(runs),
        f8_hosts=int(len(join)),
        f7_hosts=len(broad),
        split=splits[0],
        split_details=[list(q) for q in rows if q[2] in splits],
        checks={},
    )
    for k in [7, 8]:
        a, color = read(k)
        g, _ = links(a, color, 1e-5)
        invalid = np.array(np.where(g & (color[:, None] == 3))).T
        g, _ = links(a, color, 3e-5)
        ok = g & (color[:, None] > 3)
        g2, _ = links(a, color, 1e-5)
        ix, iy = np.where(ok)
        eps = {}
        for tol in [1e-5, 3e-5, 5e-5, 1e-4]:
            mask, dist = links(a, color, tol)
            mask &= color[:, None] > 3
            eps[str(tol)] = dict(
                edges=int(mask.sum()),
                extra=int(np.sum(mask & ~ok)),
                lost=int(np.sum(ok & ~mask)),
                unsplit=graph(k, tol) is not None,
            )
        out["checks"][str(k)] = dict(
            illegal_n3=(invalid + 1).tolist(),
            largest_valid_error=float(dist[ok].max()),
            smallest_excluded_error=float(
                dist[
                    (~ok)
                    & (color[:, None] == color[None, :])
                    & (color[:, None] > 3)
                    & (~np.eye(len(a), dtype=bool))
                ].min()
            ),
            stability=eps,
            order_valid=bool(np.all(iy == ix + 1)),
        )
    if verbose:
        print("The colour-3 match is impossible, independent of order.")
        print(out)
    return out, rows, ids, fused


if __name__ == "__main__":
    out, rows, _, _ = recover(True)
    Path("results/recovered.json").write_text(json.dumps(out, indent=2) + "\n")
    with open("results/linkage.csv", "w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(
            ["fig7", "fig8", "component", "multiplicity", "within_run", "x7", "y7"]
        )
        wr.writerows(rows)
    left = np.loadtxt("../kepler/results/plot.csv", delimiter=",", skiprows=1)[:, 2:]
    right = np.exp(read(8)[0])
    for v in [left, right]:
        print("Spearman, Pearson", len(v), spearmanr(*v.T), pearsonr(*np.log(v.T)))
