"""Calibrate vector coordinates in both versions. Never infer a particular author workflow from a fit."""

import csv, re, json
from pathlib import Path
import numpy as np
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from cks import get


def extract():
    # Preprint in form coordinates. One circular symbol after y=x is a legend.
    pre = Path("work/1706.06204-Im7.bin").read_text().split("0.122 0.467 0.706 RG")[0]
    hits = re.findall(r"^([.0-9]+) ([.0-9]+) m\n((?:[-.0-9 ]+ c\n){8})b\s*$", pre, re.M)
    c = []
    for x, y, arcs in hits:
        top = float(arcs.splitlines()[3].split()[-2])
        assert abs(top - float(y) - 3.162) < 0.004
        c.append((float(x), (float(y) + top) / 2))
    a = (np.array(c) - [62.728, 48.815]) / 326.16
    # Final issue. Separate stroked and filled paths. Only one counts.
    final = (
        Path("work/w18final.bin")
        .read_bytes()
        .decode("latin1")
        .split(".12157 .46667 .70588 RG")[0]
    )
    hits = re.findall(
        r"^q 1 0 0 1 ([.0-9]+) ([.0-9]+) cm 0 0 m\n((?:[-.0-9 ]+ c\n){8})([fs])\nQ",
        final,
        re.M,
    )
    c = []
    stroke = []
    for x, y, arcs, fill in hits:
        top = float(arcs.splitlines()[3].split()[-2])
        if abs(top - 1.924) > 0.006:
            continue
        (c if fill == "f" else stroke).append((float(x), float(y) + top / 2))
    assert c == stroke
    b = (np.array(c) - [82.079, 537.32]) / [198.501, 198.502]
    print("counts", len(a), len(b), len(stroke))
    assert a.shape == b.shape
    assert np.max(abs(a - b)) < 0.0001
    return 4**a, 4**b


def main():
    pre, final = extract()
    table = list(csv.DictReader(Path("results/cks-triples.csv").open()))
    points = np.array([[float(r["x"]), float(r["y"])] for r in table])
    out = {}
    for name, v in [("pre", pre), ("published", final)]:
        s = cdist(np.log(v), np.log(points), metric="chebyshev")
        # Compare nearest-neighbor and one-to-one assignment at 0.01% per axis.
        i, j = linear_sum_assignment(np.minimum(s, 0.000101))
        use = s[i, j] < 0.0001
        iv, jv = i[use], j[use]
        extra = [(h, list(v[h])) for h in range(len(v)) if h not in iv]
        missing = [(h, table[h]) for h in range(len(points)) if h not in jv]
        summary = dict(
            raw=float(np.corrcoef(v.T)[0, 1]),
            log=float(np.corrcoef(np.log(v.T))[0, 1]),
            n=len(v),
            matched=len(iv),
            extra=extra,
            missing=missing,
            max_match=float(max(s[iv, jv])),
            within=[int((s.min(1) < w).sum()) for w in [1e-5, 0.0001, 0.001, 0.01]],
        )
        print(name, {k: z for k, z in summary.items() if k not in ("missing", "extra")})
        print("extra", extra[:6], "missing", missing[:5])
        out[name] = summary
    out["max_abs_diff_across_pdfs"] = float(np.max(abs(pre - final)))
    print("across", out["max_abs_diff_across_pdfs"])
    Path("results/match.json").write_text(json.dumps(out, indent=2) + "\n")
    with Path("results/plot.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["pre_x", "pre_y", "journal_x", "journal_y"])
        w.writerows(np.hstack((pre, final)))


if __name__ == "__main__":
    main()
