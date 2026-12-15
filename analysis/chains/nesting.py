"""Compare restrictions of a scatter of consecutive pairs using the PDF's own centres."""

import csv, re, json
from collections import Counter
from pathlib import Path
from hashlib import sha256
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy.stats import pearsonr, spearmanr, t

RGB = {
    "0 0.502 0": 3,
    "0 0 1": 4,
    "1 0 1": 5,
    "1 0 0": 6,
    "1 0.647 0": 7,
    "1 0.843 0": 8,
}
# Marks, in-panel major axis positions for 1,2 and 4 taken from the published axis paths.
FIGS = {
    7: (
        "chalmers8-Im9",
        413,
        np.array([[83.2319, 508.3945], [138.6055, 567.3408], [193.979, 626.2866]]),
        "48ec6b330b87f53a5244bea35f2c61369ecbcfafc069454a25ce70e4fb85a10f",
    ),
    8: (
        "chalmers9-Im10",
        331,
        np.array([[341.0811, 269.4258], [432.0127, 355.4688], [522.9453, 441.5122]]),
        "140f1902d521f379a5eba7e6334d8da5d4198b6c65c681725221211f1adb40cd",
    ),
}


def decode(panel):
    name, n, ticks, h = FIGS[panel]
    b = Path("work/" + name + ".bin").read_bytes()
    assert sha256(b).hexdigest() == h
    assert np.max(np.abs(ticks.mean(0) - ticks[1])) < 0.001
    # Each coloured scatter mark is clipped in its own tiny rectangle and painted twice.
    p = b.decode("latin1").split("\n0 g\n")[0]
    pat = r"^([.0-9]+) ([.0-9]+) ([.0-9]+) ([.0-9]+) re\nW n\n([.0-9 ]+) rg\nq 1 0 0 1 ([.0-9]+) ([.0-9]+) cm\n0 0 m\n((?:[-.0-9 ]+ c\n){8})f\nQ\n"
    points = []
    labels = []
    check = []
    for l, b, w, h, rgb, x, y, path in re.findall(pat, p, re.M):
        labels.append(RGB[rgb])
        width = float(path.splitlines()[3].split()[-2])
        points.append((float(x), float(y) + width / 2))
        check.append((float(l) + float(w) / 2, float(b) + float(h) / 2))
    print("n", panel, len(points), Counter(labels))
    assert len(points) == n
    xy = (np.array(points) - ticks[0]) * (np.log(4) / (ticks[2] - ticks[0]))
    alt = (np.array(check) - ticks[0]) * (np.log(4) / (ticks[2] - ticks[0]))
    print("centers", np.max(abs(xy - alt)), np.exp(xy).min(), np.exp(xy).max())
    assert np.max(abs(xy - alt)) < 0.00005
    with Path("results/fig%d.csv" % panel).open("w") as f:
        wr = csv.writer(f, lineterminator="\n")
        wr.writerow(["mark", "colour_key", "inner_ratio", "outer_ratio"])
        for i, (c, (x, y)) in enumerate(zip(labels, np.exp(xy))):
            wr.writerow([i + 1, c, x, y])
    return xy, np.array(labels)


def witnesses(x, b, eps):
    # enumerate every candidate path through the removed values
    starts = [(int(i),) for i in np.where(abs(b[:, 0] - x[0]) <= eps)[0]]
    good = []
    while starts:
        p = starts.pop()
        last = b[p[-1], 1]
        if last < np.log(4):
            if len(p) > 1 and abs(last - x[1]) <= eps:
                good.append(p)
        else:
            starts.extend(
                p + (int(i),)
                for i in np.where(abs(b[:, 0] - last) <= eps)[0]
                if i not in p
            )
    return good


def stats(logxy):
    out = {"n": len(logxy)}
    for name, xy in [("raw", np.exp(logxy)), ("log", logxy)]:
        r, p = pearsonr(*xy.T)
        out[name] = {"r": float(r), "naive_p": float(p)}
    r, p = spearmanr(*logxy.T)
    out["spearman"] = {"r": float(r), "naive_p": float(p)}
    return out


def rounded(r, n, dec=2):
    def p(y):
        return float(2 * t.sf(y * np.sqrt((n - 2) / (1 - y * y)), n - 2))

    return [p(r + 0.5 / 10**dec), p(r - 0.5 / 10**dec)]


def main():
    Path("results").mkdir(exist_ok=True)
    a, ca = decode(7)
    b, cb = decode(8)
    info = dict(
        fig7=stats(a),
        fig8=stats(b),
        p_left=rounded(0.46, 165),
        p_right=rounded(0.30, 331),
    )
    cut = np.all(a < np.log(4), axis=1)
    info["eligible"] = stats(a[cut])
    info["nearest_cut"] = float(abs(np.exp(a) - 4).min())
    dist = cdist(b, a, metric="chebyshev")
    for eps in [0.0001, 0.0003, 0.001]:
        inc = dist <= eps
        # maximize count, not similarity. No use of marker colour in matching.
        pairs = maximum_bipartite_matching(csr_matrix(inc), perm_type="column")
        unmatched = np.where(pairs < 0)[0]
        missing = sorted(
            {int(i + 1) for i in np.where(cut)[0]} - {int(i + 1) for i in pairs}
        )
        unique = inc.sum(1) == 1
        v = dict(
            matches=int(sum(pairs >= 0)),
            unique=int(sum(unique)),
            missing=missing,
            max_nearest=float(dist.min(1)[pairs >= 0].max()),
            remaining=stats(b[pairs >= 0]),
            new=[],
        )
        for i in unmatched:
            ps = witnesses(b[i], a, eps)
            v["new"].append(
                dict(
                    mark=int(i + 1),
                    xy=list(np.exp(b[i])),
                    nearest_log=float(dist[i].min()),
                    colour=int(cb[i]),
                    paths=[
                        dict(
                            marks=[j + 1 for j in p],
                            colours=ca[list(p)].tolist(),
                            trip=list(np.exp(np.r_[a[p[0], 0], a[list(p), 1]])),
                        )
                        for p in ps
                    ],
                )
            )
        info[str(eps)] = v
        print(
            eps,
            v["matches"],
            v["unique"],
            len(missing),
            v["max_nearest"],
            len(unmatched),
            Counter(len(r["paths"]) for r in v["new"]),
        )
    print({k: v for k, v in info.items() if not k.startswith("0.")})
    Path("results/nesting.json").write_text(json.dumps(info, indent=2) + "\n")


if __name__ == "__main__":
    main()
