"""Read Fig 11, including its stated sensitivity cut, separately from Fig 7."""

from pathlib import Path
import re, numpy as np, csv
from detect import properties
from arrange import read
from catalogue import output
from scipy.stats import pearsonr, norm


def readbins(path, pattern, x0, y0, w, h):
    text = Path("work/" + path + ".bin").read_bytes().decode("latin1")
    line = max(re.findall(pattern, text), key=len)
    points = [
        tuple(map(float, s.split()[-3:-1]))
        for s in line.splitlines()
        if s.endswith((" m", " l", " c"))
    ]
    bins = []
    for (x, y), (a, b) in zip(points, points[1:]):
        if abs(y - b) < 0.0001 and a > x:
            z = round((a - x) / w)
            count = round((b - y0) / h)
            assert (
                abs(count - (b - y0) / h) < 0.002
                and abs(z - (a - x) / w) < 0.002
                and z >= 1
            )
            bins.extend([count] * z)
    assert len(bins) == 31
    return bins


def main():
    before = readbins(
        "size-1706.06204-Im11",
        r"0 G\s+0 J [^\n]*\n(47.416 47.359 m[^S]+)S",
        47.416,
        47.359,
        10.8,
        5.7524,
    )
    after = readbins(
        "size-w18final",
        r"348.185 636.502 cm (0 0 m[^S]+)S",
        0,
        0,
        209.578 / 31,
        5.7524 * 209.578 / 334.8,
    )
    prop = properties()
    marks = read("left")
    masks = []
    rat = []
    for row in marks:
        p, r, t = prop[row["star"]]
        i, j = int(row["first"]) + 1, int(row["last"]) + 1
        masks.append(
            [
                True,
                min(t[i], t[j]) > p[j],
                min(t[i - 1], t[i]) > p[i],
                min(t[i - 1], t[i], t[j]) > p[j],
                i + 1 == j,
            ]
        )
        rat.append(float(row["y_table"]) / float(row["x_table"]))
    xs = 0.25 * 2 ** np.linspace(0, 4, 32)
    hist = [
        np.histogram(np.array(rat)[u], bins=xs)[0].tolist() for u in np.asarray(masks).T
    ]
    print(
        "Observed sum; alternative counts, disagreeing bins",
        sum(after),
        [(sum(h), sum(a != b for a, b in zip(h, after))) for h in hist],
    )
    assert before == after == hist[1] and sum(after) == 158
    output(
        "results/earlier_histogram.csv",
        [
            dict(
                low=xs[i],
                high=xs[i + 1],
                preprint=before[i],
                journal=after[i],
                all_marks=hist[0][i],
                outer_swap=hist[1][i],
                inner_swap=hist[2][i],
                three_at_outer=hist[3][i],
                consecutive=hist[4][i],
            )
            for i in range(31)
        ],
    )
    v = read("radius_membership")
    w = np.array([float(t["ratio"]) for t in v])
    u = np.array([float(t["mean"]) for t in v])
    choices = []
    for s in [
        ("all", 0.0, np.inf),
        ("residual", 1.0, np.inf),
        ("middle", 1.0, 4.0),
        ("larger floor", 1.1, np.inf),
    ]:
        for limit in [np.inf, 4]:
            use = (u >= s[1]) & (u <= s[2]) & (w < limit)
            r, p = pearsonr(np.log(w[use]), np.log(u[use]))
            choices.append(
                dict(
                    group=s[0],
                    limit=limit,
                    n=int(use.sum()),
                    r=r,
                    p=p,
                    z=norm.isf(p / 2),
                    under_05=int(p < 0.05),
                    over_three_sigma=int(p < 2 * norm.sf(3)),
                )
            )
    print("Nominal threshold comparison", [(q["n"], round(q["z"], 3)) for q in choices])
    output("results/threshold.csv", choices)
    assert [q["over_three_sigma"] for q in choices[:6]] == [1, 1, 0, 0, 0, 1]
    assert [q["under_05"] for q in choices[:6]] == [1, 1, 1, 1, 1, 1]


if __name__ == "__main__":
    main()
