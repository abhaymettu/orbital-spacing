from pathlib import Path
import numpy as np, re
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment
from detect import properties
from inference import summarize
from catalogue import output


def main():
    pre = Path("work/size-1706.06204-Im12.bin").read_text()
    c = []
    for x, y, arcs in re.findall(
        r"^([.0-9]+) ([.0-9]+) m\n((?:[-.0-9 ]+ c\n){8})b\s*$", pre, re.M
    ):
        top = float(arcs.splitlines()[3].split()[-2])
        assert abs(top - float(y) - 3.162) < 0.004
        c.append((float(x), (float(y) + top) / 2))
    assert np.allclose(c[-1], [296.049, 68.214])
    u = (np.array(c[:-1]) - [66.393, 49.033]) / [334.8, 326.16]
    journal = Path("work/size-w18final.bin").read_bytes().decode("latin1")
    circles = []
    for x, y, arcs, fill in re.findall(
        r"^q 1 0 0 1 ([.0-9]+) ([.0-9]+) cm 0 0 m\n((?:[-.0-9 ]+ c\n){8})([fs])\nQ",
        journal,
        re.M,
    ):
        top = float(arcs.splitlines()[3].split()[-2])
        if (
            fill == "f"
            and abs(top - 1.864) < 0.005
            and float(x) > 345
            and 278 < float(y) < 484
        ):
            circles.append((float(x), float(y) + top / 2))
    print("journal", len(circles), "preprint", len(u))
    f = (
        (np.array(circles[:-1]) - [358.455, 287.512]) / [197.342, 192.249]
        if circles
        else np.empty((0, 2))
    )
    assert u.shape == f.shape == (537, 2)
    i0, j0 = linear_sum_assignment(cdist(u, f))
    print(
        "one-to-one max",
        abs(u[i0] - f[j0]).max(),
        "nearest distances",
        np.quantile(cdist(u, f).min(1), [0, 0.5, 0.9, 0.99, 1]),
        "bad",
        np.where(cdist(u, f).min(1) > 0.0001)[0][:10],
    )
    assert np.max(abs(u[i0] - f[j0])) < 2.0e-5
    f = f[j0]

    def logxy(z):
        return z * np.log([16, 64]) + [0, np.log(0.25)]

    z = logxy(u)
    print("shown", np.corrcoef(z.T)[0, 1], np.corrcoef(np.exp(z).T)[0, 1])
    d = properties()
    rows = []
    for h, (ps, r, t) in d.items():
        for j in range(len(ps) - 1):
            rows.append(
                dict(
                    key=h,
                    slot=j + 1,
                    x=ps[j + 1] / ps[j],
                    y=(r[j] + r[j + 1]) / 2,
                    swap=int(min(t[j], t[j + 1]) > ps[j + 1]),
                )
            )
    table = np.log([[r["x"], r["y"]] for r in rows])
    dist = cdist(z, table, "chebyshev")
    i, j = linear_sum_assignment(dist)
    print(
        "largest match",
        max(dist[i, j]),
        "unmatched",
        sum(dist[i, j] > 0.0001),
        "closest alternative",
        np.partition(dist, 1, axis=1)[:, 1].min(),
    )
    for k, r in enumerate(rows):
        r["mark"] = 0
        r["residual"] = None
        r["final_residual"] = None
    for a, b in zip(i, j):
        rows[b].update(
            mark=int(a + 1),
            residual=dist[a, b],
            final_residual=np.max(abs(logxy(f[a]) - table[b]))
            if len(f) == len(u)
            else None,
        )
    print(
        "final max residual",
        max(
            [r["final_residual"] for r in rows if r["final_residual"] is not None],
            default=None,
        ),
    )
    print("omitted beyond axes", len(rows) - len(i))
    assert all((r["mark"] > 0) == (r["x"] < 16 and 0.25 < r["y"] < 16) for r in rows)
    assert all(
        max(r["residual"], r["final_residual"]) < 4e-5 for r in rows if r["mark"]
    )
    assert sum(1 - r["swap"] for r in rows if r["mark"]) == 42
    for name, t in [
        ("all pairs", rows),
        ("swap", [r for r in rows if r["swap"]]),
        ("plot", [r for r in rows if r["mark"]]),
        ("range", [r for r in rows if r["x"] < 16 and 0.25 < r["y"] < 16]),
    ]:
        m = summarize(t)
        print(
            name,
            len(t),
            "outside swap",
            sum(1 - r["swap"] for r in t),
            m["r"],
            m["nominal_p"],
        )
    output("results/cks_size_plot.csv", rows)


if __name__ == "__main__":
    main()
