"""Use exact Matplotlib displacements from the authors' submitted vector originals."""

import numpy as np, re, csv, json
from pathlib import Path
from graph import read, links
from scipy.stats import pearsonr, spearmanr


def coords(fig):
    suffix = 4 if fig == 8 else 25
    text = Path("work/Pratio_pratio%d.bin" % suffix).read_text()
    # Inspect the clip, then read every instance of the scatter symbol. The shape of
    # these PDF streams is pinned. New transforms need to be explicitly inspected.
    box = re.search(r"([.\d]+) ([.\d]+) ([.\d]+) ([.\d]+) re W n", text)
    start = np.array(list(map(float, box.groups())))
    sel = text[box.start() :].split("\nQ", 1)[0]
    xy = np.array(re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm\s+/P0 Do", sel), float)
    # Matrix translations accumulate within this clip, colours may change.
    assert len(xy) == sel.count(" cm") == sel.count("/P0 Do") == {7: 413, 8: 331}[fig]
    return (
        (np.cumsum(xy, axis=0) - start[:2])
        / start[2:]
        * np.log(4.2 if fig == 8 else 25)
    )


def main():
    out = {}
    for k in [7, 8]:
        a, c = read(k)
        q = coords(k)
        # Verify graphical scaling vs archived labels and independently read journal version.
        print(
            k,
            "range",
            np.exp(q).min(),
            np.exp(q).max(),
            "max journal residual",
            np.abs(q - a).max(),
        )
        assert np.abs(q - a).max() < 0.00003
        g, d = links(q, c, 1e-9, True)
        i, j = np.where(g)
        assert len(i) == (141 if k == 7 else 113)
        print(
            "links at 1e-9",
            len(i),
            np.max(d[i, j]),
            "nonsequential",
            sum(j != i + 1),
            "next residual",
            np.min(d[d > 1e-9]),
        )
        assert np.all(j == i + 1)
        assert np.all(g == (links(a, c, 3e-5, True)[0] & (c[:, None] > 3)))
        item = dict(
            n=len(q),
            raw=list(pearsonr(*np.exp(q.T))),
            log=list(pearsonr(*q.T)),
            rho=list(spearmanr(*q.T)),
            max_log=float(abs(a - q).max()),
            n_links=len(i),
            min_rejected=float(np.min(d[d > 1e-9])),
            worst_link=float(d[i, j].max()),
        )
        with open(f"results/direct{k}.csv", "w") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(["mark", "x", "y"])
            for j, (x, y) in enumerate(q):
                w.writerow([j + 1, np.exp(x), np.exp(y)])
        if k == 8:
            src = coords(7)
            full = src[src.max(1) < np.log(4)]
            item["nested_error"] = float(np.max(np.abs(q - full)))
            assert item["nested_error"] < 1e-9
        out[k] = item
        print(item)
    Path("results/direct.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
