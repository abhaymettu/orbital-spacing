"""Use the 2018 machine-readable table and independently inferred identities."""

import csv
import itertools
from collections import defaultdict
from math import exp, log

from sources import ROOT, require
from spacing import cor


def earlier(text):
    systems = defaultdict(list)
    for line in text.splitlines():
        if line.startswith("K0"):
            systems[line[:6]].append(
                (float(line[68:82]), line[16:25].strip(), line[7:15].strip())
            )
    require(
        len(systems) == 355 and sum(map(len, systems.values())) == 909,
        "Unexpected CKS Table 1",
    )
    return plotted(systems)


def plotted(systems):
    comparisons = []
    for star, items in systems.items():
        items.sort()
        # Filter gaps first to recover the *plotted* series. Mark where this
        # puts disjoint pairs next to one another across a deleted gap.
        ratios = [b[0] / a[0] for a, b in itertools.pairwise(items)]
        kept = [i for i, value in enumerate(ratios) if value < 4]
        for index, (i, j) in enumerate(itertools.pairwise(kept)):
            which = sorted({i, i + 1, j, j + 1})
            comparisons.append(
                {
                    "index": index,
                    "star": star,
                    "kic": items[0][2],
                    "planets": "|".join(items[k][1] for k in which),
                    "bridge": int(j > i + 1),
                    "x_table": ratios[i],
                    "y_table": ratios[j],
                }
            )
    comparisons.sort(key=lambda row: (row["index"], row["star"]))
    for i, row in enumerate(comparisons, 1):
        row["mark"] = i
    return comparisons


def compare(table, points, runs):
    left = earlier(table)
    valid = [row for row in left if not row["bridge"]]
    lookup = {(row["kic"], row["planets"]): row["mark"] for row in valid}
    with (ROOT / "evidence" / "host-map.csv").open() as f:
        right = list(csv.DictReader(f))
    require(
        [int(r["mark"]) for r in right] == list(range(1, len(points) + 1)),
        "Non-unique or missing right-hand assignment",
    )
    for run in runs:
        for a, b in itertools.pairwise(run):
            require(
                right[a]["host"] == right[b]["host"]
                and right[a]["planets"].split("|")[1:]
                == right[b]["planets"].split("|")[:2],
                "Identifier assignment disagrees with a vector link",
            )
    joins = []
    for row in right:
        kic, names = row["kic"], row["koi"]
        if names:
            joins.append(
                {
                    "right": int(row["mark"]),
                    "left": lookup.get((kic, names)),
                    "kic": kic,
                }
            )
    common = [j for j in joins if j["left"]]
    require(len({j["left"] for j in common}) == len(common), "Duplicate triple")
    shared = {r["kic"] for r in left} & {r["kic"] for r in right}
    require(shared == {j["kic"] for j in joins}, "Incomplete join")
    old = [(log(r["x_table"]), log(r["y_table"])) for r in left]
    triples = [row["planets"].split("|") for row in right]
    checks = {
        "left": len(left),
        "left_hosts": len({r["kic"] for r in left}),
        "left_literal": len(valid),
        "left_literal_hosts": len({r["kic"] for r in valid}),
        "disjoint": [r["star"] for r in left if r["bridge"]],
        "left_r": cor(old),
        "left_literal_r": cor([old[r["mark"] - 1] for r in valid]),
        "right_hosts": len({r["host"] for r in right}),
        "right_pairs": len({pair for t in triples for pair in itertools.pairwise(t)}),
        "right_planets": len({name for t in triples for name in t}),
        "shared_hosts": len(shared),
        "shared_triples": len(common),
        "shared_triple_hosts": len({j["kic"] for j in common}),
        "matched_r": [
            cor([old[j["left"] - 1] for j in common]),
            cor([points[j["right"] - 1] for j in common]),
        ],
    }
    xy = [{"mark": i, "x": exp(a), "y": exp(b)} for i, (a, b) in enumerate(points, 1)]
    return checks, {"left": left, "right": right, "join": joins, "direct8": xy}
