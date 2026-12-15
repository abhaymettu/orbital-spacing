"""Compare the same physical triples by KOI identifiers with a period-only check."""

from pathlib import Path
import csv, json, numpy as np
from collections import defaultdict, Counter
from scipy.stats import pearsonr, spearmanr
from inference import unpack, groups, compare, summarize
from catalogue import output


def main():
    L = unpack("left")
    R = unpack("right")
    for a in L:
        a["x"] = float(a["x_table"])
        a["y"] = float(a["y_table"])
    for a, q in zip(R, csv.DictReader(open("results/direct8.csv")), strict=True):
        assert a["mark"] == q["mark"]
        a.update(x=float(q["x"]), y=float(q["y"]))
    lk, rk = map(lambda t: set(groups(t)), [L, R])
    common = lk & rk
    names = defaultdict(set)
    for q in csv.DictReader(open("raw/keplernames.csv")):
        if q["koi_name"]:
            names[q["kepid"], q["pl_name"]].add(q["koi_name"])
    L3 = [a for a in L if a["bridge"] == "0"]
    keys = {(a["key"], a["planets"]): a for a in L3}
    assert len(keys) == len(L3)
    paired = []
    other = []
    shared = []
    loose = []
    for b in R:
        if b["key"] not in common:
            continue
        ids = [sorted(names[b["kic"], p]) for p in b["planets"].split("|")]
        t = "|".join(row[0] if len(row) == 1 else "?" for row in ids)
        a = keys.get((b["key"], t))
        ps = np.array(b["days"].split("|"), float)
        poss = []
        for c in L3:
            if b["key"] == c["key"]:
                bp = np.array(c["days"].split("|"), float)
                poss.append((float(np.max(abs(np.log(bp / ps)))), c["mark"]))
        best = min(poss, default=(None, None))
        close = [j for err, j in poss if err <= 0.001]
        loose.append((a["mark"] if a else None, close[0] if len(close) == 1 else None))
        shared.append(
            dict(
                host=b["host"],
                kic=b["kic"],
                right=b["mark"],
                koi=t,
                left=a["mark"] if a else None,
                crosscheck=best[1],
                max_log_period_error=best[0],
                matches_at_0p1pct=len(close),
                unmapped=int("?" in t),
            )
        )
        if a:
            paired.append((a, b))
        else:
            other.append(b)
    output("results/join.csv", shared)
    print(
        "overlap by identifier vs period",
        len(paired),
        "vs",
        sum(bool(j) for i, j in loose),
        "inconsistency",
        [(i, j) for i, j in loose if i != j],
    )
    print(
        "missing KOIs",
        [
            (r["host"], r["koi"], r["max_log_period_error"])
            for r in shared
            if r["unmapped"]
        ],
    )
    # Keep the failed tight period check visible. For any failure check that both
    # determinations actually occur under the same named planets in the archive.
    periods = defaultdict(set)
    for f in csv.DictReader(open("raw/orbits.csv")):
        if f["pl_orbper"]:
            periods[f["pl_name"]].add(float(f["pl_orbper"]))
    for a, b in paired:
        if (
            max(
                abs(
                    np.log(
                        np.array(a["days"].split("|"), float)
                        / np.array(b["days"].split("|"), float)
                    )
                )
            )
            > 0.001
        ):
            for pl, x, y in zip(
                b["planets"].split("|"), a["days"].split("|"), b["days"].split("|")
            ):
                print(
                    "tight-cut exception",
                    pl,
                    x,
                    y,
                    sorted(
                        [
                            min(abs(np.log(t / float(p))) for t in periods[pl])
                            for p in (x, y)
                        ]
                    ),
                )
                assert all(
                    min(abs(np.log(t / float(p))) for t in periods[pl]) < 1e-7
                    for p in (x, y)
                )
    assert all(i == j or j is None for i, j in loose)
    sameL, sameR = map(list, zip(*paired))
    assert len(set(r["mark"] for r in sameL)) == len(sameL)
    stats = compare(sameL, sameR, "matched_triples", boot=True)
    r = lambda a: float(pearsonr(*np.log([[q["x"], q["y"]] for q in a]).T).statistic)

    def raw(a):
        p = sorted({q["key"] for q in a})
        return dict(
            marks=len(a),
            hosts=len(p),
            log_pearson=r(a),
            spearman=float(
                spearmanr(*np.array([[q["x"], q["y"]] for q in a]).T).statistic
            ),
        )

    idsL = {q["mark"] for q in sameL}
    idsR = {q["mark"] for q in sameR}
    changes = {}
    for k, rs in [
        ("as_plotted_L", L),
        ("literal_L", L3),
        ("literal_L_shared", [q for q in L3 if q["key"] in common]),
        ("same_triples_L", sameL),
        ("same_triples_R", sameR),
        ("R_shared", [q for q in R if q["key"] in common]),
        ("as_plotted_R", R),
    ]:
        changes[k] = raw(rs)
    others = {
        "L_old_hosts_new_triples": raw(
            [q for q in L3 if q["key"] in common and q["mark"] not in idsL]
        ),
        "R_old_hosts_new_triples": raw(other),
        "R_new_triples": raw([q for q in R if q["mark"] not in idsR]),
        "R_new_stars": raw([q for q in R if q["key"] not in common]),
    }
    for k, x in (changes | others).items():
        print(
            k,
            x["marks"],
            x["hosts"],
            round(x["log_pearson"], 7),
            round(x["spearman"], 6),
        )
    ctrl = []
    for tol in [0.0001, 0.001, 0.01]:
        v = [
            q
            for q in shared
            if q["max_log_period_error"] is not None
            and q["max_log_period_error"] <= tol
        ]
        ctrl.append([tol, len(v), sum(bool(q["left"]) for q in v)])
    print("coverage by period", ctrl)
    Path("results/shared.json").write_text(
        json.dumps(
            dict(
                matched=stats,
                paths=changes,
                additional=others,
                by_period=ctrl,
                n_kois_with_gaps=sum(q["unmapped"] for q in shared),
            ),
            indent=2,
        )
        + "\n"
    )


if __name__ == "__main__":
    main()
