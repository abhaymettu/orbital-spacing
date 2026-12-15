"""Link names from angular coordinates and original period evidence. No likelihood interpretation."""

from identify import kics, readkic, records, catalogue, describe, blocks
from candidates import DATE, byperiod
import csv, math, json, re
from collections import defaultdict, Counter
from pathlib import Path
from graph import read
from scipy.spatial.distance import cdist
import numpy as np


def retro(mode):
    sets = records()
    retired = list(csv.DictReader(open("results/withdrawn.csv")))
    for r in retired:
        sets[r["hostname"]][r["pl_name"]].append(
            dict(
                r,
                pl_orbperlim="0",
                cb_flag="0",
                sy_snum="1",
                discoverymethod="Radial Velocity",
                tran_flag="0",
                rv_flag="1",
                disc_facility="historical",
            )
        )

    def allowed(r):
        return (
            bool(r["releasedate"])
            and r["releasedate"][:10] <= DATE
            or mode == "pub"
            and r["pl_pubdate"]
            and r["pl_pubdate"] <= "2024-06"
            or mode == "all"
        )

    out = defaultdict(lambda: defaultdict(list))
    for h, names in sets.items():
        for k, rs in names.items():
            for r in rs:
                if allowed(r):
                    out[h][k].append(dict(r, pl_orbperlim="0", limit=r["pl_orbperlim"]))
    return out


def left():
    # Left chart to exact published Table 1 period ratios. Include the three skipped gaps.
    h = defaultdict(list)
    table = Path("../kepler/raw/table1.dat")
    for row in table.read_text().splitlines():
        if row.startswith("K0"):
            h[row[:6]].append(
                (
                    float(row[68:82]),
                    row[7:15].strip(),
                    row[16:25].strip(),
                    row[26:39].strip(),
                )
            )
    preds = []
    for host, rs in sorted(h.items()):
        rs = sorted(rs)
        P = [r[0] for r in rs]
        q = [b / a for a, b in zip(P, P[1:])]
        ok = [i for i, x in enumerate(q) if x < 4]
        for a, b in zip(ok, ok[1:]):
            idx = sorted({a, a + 1, b, b + 1})
            preds.append(
                (
                    q[a],
                    q[b],
                    host,
                    rs[0][1],
                    len(rs),
                    a,
                    b,
                    "|".join(rs[i][2] for i in idx),
                    "|".join(str(P[i]) for i in idx),
                    max(q),
                )
            )
    v = np.loadtxt("../kepler/results/plot.csv", delimiter=",", skiprows=1)[:, 2:]
    err = cdist(np.log(v), np.log(np.array([p[:2] for p in preds])), metric="chebyshev")
    assert (
        len(preds) == len(v) == 165
        and ((err < 0.0001).sum(1) == 1).all()
        and ((err < 0.0001).sum(0) == 1).all()
    )
    leftinfo = []
    for i, j in enumerate(err.argmin(1)):
        a, b, host, kic, n, start, end, kois, ps, largest = preds[j]
        leftinfo.append(
            dict(
                mark=i + 1,
                kic=kic,
                star=host,
                n=n,
                first=start,
                last=end,
                bridge=int(end - start > 1),
                max_ratio=largest,
                planets=kois,
                days=ps,
                x=v[i, 0],
                y=v[i, 1],
                x_table=a,
                y_table=b,
            )
        )
    return leftinfo


def info(r):
    m = re.search("/abs/(.*?)/abstract", r["pl_refname"])
    return m[1] if m else r["pl_refname"]


def output(path, rows):
    with Path(path).open("w") as f:
        wr = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        wr.writeheader()
        wr.writerows(rows)


def main():
    results = {}
    kc = kics()
    b = blocks()
    for mode in ("strict", "pub", "all"):
        src = retro(mode)
        fit = catalogue(src, True, stop=0.018)
        print(mode)
        describe(fit)
        print(
            "over 3e-5",
            [
                (i, (z[0][1], round(z[0][0], 7)) if z else "-")
                for i, z in fit.items()
                if not z or z[0][0] > 3e-5
            ],
        )
        results[mode] = fit
    Path("results/augmented.json").write_text(json.dumps(results, indent=1) + "\n")
    src = retro("pub")
    kc = kics()

    def best(i):
        v = results["pub"][i]
        return v[0] if v and v[0][0] < 0.0001 else None

    ok = sum(bool(best(i)) for i in b)
    print("dated or published matches", ok)
    if ok != 272:
        return
    L = left()
    ls = set(r["kic"] for r in L)
    hosts = []
    solutions = []
    marks = []
    z, _ = read(8)
    for i, rows in b.items():
        e, h, order, j, periods = best(i)
        old = db = src[h]
        stars = readkic(kc, order)
        planets = order[j : j + len(periods)]
        alt = results["pub"][i]
        vals = []
        for slot, pl in enumerate(order):
            p = periods[slot - j] if pl in planets else None
            poss = [
                r
                for r in db[pl]
                if r["pl_orbper"]
                and (
                    float(r["pl_orbper"]) == p
                    if p
                    else (
                        float(r["pl_orbper"]) * 25 <= periods[0]
                        if slot < j
                        else float(r["pl_orbper"]) >= 25 * periods[-1]
                    )
                )
            ]
            assert poss
            r = min(
                poss,
                key=lambda r: (
                    r["limit"] != "0",
                    r["releasedate"] > DATE,
                    r["releasedate"],
                    info(r),
                ),
            )
            vals.append(
                dict(
                    component=i,
                    host=h,
                    slot=slot,
                    planet=pl,
                    days=float(r["pl_orbper"]),
                    in_wide=int(bool(p)),
                    KIC=stars,
                    ref=info(r),
                    released=r["releasedate"],
                    published=r["pl_pubdate"],
                    limit=r["limit"],
                    method=r["discoverymethod"],
                    facility=r["disc_facility"],
                    transit=int(r["tran_flag"] == "1"),
                    rv=int(r["rv_flag"] == "1"),
                    status=r.get("status", "retained"),
                    claim="one compatible reference",
                )
            )
        solutions.extend(vals)
        num = sum(bool(r["fig8"]) for r in rows)
        hosts.append(
            dict(
                component=i,
                host=h,
                kic=stars,
                matched_CKS=int(stars in ls),
                fig7=len(rows),
                fig8=num,
                multiplicity=len(order),
                max_log=e,
                second_log=alt[1][0] if len(alt) > 1 else ">.018",
                alt_host=alt[1][1] if len(alt) > 1 else "",
                strict_date=int(
                    bool(results["strict"][i]) and results["strict"][i][0][0] < 0.0001
                ),
                flags="|".join(
                    k
                    for k, cond in [
                        (
                            "source withdrawn",
                            any(r["status"] == "withdrawn" for r in vals),
                        ),
                        ("limit", any(r["limit"] not in ("0", "") for r in vals)),
                        ("after cutoff", any(r["released"] > DATE for r in vals)),
                        ("subset", len(db) > len(order)),
                        (
                            "multiple stars",
                            any(
                                any(r["sy_snum"] != "1" for r in rec)
                                for rec in old.values()
                            ),
                        ),
                    ]
                    if cond
                ),
            )
        )
        for k, r in enumerate(rows):
            if not r["fig8"]:
                continue
            f = int(r["fig8"])
            slice3 = vals[j + k : j + k + 3]
            p, s, t = [p["days"] for p in slice3]
            x, y = np.exp(z[f - 1])
            q = s / p
            w = t / s
            marks.append(
                dict(
                    mark=f,
                    component=i,
                    host=h,
                    kic=stars,
                    overlap=int(stars in ls),
                    n=len(order),
                    slot=j + k,
                    planets="|".join(r["planet"] for r in slice3),
                    days="|".join(str(r["days"]) for r in slice3),
                    transit=int(all(r["transit"] for r in slice3)),
                    kepler=int(all(r["facility"] == "Kepler" for r in slice3)),
                    transit_discovery=int(
                        all(r["method"] == "Transit" for r in slice3)
                    ),
                    withdrawn=int(any(r["status"] == "withdrawn" for r in slice3)),
                    x=x,
                    y=y,
                    x_table=q,
                    y_table=w,
                    error=max(abs(math.log(x / q)), abs(math.log(y / w))),
                )
            )
    assert len({r["host"] for r in hosts}) == 272
    assert len(marks) == 331 and len({r["host"] for r in marks}) == 217
    print("max mark error", max(r["error"] for r in marks))
    print(
        "shared KIC",
        len({r["kic"] for r in marks if r["overlap"]}),
        "right marks",
        sum(r["overlap"] for r in marks),
    )
    print("flags", [(r["host"], r["flags"]) for r in hosts if r["flags"]])
    print(
        "contaminating names",
        [
            (r["host"], r["KIC"])
            for r in solutions
            if "Kepler" in r["planet"] and not r["KIC"]
        ],
    )
    print(
        "counts",
        len({p for m in marks for p in m["planets"].split("|")}),
        len({(m["host"], i) for m in marks for i in [m["slot"], m["slot"] + 1]}),
    )
    output("results/left.csv", L)
    output("results/right.csv", marks)
    output("results/hosts.csv", hosts)
    output("results/planets.csv", solutions)


if __name__ == "__main__":
    main()
