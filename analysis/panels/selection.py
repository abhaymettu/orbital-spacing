"""Selection by current identifiers, detection flags and observed radius coverage.

Different denominators are intentional. Current discovery methods, detectable
transits and actual inclusion in a published radius sample are distinct.
"""

from pathlib import Path
from collections import defaultdict, Counter
import numpy as np, csv, json
from arrange import cks, read, samples, SEED
from inference import summarize, compare, holm
from catalogue import output
from residual import star_kic
from downstream import series


def broad():
    previous = {v[0][6] for v in cks().values()}
    stars = {v["kic"] for v in read("left")}
    db = defaultdict(list)
    R = set(series("radius"))
    for r in read("planets"):
        if r["in_wide"] == "1":
            db[r["component"]].append(r)
    rows = []
    for k, entry in zip(read("linkage"), read("direct7"), strict=True):
        assert k["fig7"] == entry["mark"]
        i = int(k["within_run"])
        p = db[k["component"]]
        s = p[i - 1 : i + 2]
        assert len(s) == 3
        h = s[0]["host"]
        kic = s[0]["KIC"]
        orbital = [float(v["days"]) for v in s]
        x, y = float(entry["x"]), float(entry["y"])
        assert max(abs(np.diff(np.log(orbital)) - np.log([x, y]))) < 3.1e-5
        ms = {r["method"] for r in s}
        method = (
            "rv"
            if ms == {"Radial Velocity"}
            else "imaging"
            if "Imaging" in ms
            else "mixed"
            if "Radial Velocity" in ms
            else "other"
        )
        rows.append(
            dict(
                key=h,
                point=k["fig7"],
                right=k["fig8"],
                kic=kic,
                slot=i,
                overlap=int(kic in stars),
                cks=int(kic in previous),
                planet_ids="|".join(u["planet"] for u in s),
                x=x,
                y=y,
                mix=method,
                source="|".join(u["method"] for u in s),
                transits=int(all(r["transit"] == "1" for r in s)),
                discovery_transit=int(ms == {"Transit"}),
                with_radius=int((h, i) in R and (h, i + 1) in R),
                withdrawn=int(any(r["status"] == "withdrawn" for r in s)),
            )
        )
    assert sum(r["with_radius"] for r in rows) == 329
    return rows


def byclass(z, label):
    t = np.log([(r["x"], r["y"]) for r in z])
    x, y = t.T
    n = len(x)
    b = 0.0
    D = n * x.std() * y.std()
    R = (x - x.mean()) @ (y - y.mean()) / D
    means = {}
    for j in sorted({r[label] for r in z}):
        mask = [r[label] == j for r in z]
        a = x[mask]
        c = y[mask]
        b += len(a) * (a.mean() - x.mean()) * (c.mean() - y.mean()) / D
        means[str(j)] = [len(a), np.mean(a), np.mean(c)]
    return dict(r=R, between=b, remaining=R - b, means=means)


def main():
    a = broad()
    output("results/exposure.csv", a)
    # Original-period identifiers, restricted to unambiguous mappings.
    ids = star_kic()
    for q in csv.DictReader(open("raw/keplernames.csv")):
        if q["kepid"]:
            ids.setdefault(q["pl_name"].rsplit(" ", 1)[0], q["kepid"])
    for q in read("parent"):
        if q["host"] in ids:
            ids.setdefault(q["planet"].rsplit(" ", 1)[0], ids[q["host"]])
    mult = defaultdict(set)
    for r in csv.DictReader(open("raw/orbits.csv")):
        if r["hostname"] in ids:
            mult[ids[r["hostname"]]].add(int(r["sy_snum"]))
    z = []
    res = {}
    comp = {}
    diff = {}
    for r in read("left"):
        if r["bridge"] == "1":
            continue
        info = mult.get(r["kic"])
        z.append(
            dict(
                key=r["kic"],
                x=r["x_table"],
                y=r["y_table"],
                star=r["star"],
                nstar=min(info) if info else -1,
            )
        )
    print("earlier triple current star-count label", Counter(t["nstar"] for t in z))
    output("results/cks_star_labels.csv", z)

    def add(k, v):
        if len({r["key"] for r in v}) < 4:
            return
        s = summarize(v)
        res[k] = dict(
            stars=s["hosts"],
            n=s["marks"],
            r=s["r"],
            se=s["se"],
            lo=s["waldCI"][0],
            hi=s["waldCI"][1],
            p=s["waldP"],
        )

    for selection in ["original", "multiple", "remove_multiple", "known_single"]:
        add(
            "W_" + selection,
            [
                r
                for r in z
                if dict(
                    original=True,
                    multiple=r["nstar"] > 1,
                    remove_multiple=r["nstar"] <= 1,
                    known_single=r["nstar"] == 1,
                )[selection]
            ],
        )
    for t in [4, 25]:
        u = [r for r in a if max(r["x"], r["y"]) < t]
        fresh = [r for r in u if not r["cks"]]
        for k, v in [
            ("all", u),
            ("nonCKS", fresh),
            ("CKS", [r for r in u if r["cks"]]),
        ]:
            for label in ["mix", "transits", "discovery_transit", "with_radius"]:
                comp[str(t) + "_" + k + "_" + label] = byclass(v, label)
            add(str(t) + "_" + k, v)
            for flag in ["with_radius", "transits", "discovery_transit"]:
                add(str(t) + "_" + k + "_" + flag, [r for r in v if r[flag]])
            for method in ["other", "rv", "mixed"]:
                add(
                    str(t) + "_" + k + "_" + method,
                    [r for r in v if r["mix"] == method],
                )
        touched = {r["key"] for r in u if r["withdrawn"]}
        add(str(t) + "_omit_retired_hosts", [r for r in u if r["key"] not in touched])
        add(str(t) + "_omit_retired_triples", [r for r in u if not r["withdrawn"]])
        for label in ["transits", "discovery_transit", "with_radius"]:
            k = str(t) + "_" + label
            diff[k] = compare(
                [r for r in u if r["cks"] and r[label]],
                [r for r in fresh if r[label]],
                k,
            )
    holm(diff, "robust_p")
    holm(res, "p")
    output("results/selection.csv", [dict(selection=k, **r) for k, r in res.items()])
    Path("results/survey.json").write_text(
        json.dumps(dict(decomposition=comp, contrast=diff), indent=2) + "\n"
    )
    for k, v in comp.items():
        if "all" in k or "nonCKS" in k:
            print(
                k,
                "r %.4f between %.4f remaining %.4f"
                % (v["r"], v["between"], v["remaining"]),
            )


if __name__ == "__main__":
    main()
