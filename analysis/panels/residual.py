"""Within and between components on published pairs. Also compare independent
selection rules and retain all current transfer stars and attrition flags.
"""

from collections import defaultdict, Counter
from itertools import groupby
from pathlib import Path
import csv, math, json
import numpy as np
from scipy.stats import norm, pearsonr
from arrange import read, cks, B, SEED
from identify import kics
from detect import properties
from downstream import series
from catalogue import output
from inference import holm


def star_kic():
    kc = kics()
    ids = defaultdict(set)
    # Name prefixes are not reliable (e.g. KOI-7892 has Kepler and KIC planets).
    for r in read("parent"):
        ids[r["host"]] |= kc[r["planet"]]
    for r in csv.DictReader(open("raw/reference_radii.csv")):
        ids[r["hostname"]] |= kc[r["pl_name"]]
    assert not any(len(k) > 1 for k in ids.values())
    return {h: next(iter(z)) for h, z in ids.items() if z}


def cks_pairs():
    props = properties()
    catalog = cks()
    pairs = []
    for h, (p, r, t) in props.items():
        for j in range(len(p) - 1):
            if min(t[j], t[j + 1]) > p[j + 1]:
                pairs.append(
                    dict(
                        key=h,
                        kic=catalog[h][0][6],
                        slot=j,
                        x=p[j + 1] / p[j],
                        y=(r[j] + r[j + 1]) / 2,
                        planets=len(p),
                    )
                )
    assert len(pairs) == 504
    return pairs


def ps(reference):
    """Build maximal adjacent runs from confirmed systems. Never cross a gap.
    Require explicit radius measurements of transiting planets, no limits or
    inferred mass-radius fills. Require one stellar component for the host.
    """
    db = defaultdict(lambda: defaultdict(list))
    for a in csv.DictReader(open("raw/reference_radii.csv")):
        db[a["hostname"]][a["pl_name"]].append(a)
    pairs = []
    log = []
    refs = []

    def positive(v):
        return v != "" and math.isfinite(float(v)) and float(v) > 0

    for h, slots in sorted(db.items()):

        def reject(reason):
            log.append(
                dict(selection=reference, host=h, planets=len(slots), reason=reason)
            )

        if len(slots) < 3:
            reject("under three")
            continue
        if any(
            r["sy_snum"] != "1" or r["cb_flag"] != "0"
            for sets in slots.values()
            for r in sets
        ):
            reject("stellar condition")
            continue
        rows = []
        for name, rs in slots.items():
            if reference == "default":
                rs = [r for r in rs if r["default_flag"] == "1"]
            rs = sorted(
                rs,
                key=lambda r: (r["releasedate"], r["pl_pubdate"], r["pl_refname"]),
                reverse=True,
            )
            valid = [
                q for q in rs if q["pl_orbperlim"] == "0" and positive(q["pl_orbper"])
            ]
            if not valid:
                break
            # With all references, prefer a single measurement set that gives both quantities.
            both = [
                q
                for q in valid
                if q["tran_flag"] == "1"
                and q["pl_radelim"] == "0"
                and positive(q["pl_rade"])
            ]
            a = (both or valid)[0]
            rows.append(
                (
                    float(a["pl_orbper"]),
                    float(a["pl_rade"]) if both else None,
                    name,
                    a["releasedate"],
                )
            )
        if len(rows) != len(slots):
            reject("period incomplete or limit")
            continue
        rows.sort()
        if len({t[0] for t in rows}) < len(rows):
            reject("tied")
            continue
        before = len(pairs)
        for good, b in groupby(enumerate(rows), key=lambda r: r[1][1] is not None):
            run = list(b)
            if not good or len(run) < 3:
                continue
            for (j, (p, r, n, dt)), (_, (v, u, m, et)) in zip(run, run[1:]):
                pairs.append(
                    dict(key=h, slot=j, x=v / p, y=(u + r) / 2, planets=len(rows))
                )
                refs.append(
                    dict(
                        selection=reference,
                        host=h,
                        slot=j,
                        inner=n,
                        outer=m,
                        inner_ref=dt,
                        outer_ref=et,
                        ratio=v / p,
                        mean=(u + r) / 2,
                    )
                )
        reject(
            "kept" if len(pairs) > before else "no three consecutive measured transits"
        )
    return pairs, log, refs


def records():
    R, M = [list(series(d).values()) for d in ["radius", "mass"]]
    D, L, E = ps("default")
    A, K, F = ps("all")
    W = cks_pairs()
    ids = star_kic()
    parent = {a["host"] for a in read("parent")}
    rk = {r["key"] for r in R}
    assert rk <= parent
    known = {ids[h] for h in parent if h in ids}
    wids = {v[0][6] for v in cks().values()}
    for r in read("hosts"):
        if r["kic"]:
            assert ids[r["host"]] == r["kic"]
    print(
        "ID coverage", len(known), "of", len(parent), "overlap CKS", len(known & wids)
    )

    def classify(h):
        if h in parent or ids.get(h) in known:
            return "parent"
        if ids.get(h) in wids:
            return "otherCKS"
        return "outside"

    for r in E + F:
        r["cohort"] = classify(r["host"])
    output("results/ps_choice.csv", E + F)
    output("results/ps_attrition.csv", L + K)
    output("results/cks_sizes.csv", W)
    subsets = dict(
        radius=R,
        mass=M,
        cks=W,
        cks_parent=[r for r in W if r["kic"] in known],
        cks_other=[r for r in W if r["kic"] not in known],
        cks_other_multis=[r for r in W if r["kic"] not in known and r["planets"] >= 3],
    )
    for name, g in [("default", D), ("allrefs", A)]:
        subsets[name] = g
        for k in ["parent", "otherCKS", "outside"]:
            subsets[name + "_" + k] = [r for r in g if classify(r["key"]) == k]
    return subsets


def prepare(rows):
    d = defaultdict(list)
    for r in rows:
        d[r["key"]].append((r["x"], r["y"]))
    st = []
    for h, v in sorted(d.items()):
        x, y = np.log(v).T
        st.append(
            (
                len(x),
                sum(x),
                sum(y),
                x @ x,
                y @ y,
                x @ y,
                ((x - x.mean()) ** 2).sum(),
                ((y - y.mean()) ** 2).sum(),
                (x - x.mean()) @ (y - y.mean()),
            )
        )
    return sorted(d), np.array(st)


def measures(z):
    n, x, y, xx, yy, xy, wx, wy, wu = np.moveaxis(z, -1, 0)
    tx = xx - x * x / n
    ty = yy - y * y / n
    tu = xy - x * y / n

    def scale(a, b, c):
        ok = (a > 1e-12) & (b > 1e-12)
        return np.divide(
            c,
            np.sqrt(np.maximum(a * b, 1.0e-300)),
            out=np.full_like(c, np.nan),
            where=ok,
        )

    return np.stack(
        [
            scale(tx, ty, tu),
            scale(tx, ty, tu - wu),
            scale(tx, ty, wu),
            scale(tx - wx, ty - wy, tu - wu),
            scale(wx, wy, wu),
        ],
        axis=-1,
    )


def starstat(rows, label, seed):
    hs, A = prepare(rows)
    n = len(hs)
    ni = int(sum(A[:, 0] > 1))
    rec = dict(
        variant=label, pairs=len(rows), stars=n, repeated=ni, within_df=len(rows) - n
    )
    rng = np.random.default_rng(seed)
    g = []
    obs = measures(A.sum(0))
    eq = measures((A / A[:, 0:1]).sum(0))
    loo = measures(A.sum(0) - A)
    assert abs(obs[0] - obs[1] - obs[2]) < 2.0e-12
    assert (
        abs(obs[0] - pearsonr(*np.log([(r["x"], r["y"]) for r in rows]).T).statistic)
        < 1.0e-12
    )
    for start in range(0, B, 1500):
        w = rng.multinomial(n, np.full(n, 1.0 / n), size=min(B - start, 1500))
        g.append(measures(w @ A))
    g = np.concatenate(g)
    for j, k in enumerate(
        ["r", "between_component", "within_component", "between", "within"]
    ):
        est = obs[j]
        h = loo[:, j]
        u = g[:, j]
        u = u[np.isfinite(u)]
        rec[k] = est
        if np.isfinite(est):
            lo, hi = np.quantile(u, [0.025, 0.975])
            se = (
                float(np.std(h) * np.sqrt(len(h) - 1))
                if np.isfinite(h).all()
                else math.nan
            )
            rec.update(
                {
                    k + "_lo": lo,
                    k + "_hi": hi,
                    k + "_nboot": len(u),
                    k + "_equal": eq[j],
                    k + "_min": np.nanmin(h),
                    k + "_max": np.nanmax(h),
                    k + "_jack": se,
                    k + "_p": 2 * norm.sf(abs(est / se)) if se > 1e-14 else 1.0,
                }
            )
        else:
            rec.update(
                {
                    k + "_" + s: math.nan
                    for s in ("lo", "hi", "nboot", "equal", "min", "max", "jack", "p")
                }
            )
    return rec


def main():
    sets = records()
    ans = []
    index = []
    for name, z in sets.items():
        for kind in ["full", "residual", "residual4"]:
            if name == "mass" and kind != "full":
                continue
            v = [
                r
                for r in z
                if (kind == "full" or r["y"] >= 1)
                and (kind != "residual4" or r["x"] < 4)
            ]
            tag = name + "_" + kind
            index.append(
                dict(variant=tag, stars=len(set(r["key"] for r in v)), pairs=len(v))
            )
            if len(set(r["key"] for r in v)) < 3:
                continue
            a = starstat(v, tag, SEED + len(ans))
            ans.append(a)
            if kind == "residual" or name in ("radius", "mass", "cks"):
                print(
                    tag,
                    a["pairs"],
                    a["stars"],
                    a["repeated"],
                    *[
                        "%.4f" % a[x]
                        for x in (
                            "r",
                            "r_lo",
                            "r_hi",
                            "between_component",
                            "within_component",
                            "between",
                            "within",
                            "within_lo",
                            "within_hi",
                        )
                    ],
                )
    for t in ["r", "between", "within"]:
        p = {
            r["variant"]: dict(p=r[t + "_p"] if np.isfinite(r[t + "_p"]) else 1.0)
            for r in ans
        }
        holm(p, "p")
        for r in ans:
            r[t + "_holm"] = p[r["variant"]]["holm_p"]
    output("results/size_samples.csv", index)
    output("results/size_components.csv", ans)


if __name__ == "__main__":
    main()
