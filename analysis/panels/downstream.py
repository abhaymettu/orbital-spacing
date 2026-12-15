"""Independent consequences for radius, mass, and system-level dispersion plots.

All pairs are recovered directly from preprint vector coordinates. The parent
period witness is used only to check the ranking examples in the text.
"""

import math, re, json
import numpy as np
from pathlib import Path
from scipy.stats import pearsonr, spearmanr
from scipy.optimize import linear_sum_assignment
from arrange import samples, subcatalog, read
from inference import summarize, compare, holm
from catalogue import output


# The horizontal axes of Figures 9 and 11 are *linear*, in base-10 log dispersion.
def xy(d):
    txt = Path("work/Std_" + d[0] + "_pratio_in.bin").read_text()
    points = []
    scale = []
    for idx in [0] if d == "radius" else [0, 2]:
        a = np.array(
            re.findall(r"1 0 0 1 ([-.0-9]+) ([-.0-9]+) cm /M" + str(idx) + r" Do", txt),
            float,
        )
        points.append(np.cumsum(a, axis=0))
        scale.extend([idx] * len(a))
    x, y = np.concatenate(points).T
    if d == "radius":
        assert len(x) == 206
        return (
            (x - 77.835625) / 1395,
            (y - 54.269135) / (388.08 / 0.39),
            np.array(scale),
        )
    assert len(x) == 46
    return (
        (x - 79.945264) * 0.50 / (445.333478 - 79.945264),
        (y - 55.089251) / (439.326875 - 55.089251),
        np.array(scale),
    )


def disp(q, centre="arithmetic", dd=0):
    # q is already log(period ratio), with m observations from m+1 planets
    m = len(q)
    mean = np.log(np.mean(np.exp(q))) if centre == "arithmetic" else np.mean(q)
    return float(np.sqrt(np.sum((q - mean) ** 2) / (m + dd)) / np.log(10))


def sigma():
    W, P = samples()
    out = {}
    allpts = []
    uniq = []
    for d in ["radius", "mass"]:
        x, y, markers = xy(d)
        g = subcatalog(d)
        if d == "radius":
            g = {h: q for h, q in g.items() if max(q) < math.log(6.0)}
        assert len(g) == len(x)
        tt = []
        for how in ["arithmetic", "geometric"]:
            for dd in [0, 1, -1]:
                a = np.array([disp(q, how, dd) for q in g.values()])
                z = abs(x[:, None] - a)
                i, j = linear_sum_assignment(z)
                good = int(sum(z[i, j] < 1.0e-7))
                tt.append(
                    dict(
                        catalogue=d,
                        centre=how,
                        denominator_offset=dd,
                        matches=good,
                        max_err=max(z[i, j]),
                        mean_err=np.mean(z[i, j]),
                    )
                )
        print(
            d,
            "dispersion fits",
            [
                (
                    q["centre"][:4],
                    q["denominator_offset"],
                    q["matches"],
                    round(q["max_err"], 6),
                )
                for q in tt
            ],
        )
        best = min(tt, key=lambda q: q["max_err"])
        a = np.array(
            [disp(q, best["centre"], best["denominator_offset"]) for q in g.values()]
        )
        z = abs(x[:, None] - a)
        i, j = linear_sum_assignment(z)
        valid = bool(best["matches"] == len(x) and np.all((z < 1.0e-7).sum(1) == 1))
        print(
            "unique",
            valid,
            "minimum distance to runner-up",
            np.partition(z, 1, axis=1)[:, 1].min(),
        )
        if valid:
            by = [list(g)[k] for k in j]
            small = np.array([max(g[h]) < math.log(2) for h in by])
            if d == "mass":
                assert (small == (markers == 2)).all()
            for k, h in enumerate(by):
                allpts.append(
                    dict(
                        catalogue=d,
                        mark=k + 1,
                        host=h,
                        spacing=x[k],
                        vertical=y[k],
                        max_ratio=math.exp(max(g[h])),
                        n=len(g[h]) + 1,
                        under_two=int(small[k]),
                        residual=abs(a[j[k]] - x[k]),
                    )
                )
        else:
            small = markers == 2
        checks = {}
        for name, filt in [("full", np.ones(len(x), bool)), ("under_two", small)]:
            if sum(filt) < 4:
                continue
            r, p = pearsonr(x[filt], y[filt])
            rho, p2 = spearmanr(x[filt], y[filt])
            print(
                d,
                name,
                int(sum(filt)),
                round(r, 5),
                round(p, 6),
                round(rho, 5),
                round(p2, 5),
            )
            checks[name] = dict(n=int(sum(filt)), pearson=r, p=p, spearman=rho, p_s=p2)
        out[d] = dict(fits=tt, identified=valid, results=checks)
        if d == "radius":
            u = subcatalog(d)
            print(
                "outside display K2-183",
                disp(u["K2-183"]),
                "Kepler-1311",
                disp(u["Kepler-1311"]),
            )
    if allpts:
        output("results/dispersion_marks.csv", allpts)
    t = sorted((disp(q), h) for h, q in P.items())
    print("lowest and highest", t[:5], t[-5:])
    output("results/dispersion_period.csv", [dict(host=h, dispersion=v) for v, h in t])
    return out


def series(d):
    return {
        (r["host"], int(r["position_within_7"])): dict(
            key=r["host"], x=float(r["ratio"]), y=float(r["mean"])
        )
        for r in read(d + "_membership")
    }


def main():
    r, m = series("radius"), series("mass")
    print("mass pairs missing from radius", len(m.keys() - r.keys()))
    common = sorted(m.keys() & r.keys())
    assert max(abs(m[k]["x"] - r[k]["x"]) for k in common) < 1.0e-8
    sr, sm = [[d[k] for k in common] for d in [r, m]]
    radii = list(r.values())
    masses = list(m.values())
    yn = np.array([s["y"] for s in radii])
    print(
        "below 1", (yn < 1).sum(), "nearest", sorted(yn, key=lambda x: abs(1 - x))[:4]
    )
    out = {}
    variants = {}
    flat = []
    for label, z in [
        ("size", radii),
        ("above_one", [s for s in radii if s["y"] >= 1]),
        ("one_to_four", [s for s in radii if 1 <= s["y"] <= 4]),
        ("mass", masses),
        ("size_matched", sr),
        ("mass_matched", sm),
    ]:
        for cutoff in [None, 4]:
            t = z if cutoff is None else [a for a in z if a["x"] < cutoff]
            case = label + ("_4" if cutoff else "")
            for scale in ["log", "raw", "rank"]:
                a = summarize(t, scale)
                variants[case + "_" + scale] = a
                if scale == "log":
                    print(
                        case,
                        len(t),
                        a["hosts"],
                        "r %.5f nominal %.6g cluster %.6g"
                        % (a["r"], a["nominal_p"], a["waldP"]),
                    )
    holm(variants, "waldP")
    for key, a in variants.items():
        flat.append(
            dict(
                case=key,
                n=a["marks"],
                stars=a["hosts"],
                r=a["r"],
                p=a["nominal_p"],
                se=a["se"],
                low=a["waldCI"][0],
                high=a["waldCI"][1],
                p_cluster=a["waldP"],
                holm=a["holm_waldP"],
            )
        )
    output("results/downstream.csv", flat)
    out["summaries"] = variants
    contrasts = {}
    for label, z, w in [
        ("as_shown", radii, masses),
        ("same_pairs", sr, sm),
        ("omit_small", radii, [v for v in radii if v["y"] >= 1]),
    ]:
        for scale in ["log", "raw", "rank"]:
            contrasts[label + "_" + scale] = compare(
                z, w, label + "_" + scale, scale, boot=scale == "log"
            )
    holm(contrasts, "robust_p")
    out["contrasts"] = contrasts
    out["dispersions"] = sigma()
    Path("results/downstream.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
