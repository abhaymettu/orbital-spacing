"""Kepler sensitivity against explicitly different references.

The published bootstrap redraws gaps across stars. A conditional randomization
keeps each host's observed spacings. Neither is a full Kepler survey simulator.
"""

from arrange import (
    cks,
    split,
    samples,
    pairs,
    B,
    SEED,
    pval,
    stats,
    conditional,
    moments,
)
from inference import holm
from catalogue import output
from pathlib import Path
import numpy as np, math, json, itertools

R_EARTH = 6378136 / 695700000
YEAR = 365.25


def properties():
    out = {}
    for h, rows in cks().items():
        p = np.array([a[0] for a in rows])
        r = np.array([a[1] for a in rows])
        assert all(a[2:5] == rows[0][2:5] for a in rows)
        mass, rs, cdpp = rows[0][2:5]
        # W18 eqs. 1 and 2. S/N = (limit period / actual period)^(1/3) times threshold
        # for an ideal survey of 3.5 yr with 6 hr CDPP, zero impact and the stated radii.
        amp = (
            (R_EARTH * r / rs) ** 2
            * 1.0e6
            / cdpp
            * np.sqrt(3.5 * 13 / 6 * rs / mass ** (1 / 3))
        )
        maxdays = YEAR * (amp / 10) ** 3
        duration = 13 * (p / YEAR / (mass / rs**3)) ** (1 / 3)
        direct = (
            (r * R_EARTH / rs) ** 2
            * 1e6
            * np.sqrt(3.5 * YEAR / p)
            / cdpp
            / np.sqrt(6 / duration)
        )
        assert abs(direct - 10 * (maxdays / p) ** (1 / 3)).max() < 1e-7
        out[h] = (p, r, maxdays)
    return out


def array_mc(props, pool_multi=True, N=10000, fixed=False, seed=SEED):
    """§4 steps 1–9, sort orbital rank, recompute adjacent ratios after missed planets."""
    rng = np.random.default_rng(seed)
    stars = [v for v in props.values() if len(v[0]) >= 3]
    pool = stars if pool_multi else list(props.values())
    qobs = np.concatenate([p[1:] / p[:-1] for p, r, m in pool])
    qobs = qobs[qobs < 4]
    pobs = np.array([p[0] for p, r, m in pool])
    mats = {
        k: np.zeros((N, 7))
        for k in ["ideal", "survey", "survey_recut", "survey_cut20_recut"]
    }
    for p, r, m in stars:
        n = len(p)
        q = rng.choice(qobs, (N, n - 1))
        inner = p[0] if fixed else rng.choice(pobs, (N, 1))
        lp = np.log(inner) + np.c_[np.zeros(N), np.cumsum(np.log(q), axis=1)]
        mats["ideal"] += moments(np.log(q))
        for strength in [1, 2]:
            keep = (lp <= np.log(1071)) & (lp < np.log(m / strength**3))
            # Repack survivors. Differences bridge unobserved planets in period space.
            lp2 = np.sort(np.where(keep, lp, 1.0e6), axis=1)
            d = np.diff(lp2, axis=1)
            triples = lp2[:, 2:] < 1.0e5
            ok = triples & (d[:, :-1] < np.log(4)) & (d[:, 1:] < np.log(4))
            if strength == 1:
                mats["survey"] += moments(d, triples)
                mats["survey_recut"] += moments(d, ok)
            else:
                mats["survey_cut20_recut"] += moments(d, ok)
    row = {}
    obs = 0.4640730711595776
    for label, a in mats.items():
        z = stats(a)[0]
        assert np.isfinite(z).all()
        row[label] = dict(
            reps=N,
            npool=len(qobs),
            innermost=len(pobs),
            mean_r=z.mean(),
            q_r=np.percentile(z, [2.5, 50, 97.5]).tolist(),
            mean_n=a[:, 0].mean(),
            q_n=np.percentile(a[:, 0], [2.5, 50, 97.5]).tolist(),
            above_observed=int(sum(z >= obs)),
            maximum=z.max(),
        )
    return row


def main():
    props = properties()
    W, _ = samples()
    out = {}
    allrows = []
    for stop in [10, 20]:
        keep = []
        one = []
        both = []
        ns = 0
        allpass = 0
        for h, (p, r, t) in props.items():
            m = t * (10 / stop) ** 3
            pass1 = np.minimum(m[1:], m[:-1]) > p[1:]
            ns += len(pass1)
            allpass += int(pass1.sum())
            for j in range(len(p) - 2):
                q = p[j + 1 : j + 3] / p[j : j + 2]
                if max(q) >= 4:
                    continue
                a = bool(pass1[j] and pass1[j + 1])
                b = bool(min(m[j : j + 3]) > p[j + 2])
                good = bool(np.all(m[j : j + 3] > p[j : j + 3]))
                if good:
                    keep.append(q)
                if a:
                    one.append(q)
                if b:
                    both.append(q)
                allrows.append(
                    dict(
                        host=h,
                        index=j + 1,
                        snr=stop,
                        observed_pass=int(good),
                        two_swaps=int(a),
                        all_outer=int(b),
                    )
                )
        cuts = dict(eligible_pairs=ns, swap_pairs=allpass, summary={})
        for label, z in zip(["detect", "two_swaps", "all_outer"], [keep, one, both]):
            cuts["summary"][label] = [len(z), float(np.corrcoef(np.log(z).T)[0, 1])]
        print("swap thresholds", stop, cuts)
        out["snr" + str(stop)] = cuts
    output("results/ckeep.csv", allrows)
    # The four runs share a seed; they are specification checks, never independent confirmations.
    for mode in ("multis", "all"):
        for fixed in (False, True):
            v = array_mc(props, mode == "multis", 10000, fixed)
            key = mode + ("_fixed" if fixed else "_redraw")
            print(
                "pooled",
                key,
                [
                    (
                        u,
                        round(g["mean_n"], 1),
                        round(g["mean_r"], 3),
                        g["above_observed"],
                    )
                    for u, g in v.items()
                ],
            )
            out[key] = v
    runs = split(W, 4, "intact")
    conditional_tests = {}
    for method in ("geometric", "threshold10", "threshold20", "outer10"):
        cut = 20 if method == "threshold20" else 10

        def ok(k, orders):
            p, rad, lim = props[k]
            d = p[0] * np.exp(np.c_[np.zeros(len(orders)), np.cumsum(orders, axis=1)])
            maxP = lim * (10 / cut) ** 3
            if method == "geometric":
                return (d <= 1071).all(axis=1)
            if method == "outer10":
                return (maxP.min() > p[-1]) * np.ones(len(d), bool)
            return (d < maxP).all(axis=1) & (d <= 1071).all(axis=1)

        use = [(k, q) for k, q in runs if ok(k, q[None, :])[0]]
        v = conditional(use, allowed=ok)
        count = sum(z[1] > z[2] for z in v["allowed"])
        print(
            method,
            len(use),
            len(pairs(use)),
            count,
            round(v["r"], 5),
            v["rand"]["mean"],
            v["rand"]["p"],
        )
        conditional_tests[method] = dict(
            n=len(use), triples=len(pairs(use)), restricted=count, **v
        )
    for f in ["rand", "diff_random"]:
        holm({k: v[f] for k, v in conditional_tests.items()}, "p")
    out["permitted_orders"] = conditional_tests
    Path("results/detect.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
