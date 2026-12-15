"""Hold systems together when asking what changes as the catalogue expands."""

from collections import Counter, defaultdict
import numpy as np, csv, json, math
from scipy.stats import pearsonr
from pathlib import Path
from arrange import samples, split, subcatalog, read, SEED, B
from inference import compare, holm, moments, inf, rmat, draw, groups
from catalogue import output


def records(d, cut, names, universe):
    items = []
    for h, gaps in split(d, cut):
        for x, y in zip(gaps, gaps[1:]):
            items.append(
                dict(
                    key=names[h],
                    x=math.exp(x),
                    y=math.exp(y),
                    m=min(6, len(universe[h]) + 1),
                )
            )
    return items


def match(L, R, multiplier=False):
    """Same fractions of triples at each multiplicity. Stratum weights fixed to the average."""
    left = Counter(r["m"] for r in L)
    right = Counter(r["m"] for r in R)
    common = sorted(set(left) & set(right))
    tot = lambda S: sum(S[k] for k in common)
    target = {k: (left[k] / tot(left) + right[k] / tot(right)) / 2 for k in common}
    keys = sorted(set(groups(L)) | set(groups(R)))
    A, B0 = [
        np.array([moments([r for r in D if r["m"] == k], keys) for k in common])
        for D in [L, R]
    ]
    wt = np.array(list(target.values()))

    def repl(W):
        z = []
        for D in (A, B0):
            n = np.einsum("sh,khj->skj", W, D, optimize=True)
            valid = n[:, :, 0].min(1) > 0
            n = n / np.where(n[:, :, :1] == 0, 1, n[:, :, :1])
            ans = rmat((n * wt[None, :, None]).sum(1))
            ans[~valid] = np.nan
            z.append(ans)
        return np.stack([*z, z[1] - z[0]], axis=1)

    obs = repl(np.ones((1, len(keys))))[0]
    rng = np.random.default_rng(SEED)
    out = np.empty((B, 3))
    for i in range(0, B, 1000):
        w = (
            rng.exponential(size=(len(out[i : i + 1000]), len(keys)))
            if multiplier
            else rng.multinomial(
                len(keys), [1 / len(keys)] * len(keys), size=len(out[i : i + 1000])
            )
        )
        out[i : i + 1000] = repl(w)
    return dict(
        n=[len(L), len(R)],
        target=target,
        obs=obs.tolist(),
        ci=np.nanquantile(out, [0.025, 0.975], axis=0).T.tolist(),
        omitted_sparse=int((~np.isfinite(out[:, 2])).sum()),
    )


def main():
    W, P = samples()
    R = subcatalog("radius")
    ln = {r["star"]: r["kic"] for r in read("left")}
    rn = {r["host"]: r["kic"] or r["host"] for r in read("hosts")}
    # Only entries appearing in an eligible run need to have names.
    w = records(W, 4, ln, W)
    m = records(P, 4, rn, P)
    out = {}
    for cut in (25, 4):
        a = records(R, cut, rn, P)
        b = records(P, cut, rn, P)
        k = "add_other_" + str(cut)
        out[k] = compare(a, b, k, boot=True)
    holm(out, "robust_p")
    other = [r for r in m if r["key"] not in set(ln.values())]
    for name, b in [("all", m), ("right_unique", other)]:
        out["matched_" + name] = match(w, b)
        out["bayes_" + name] = match(w, b, True)
        out["merged_" + name] = match(
            *[[r | dict(m=min(5, r["m"])) for r in rows] for rows in [w, b]]
        )
        print("matched composition", name, out["matched_" + name])
    Path("results/composition.json").write_text(json.dumps(out, indent=2) + "\n")


if __name__ == "__main__":
    main()
