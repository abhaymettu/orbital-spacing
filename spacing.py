"""Recover runs of log period ratios from two specific Matplotlib vector files."""

import re
import zlib
from collections import Counter
from functools import lru_cache
from itertools import pairwise, permutations
from math import fsum, log, sqrt
from random import Random

from sources import require

TOL = 1e-9  # natural-log period ratio
SEED = 20261215
DRAWS = 50_000


def read_plot(pdf, limit):
    """Read the scatter layer of the hash-checked source PDFs, not arbitrary PDFs."""
    header = b"\n9 0 obj\n<< /Filter /FlateDecode /Length 12 0 R >>\nstream\n"
    require(pdf.count(header) == 1, "Unrecognized content stream")
    text = zlib.decompress(pdf.split(header)[1]).decode("latin-1")
    box = re.search(r"([\d.]+) ([\d.]+) ([\d.]+) ([\d.]+) re W n", text)
    require(box, "Missing clip rectangle")
    left, bottom, width, height = map(float, box.groups())
    layer = text[box.start() :].split("\nQ", 1)[0]
    moves = re.findall(r"1 0 0 1 ([-.\d]+) ([-.\d]+) cm\s+/P0 Do", layer)
    require(
        len(moves)
        == layer.count(" cm")
        == layer.count("/P0 Do")
        == {4: 331, 25: 413}[limit],
        "Unexpected transforms or point count",
    )
    # PDF translations accumulate. Both axes start at 1. The compact plot's frame
    # extends to 4.2 even though its selection threshold is 4.
    span = log(4.2 if limit == 4 else 25)
    x = y = 0.0
    pairs = []
    for dx, dy in moves:
        x += float(dx)
        y += float(dy)
        pairs.append(((x - left) * span / width, (y - bottom) * span / height))
    require(all(0 < a < log(limit) for pair in pairs for a in pair), "Off-scale mark")
    return pairs


def infer_runs(pairs, tol=TOL):
    """Find every y -> x match, without using file order or a host catalogue."""
    pred, succ = {}, {}
    worst = 0.0
    nearest = float("inf")
    for i, (_, y) in enumerate(pairs):
        for j, (x, _) in enumerate(pairs):
            if i == j:
                continue
            gap = abs(y - x)
            if gap < tol:
                require(i not in succ and j not in pred, "Ambiguous ratio chain")
                succ[i], pred[j] = j, i
                worst = max(worst, gap)
            else:
                nearest = min(nearest, gap)
    chains = []
    for first in range(len(pairs)):
        if first not in pred:
            line = [first]
            while line[-1] in succ:
                line.append(succ[line[-1]])
            chains.append(line)
    require(sum(map(len, chains)) == len(pairs), "Cycle in ratio matches")
    return chains, {"links": len(succ), "worst_link": worst, "nearest_miss": nearest}


def recover(figures):
    compact = read_plot(figures["Figures/Pratio_pratio4.pdf"], 4)
    broad = read_plot(figures["Figures/Pratio_pratio25.pdf"], 25)
    indices = [i for i, p in enumerate(broad) if max(p) < log(4)]
    require(len(indices) == len(compact), "Panels disagree on membership")
    residual = max(
        abs(a - b) for i, p in zip(indices, compact) for a, b in zip(broad[i], p)
    )
    require(residual < TOL, "Panels disagree on coordinates or draw order")
    runs, narrow_info = infer_runs(compact)
    wide, wide_info = infer_runs(broad)
    # Check drawing order *after* matching. Is every compact run a contiguous
    # part of one wider chain? How many wider chains appear more than once?
    for paths in (wide, runs):
        require(
            all(b == a + 1 for path in paths for a, b in pairwise(path)),
            "Unexpected draw order",
        )
    parent = {i: n for n, path in enumerate(wide) for i in path}
    parents = []
    for path in runs:
        chain = {parent[indices[i]] for i in path}
        require(len(chain) == 1, "Run crosses two wider chains")
        parents.append(chain.pop())
    narrow_info.update(
        runs=len(runs),
        broader_chains=len(set(parents)),
        split_chains=sum(n > 1 for n in Counter(parents).values()),
        max_panel_error=residual,
    )
    gaps = [
        (compact[path[0]][0],) + tuple(compact[i][1] for i in path) for path in runs
    ]
    return compact, runs, gaps, {"figure7": wide_info, "figure8": narrow_info}


def path(order):
    return sum(abs(a - b) for a, b in pairwise(order))


@lru_cache(None)
def path_counts(m):
    return Counter(path(seq) for seq in permutations(range(m)))


def rank_law(runs):
    """Exact rank roughness distribution, by integer convolution across runs."""
    # Two gaps always contribute exactly one. Drop that constant.
    runs = [q for q in runs if len(q) >= 3]
    observed = informative = 0
    law = Counter({0: 1})
    for run in runs:
        m = len(run)
        require(len(set(run)) == m and m >= 2, "Tied or missing ratio")
        ranks = {value: i for i, value in enumerate(sorted(run))}
        observed += path([ranks[x] for x in run])
        informative += int(m >= 3)
        updated = Counter()
        for a, count in law.items():
            for b, ways in path_counts(m).items():
                updated[a + b] += count * ways
        law = updated
    total = sum(law.values())
    low = sum(n for d, n in law.items() if d <= observed)
    high = sum(n for d, n in law.items() if d >= observed)
    mean = sum(d * n for d, n in law.items()) / total
    require(
        abs(mean - sum(len(x) ** 2 - 1 for x in runs) / 3) < 1e-10,
        "Rank expectation check failed",
    )
    return {
        "D": observed,
        "expected": mean,
        "informative": informative,
        "p_two_sided": min(1.0, 2 * min(low, high) / total),
    }, law


def mixture(runs):
    """Correlation of a single uniformly chosen edge after uniform reordering."""
    n = sum(len(q) - 1 for q in runs)
    mu = [(len(q) - 1, fsum(q) / len(q)) for q in runs]
    mean = fsum(w * u for w, u in mu) / n
    between = fsum(w * (u - mean) ** 2 for w, u in mu) / n
    var = [fsum((x - u) ** 2 for x in q) / len(q) for q, (_, u) in zip(runs, mu)]
    within = fsum(w * v for (w, _), v in zip(mu, var)) / n
    correction = fsum(var) / n
    return {
        "between": between,
        "within": within,
        "penalty": correction,
        "r": (between - correction) / (between + within),
    }


def cor(pairs):
    x, y = zip(*pairs)
    u, v = fsum(x) / len(x), fsum(y) / len(y)
    xy = fsum((a - u) * (b - v) for a, b in pairs)
    return xy / sqrt(fsum((a - u) ** 2 for a in x) * fsum((b - v) ** 2 for b in y))


def shuffle(runs, observed, draws=DRAWS, seed=SEED):
    """Draw one permutation per run per replicate and pool all overlapping edges.

    A permutation changes the two endpoints and its adjacent cross-product.
    Everything else needed for Pearson's r is invariant. Precompute those three
    quantities to avoid constructing millions of intermediate scatterplots.
    """
    rng = Random(seed)
    n = sum(len(q) - 1 for q in runs)
    total = fsum(map(fsum, runs))
    square = fsum(x * x for q in runs for x in q)
    samples = [[total, total, square, square, 0.0] for _ in range(draws)]
    for q in runs:
        states = [
            (v[-1], v[0], v[-1] ** 2, v[0] ** 2, fsum(a * b for a, b in pairwise(v)))
            for v in permutations(q)
        ]
        for row, (a, b, aa, bb, ab) in zip(samples, rng.choices(states, k=draws)):
            row[0] -= a
            row[1] -= b
            row[2] -= aa
            row[3] -= bb
            row[4] += ab
    sims = sorted(
        (n * ab - a * b) / sqrt((n * aa - a * a) * (n * bb - b * b))
        for a, b, aa, bb, ab in samples
    )
    low = sum(r <= observed + 1e-11 for r in sims)
    high = sum(r >= observed - 1e-11 for r in sims)
    return {
        "seed": seed,
        "draws": draws,
        "mean": fsum(sims) / draws,
        "central_95": [sims[int(draws * p)] for p in (0.025, 0.975)],
        "p_two_sided": min(1.0, 2 * (min(low, high) + 1) / (draws + 1)),
    }, sims
