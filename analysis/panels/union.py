"""An independent candidate search using only the submitted PDFs and possible periods.

Start from *any* compatible pair. Append a new planet whenever its period matches the
next ratio. No priors on fixed planet ordering, discovery dates or median periods.
Also check the four large-gap truncations, requiring a possible omitted period.
"""

import bisect, csv, json, math, itertools
from collections import defaultdict, Counter
from pathlib import Path
from catalogue import retro, output
from candidates import blocks
from sourcepoints import coords
from identify import accepted


def index(catalog):
    pairs = []
    periods = {}
    for name, ps in catalog.items():
        vals = sorted(
            {
                (math.log(float(r["pl_orbper"])), k, float(r["pl_orbper"]))
                for k, rows in ps.items()
                for r in rows
                if accepted(r)
            }
        )
        if len({k for x, k, d in vals}) < 3:
            continue
        periods[name] = vals
        for a, b in itertools.combinations(vals, 2):
            if a[1] != b[1] and b[0] > a[0]:
                pairs.append((b[0] - a[0], name, a, b))
    pairs.sort()
    return [v[0] for v in pairs], pairs, periods


def locate(idx, target, degree, tol, solutions=None):
    keys, pairs, periods = idx
    best = {}
    distinct = set()
    byplanets = set()
    lo = bisect.bisect_left(keys, target[0] - tol)
    hi = bisect.bisect_right(keys, target[0] + tol)

    def visit(h, path, used, err):
        i = len(path) - 1
        if i == len(target):
            if len(path) < degree:
                assert degree == len(path) + 1
                if not any(
                    k not in used
                    and (
                        v <= path[0][0] - math.log(25)
                        or v >= path[-1][0] + math.log(25)
                    )
                    for v, k, d in periods[h]
                ):
                    return
            planets = tuple(v[1] for v in path)
            days = tuple(v[2] for v in path)
            if err <= 3e-5:
                byplanets.add(planets)
                distinct.add((planets, days))
            rec = (err, h, planets, days)
            if h not in best or best[h] > rec:
                best[h] = rec
            return
        want = path[-1][0] + target[i]
        j = bisect.bisect_left(periods[h], (want - tol,))
        for item in periods[h][j:]:
            if item[0] > want + tol:
                break
            if item[1] not in used:
                visit(
                    h, path + (item,), used | {item[1]}, max(err, abs(want - item[0]))
                )

    for v, h, a, b in pairs[lo:hi]:
        if len({k for _, k, _ in periods[h]}) < degree:
            continue
        visit(h, (a, b), {a[1], b[1]}, abs(v - target[0]))
    if solutions is not None:
        solutions.update(distinct)
    return sorted(best.values()), len(byplanets), len(distinct)


def main():
    wide = coords(7)
    reference = {
        int(r["component"]): r["host"]
        for r in csv.DictReader(open("results/hosts.csv"))
    }
    out = []
    for mode in ["pub", "all"]:
        idx = index(retro(mode))
        print("Dictionary", mode, len(idx[1]), len(idx[2]))
        rows = []
        for i, rr in blocks().items():
            q = wide[[int(r["fig7"]) - 1 for r in rr]]
            gaps = [q[0, 0]] + list(q[:, 1])
            found, nplanets, ntimes = locate(
                idx, gaps, int(rr[0]["multiplicity"]), 0.005
            )
            assert found
            err, h, names, days = found[0]
            alt = found[1] if len(found) > 1 else None
            rows.append(
                dict(
                    dictionary=mode,
                    component=i,
                    host=h,
                    preferred_log=err,
                    other_log=alt[0] if alt else ">.005",
                    other_host=alt[1] if alt else "",
                    compatible_hosts=sum(e[0] <= 0.00003 for e in found),
                    compatible_planet_lists=nplanets,
                    compatible_period_lists=ntimes,
                    agree=int(reference[i] == h),
                    best_planets="|".join(names),
                    best_periods="|".join(map(str, days)),
                )
            )
        print(
            "compatible",
            Counter(
                (r["compatible_hosts"], r["compatible_planet_lists"]) for r in rows
            ),
        )
        print(
            "accuracy",
            [
                (s, sum(r["preferred_log"] <= s for r in rows))
                for s in [1e-9, 1e-7, 3e-5, 1e-4]
            ],
        )
        print(
            "alternatives",
            min([v["other_log"] for v in rows if v["other_host"]]),
            "ambiguous period lists",
            sum(r["compatible_period_lists"] > 1 for r in rows),
        )
        print(
            "worst",
            [
                (r["host"], r["preferred_log"])
                for r in sorted(rows, key=lambda r: -r["preferred_log"])[:5]
            ],
        )
        print(
            "disagreement",
            [(r["host"], r["component"]) for r in rows if not r["agree"]],
        )
        out.extend(rows)
    output("results/unordered.csv", out)


if __name__ == "__main__":
    main()
