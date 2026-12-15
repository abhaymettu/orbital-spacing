"""Run from any directory with Python 3.10+ and its standard library."""

import argparse
import csv
import json
from math import exp

from compare import compare
from sources import FIGURES, ROOT, SUBMISSION, TABLE, fetch, members, require
from spacing import cor, mixture, rank_law, recover, shuffle

OUT = ROOT / "build"


def write_csv(name, rows):
    with (OUT / f"{name}.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(offline=False, compare_tables=False):
    archive = fetch("2410.23399v1.tar.gz", SUBMISSION, offline=offline)
    points, runs, gaps, geometry = recover(members(archive, FIGURES))
    r = cor(points)
    exact, counts = rank_law(gaps)
    moments = mixture(gaps)
    random, draws = shuffle(gaps, r)
    require(
        (len(points), len(runs), exact["informative"]) == (331, 218, 81)
        and (exact["D"], exact["expected"]) == (286, 296)
        and abs(exact["p_two_sided"] - 0.178663243913) < 1e-10
        and abs(r - 0.295101798778) < 1e-10
        and abs(moments["r"] - 0.297494239328) < 1e-10
        and abs(random["mean"] - 0.298571) < 0.001,
        "Published run check failed",
    )
    result = {
        "geometry": geometry,
        "r_log": r,
        "r_linear": cor([(exp(x), exp(y)) for x, y in points]),
        "shuffle": random,
        "mixture": moments,
        "rank": exact,
    }
    print(
        f"{len(points)} marks | {len(runs)} runs | {exact['informative']} informative for ranks"
    )
    print(f"Log Pearson r = {r:.4f} | shuffle mean = {random['mean']:.4f}")
    lo, hi = random["central_95"]
    print(f"Central 95% of shuffles = [{lo:.4f}, {hi:.4f}]")
    print(
        f"Rank distance = {exact['D']} | expected = {exact['expected']:g} | exact p = {exact['p_two_sided']:.6f}"
    )
    write_csv("rank", [{"distance": d, "count": counts[d]} for d in sorted(counts)])
    write_csv(
        "runs",
        [
            {"run": n, "mark": i + 1, "x_log": points[i][0], "y_log": points[i][1]}
            for n, run in enumerate(runs, 1)
            for i in run
        ],
    )
    with (OUT / "shuffled.csv").open("w") as f:
        f.write("r\n")
        f.writelines(f"{value:.12f}\n" for value in draws)
    if compare_tables:
        table = fetch("table1.dat", TABLE, offline=offline)
        checks, tables = compare(table.decode(), points, runs)
        require(
            [
                checks[x]
                for x in (
                    "left",
                    "left_hosts",
                    "left_literal",
                    "left_literal_hosts",
                    "right_hosts",
                    "right_pairs",
                    "right_planets",
                    "shared_hosts",
                    "shared_triples",
                    "shared_triple_hosts",
                )
            ]
            == [165, 104, 162, 103, 217, 549, 767, 90, 129, 87],
            "Assignment check failed",
        )
        require(
            all(
                abs(x - y) < 2e-6
                for x, y in zip(checks["matched_r"], (0.426554, 0.426376))
            ),
            "Matched ratios changed",
        )
        for name, rows in tables.items():
            write_csv(name, rows)
        print(
            f"Earlier panel = {checks['left']} comparisons | {checks['left_literal']} consecutive"
        )
        a, b = checks["matched_r"]
        print(f"{checks['shared_triples']} common triples | r = {a:.5f} and {b:.5f}")
        result["comparison"] = checks
    (OUT / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    print("PASS")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--offline", action="store_true", help="Require cached, verified inputs"
    )
    parser.add_argument(
        "--compare", action="store_true", help="Also check the 2018 comparison"
    )
    try:
        args = parser.parse_args()
        run(offline=args.offline, compare_tables=args.compare)
    except (OSError, ValueError) as error:
        parser.exit(
            1,
            f"Cannot reproduce: {error}\nSee the input recovery steps in AGENTS.md.\n",
        )
