"""Validate the public aggregate tables and the entire identity crosswalk."""

import csv
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent
GOLD = ROOT.parent / "evidence"
RESULT = ROOT / "panels" / "results"
TABLES = (
    "contrasts",
    "selection",
    "threshold",
    "tail",
    "cutoff_sensitivity",
    "size_rival",
    "size_components",
    "allocation_totals",
    "swap_totals",
)


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def compare(label, first, second):
    if isinstance(first, list):
        if len(first) != len(second):
            raise ValueError(f"{label}: lengths differ")
        return sum(
            compare(f"{label}[{i}]", x, y)
            for i, (x, y) in enumerate(zip(first, second))
        )
    if isinstance(first, dict):
        if first.keys() != second.keys():
            raise ValueError(f"{label}: fields differ")
        return sum(compare(f"{label}.{k}", first[k], second[k]) for k in first)
    if first == second:
        return 1
    try:
        # Pure integers, names and exact rational strings must agree literally.
        if not isinstance(first, int) and not str(first).lstrip("-").isdigit():
            if math.isclose(float(first), float(second), rel_tol=2e-8, abs_tol=2e-9):
                return 1
    except (TypeError, ValueError):
        raise ValueError(f"{label}: {first!r} != {second!r}") from None
    raise ValueError(f"{label}: {first!r} != {second!r}")


def main():
    joined = {row["right"]: row["koi"] for row in read(RESULT / "join.csv")}
    identities = [
        {k: row[k] for k in ("mark", "host", "kic", "planets")}
        | {"koi": joined.get(row["mark"], "")}
        for row in read(RESULT / "right.csv")
    ]
    count = compare("host-map", read(GOLD / "host-map.csv"), identities)
    order = json.loads((RESULT / "arrange.json").read_text())
    for rec in order.values():
        if rec.pop("allowed", None):
            raise ValueError("Unexpected conditional restriction")
    count += compare("order", json.loads((GOLD / "order.json").read_text()), order)
    for name in TABLES:
        filename = name + ".csv"
        count += compare(name, read(GOLD / filename), read(RESULT / filename))
    print(f"{count} fields checked, including all 331 host assignments")


if __name__ == "__main__":
    main()
