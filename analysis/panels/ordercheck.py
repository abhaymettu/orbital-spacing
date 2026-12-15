import csv, json
from pathlib import Path


def main():
    v = json.loads(Path("results/arrange.json").read_text())
    u = list(csv.DictReader(open("results/r_order.csv")))
    assert {q["selection"] for q in u} == {k for k in v if "rank" in v[k]}
    errors = []
    for b in u:
        a = v[b["selection"]]
        s = a["rank"]
        errors.extend(
            abs(x - float(b[k]))
            for k, x in zip(
                ["D", "E", "p", "lo", "hi", "moment_r"],
                [s["D"], s["E"], s["p"], *s["reduction95"], a["analytic"]["moment_r"]],
            )
        )
    print(len(u), "exact laws independently computed, largest error", max(errors))
    assert max(errors) < 1e-10


if __name__ == "__main__":
    main()
