"""A tidy export of the reported paired resamples for vector plotting."""

from pathlib import Path
import json, csv


def read(f):
    return json.loads(Path("results/" + f + ".json").read_text())


raw = read("inference")
v = raw["views"]
with open("results/contrasts.csv", "w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(
        [
            "view",
            "hosts",
            "n_left",
            "n_right",
            "left",
            "right",
            "diff",
            "low",
            "high",
            "paired_se",
            "p",
        ]
    )
    for lab, z in [
        ("drawn", raw["primary"]),
        ("literal", v["literal"]),
        ("same_hosts", v["overlap"]),
        ("same_planets", read("shared")["matched"]),
    ]:
        a = z["left"]
        b = z["right"]
        ci = z["pooled"]["pctl"][2]
        assert z["pooled"]["n"] == 50000
        out.writerow(
            [
                lab,
                a["hosts"] + b["hosts"] - z["shared"],
                a["marks"],
                b["marks"],
                a["r"],
                b["r"],
                z["diff"],
                ci[0],
                ci[2],
                z["se"],
                z["robust_p"],
            ]
        )
