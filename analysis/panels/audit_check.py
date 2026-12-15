import csv, json
from pathlib import Path
import numpy as np


def get(file):
    return list(csv.DictReader(open(f"results/{file}.csv")))


v = json.load(open("results/inference.json"))
p = v["primary"]
z = get("independent-core")[0]
obs = [
    p["left"]["r"],
    p["right"]["r"],
    p["diff"],
    v["subsets"]["right_only"]["r"],
    p["left"]["se"],
    p["right"]["se"],
    p["se"],
    p["covariance"],
]
for key, value in zip(z, obs):
    print(key, "difference", float(z[key]) - value)
    assert abs(float(z[key]) - value) < 1e-5
V = get("independent-hosts")
m = get("right")
assert len(V) == len(m) == 331 and all(r["host"] == s["host"] for r, s in zip(m, V))
L = np.array(p["pooled"]["pctl"] + [v["views"]["disjoint"]["pooled"]["pctl"][1]])
# The right-only interval in inference.py uses 104 + 127 disjoint stars, also 231.
R = np.loadtxt(
    "results/independent-intervals.csv", delimiter=",", skiprows=1, usecols=(1, 2, 3, 4)
).T
print("largest absolute percentile discrepancy", abs(L - R).max())
assert abs(L - R).max() < 0.01
