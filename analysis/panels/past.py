"""Re-read the historical measurements from public overview JSON, not the plotted values."""

from pathlib import Path
import csv, json

SOURCES = [
    ("HD%2020794", "HD 20794 c"),
    ("tau%20cet", "tau Cet e"),
    ("rho%20CrB", "rho CrB d"),
]


def prior():
    out = []
    for slug, name in SOURCES:
        raw = Path(f"raw/overview-{slug}.html").read_text().split("var json = ", 1)[1]
        j = json.JSONDecoder().raw_decode(raw)[0]
        refs = j["reference_dictionary"]
        ps = j["system"]["parameter_sets"]["planet"][name]
        for ref, solutions in ps.items():
            for _, solution in solutions.items():
                if not solution.get("pl_orbper", {}).get("value"):
                    continue
                d = refs[ref]
                out.append(
                    dict(
                        hostname=name[:-2],
                        pl_name=name,
                        site="https://exoplanetarchive.ipac.caltech.edu/overview/"
                        + slug,
                        ref=ref,
                        pl_orbper=solution["pl_orbper"]["value"],
                        pl_refname=d["bibcode"],
                        pl_pubdate=d["pubdate"],
                        releasedate=d["releasedate"],
                        status="withdrawn",
                    )
                )
    return out


if __name__ == "__main__":
    out = prior()
    with Path("results/withdrawn.csv").open("w") as f:
        w = csv.DictWriter(f, list(out[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(out)
    print([(a["pl_name"], a["pl_orbper"], a["releasedate"]) for a in out])
