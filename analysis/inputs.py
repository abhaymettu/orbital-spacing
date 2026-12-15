"""Fetch source material for the extended analysis. No archive extraction to disk."""

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from urllib.parse import urlencode

from pypdf import PdfReader

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from sources import FIGURES, SUBMISSION, TABLE, fetch, members, require, verify

NASA = "https://exoplanetarchive.ipac.caltech.edu"
RAW = HERE / "panels" / "raw"
PAPERS = {
    "kepler/raw/1706.06204.pdf": (
        "https://arxiv.org/pdf/1706.06204",
        "6b3a4a07ecd4b15f2d9e0700cf466447ca4b715e33c72faf31c0996b34f4f9c9",
    ),
    "kepler/raw/w18final.pdf": (
        "https://authors.library.caltech.edu/api/records/3sa3s-ndx64/files/Weiss_2018_AJ_155_48.pdf/content",
        "0eceb79f23da285925a0b5e2cc7771e1da1f6251ec17746a6a0868d9a137bb60",
    ),
    "panels/raw/m24.pdf": (
        "https://arxiv.org/pdf/2410.23399",
        "9a5a46a218b0cc1ebc520526e293bce6f50ad8a9e003ee9be5334aff764a6fae",
    ),
}
JOURNAL = (
    "https://research.chalmers.se/publication/544300/file/544300_Fulltext.pdf",
    "9416ac91cee17c1097220d73130f925f9f716bd6194ee1b2f8b18ed7cbb953d9",
)
EXTRA = {
    "Figures/Weiss_fig.jpg": "ff8971dd91e6baa8b16d6e3d1c2c6168cd091f94e325dbc053ebb27c3ed5398d",
    "Orbital_spacings.tex": "42940cc64794d73ad7a96a3039efa3c0534aa90e3ffb05826aae85751666e3cd",
}
HISTORICAL = {
    "HD%2020794": (
        "HD 20794 c",
        "2544bc3b076203fd564cec1ab9fa5451621ba0cc35a2ab08c93aad12e97a894b",
    ),
    "rho%20CrB": (
        "rho CrB d",
        "3ca1e04cebdee89b5a031d7249948de5fd20a97143adca3e33405a6331382129",
    ),
    "tau%20cet": (
        "tau Cet e",
        "79eb6dc97f00083064614e5c01e7f910c516239d7174c9a519a969dcd87d9a6f",
    ),
}


def streams(item):
    obj = item.get_object()
    stream = obj.get_contents() if obj.get("/Type") == "/Page" else obj
    yield sha256(stream.get_data()).hexdigest()
    resources = obj["/Resources"] if "/Resources" in obj else {}
    if "/XObject" in resources:
        for _, child in sorted(resources["/XObject"].items()):
            yield from streams(child)


def check_journal(data, digest, name):
    # Chalmers generates a fresh cover page. Hash the decoded article streams,
    # including embedded images and figures, in stable traversal order.
    pages = list(PdfReader(io.BytesIO(data)).pages)[1:]
    hashes = [code for page in pages for code in streams(page)]
    require(len(hashes) == 57, "Journal layout changed")
    verify("\n".join(hashes).encode(), digest, name)
    return data


def encode(data):
    return json.dumps(data, separators=(",", ":")).encode()


def check_rows(data, digest, name):
    # Several TAP sort keys tie. Preserve duplicate rows, ignore their order.
    header, *rows = csv.reader(io.StringIO(data.decode()))
    verify(encode([header, sorted(rows)]), digest, name)
    return data


def reduce_overview(data, planet, digest, name):
    # Discard mutable page markup. Store only the scientific fields used by past.py.
    d = json.JSONDecoder().raw_decode(data.decode().split("var json = ", 1)[1])[0]
    sets = d["system"]["parameter_sets"]["planet"][planet]
    ref = d["reference_dictionary"]
    records, selected, refs = [], {}, {}
    fields = ("bibcode", "pubdate", "releasedate")
    for key, values in sets.items():
        for index, row in values.items():
            period = row.get("pl_orbper", {}).get("value")
            if period:
                refs[key] = {field: ref[key][field] for field in fields}
                records.append([str(period), *refs[key].values()])
                selected.setdefault(key, {})[index] = {"pl_orbper": {"value": period}}
    verify(encode(sorted(records)), digest, name)
    subset = {
        "reference_dictionary": refs,
        "system": {"parameter_sets": {"planet": {planet: selected}}},
    }
    return b"var json = " + encode(subset) + b";\n"


def store_file(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(path.read_bytes() == data, f"Conflicting local file: {path}")
    else:
        path.write_bytes(data)


def main(offline):
    archive = fetch("2410.23399v1.tar.gz", SUBMISSION, offline=offline)
    store_file(RAW / "m24.tar.gz", archive)
    store_file(
        HERE / "kepler/raw/table1.dat", fetch("table1.dat", TABLE, offline=offline)
    )
    for path, raw in members(archive, FIGURES | EXTRA).items():
        store_file(RAW / "src" / Path(path).name, raw)
    for name, source in PAPERS.items():
        dest = HERE / name
        fetch(dest.name, source, cache=dest.parent, offline=offline)
    fetch(
        "chalmers.pdf",
        JOURNAL,
        cache=HERE / "chains/raw",
        offline=offline,
        check=check_journal,
    )
    for name, item in json.loads((HERE / "queries.json").read_text()).items():
        url = NASA + "/TAP/sync?" + urlencode({"query": item["query"], "format": "csv"})
        fetch(
            name + ".csv",
            (url, item["sha256"]),
            cache=RAW,
            offline=offline,
            check=check_rows,
        )
    for slug, (planet, digest) in HISTORICAL.items():
        source = (NASA + "/overview/" + slug, digest)

        def check(data, digest, name, key=planet):
            return reduce_overview(data, key, digest, name)

        fetch(f"overview-{slug}.html", source, cache=RAW, offline=offline, check=check)
    print(
        "Verified publications, three historical planet records and four catalogue tables."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--offline", action="store_true")
    try:
        main(parser.parse_args().offline)
    except (ValueError, OSError, IndexError, KeyError) as exc:
        parser.exit(
            1,
            f"Cannot verify extended inputs: {exc}\nSee analysis/README.md for version drift.\n",
        )
