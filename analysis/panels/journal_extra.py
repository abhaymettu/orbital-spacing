"""Locate the journal version of each submitted figure by its Figure caption."""

from pypdf import PdfReader
from pathlib import Path
from hashlib import sha256
import re

p = PdfReader("../chains/raw/chalmers.pdf")
for j in [9, 10, 11, 12]:
    page = p.pages[j]
    for k, s in page["/Resources"]["/XObject"].items():
        o = s.get_object()
        if o.get("/Subtype") != "/Form":
            continue
        data = o.get_data()
        lab = "journal-%d-%s" % (j, k[1:])
        Path("work/" + lab + ".bin").write_bytes(data)
        print(
            lab,
            len(data),
            "curves",
            data.count(b" c\n"),
            "transforms",
            data.count(b" cm\n"),
            "colours",
            data.count(b" rg\n"),
            sha256(data).hexdigest()[:8],
        )
        if len(data) < 100:
            for k2, s2 in o["/Resources"]["/XObject"].items():
                x = s2.get_object()
                print(lab, k2, x["/Subtype"], len(x.get_data()), x.get("/Width"))
                if x["/Subtype"] == "/Form":
                    Path("work/" + lab + "-" + k2[1:] + ".bin").write_bytes(
                        x.get_data()
                    )
for submitted, journal in [
    ("Avgradius_pratio", "journal-10-Im12-Fm0"),
    ("Std_r_pratio_in", "journal-9-Im11-Fm0"),
]:
    a = Path("work/" + submitted + ".bin").read_bytes()
    b = Path("work/" + journal + ".bin").read_bytes()
    print(submitted, "identical journal stream", a == b, sha256(b).hexdigest())
    assert a == b
