from pypdf import PdfReader
from pathlib import Path
from hashlib import sha256
from collections import Counter
from io import BytesIO
import re

Path("work").mkdir(exist_ok=True)
for name in ["Pratio_pratio4", "Pratio_pratio25"]:
    path = Path("raw/src/" + name + ".pdf")
    doc = PdfReader(path)
    b = doc.pages[0].get_contents().get_data()
    print(
        name,
        doc.metadata.get("/CreationDate"),
        sha256(b).hexdigest(),
        len(b),
        Counter(b.split()).most_common(8),
    )
    Path("work/" + name + ".bin").write_bytes(b)
    print(
        [
            (str(k), c.get_object().get("/Subtype"))
            for k, c in list(doc.pages[0]["/Resources"]["/XObject"].items())[:8]
        ]
    )
# Identify the journal reproduction of the left image.
a = PdfReader("raw/m24.pdf")
for k, p in enumerate(a.pages):
    if "/XObject" not in p["/Resources"]:
        continue
    for name, obj in p["/Resources"]["/XObject"].items():
        o = obj.get_object()
        if o.get("/Width") == 1000 and o.get("/Height") == 942:
            raw = o._data
            print(
                k + 1,
                name,
                sha256(raw).hexdigest(),
                "jpeg_bitwise",
                raw == Path("raw/src/Weiss_fig.jpg").read_bytes(),
            )
j = PdfReader("../chains/raw/chalmers.pdf").pages[8]["/Resources"]["/XObject"]["/Im10"][
    "/Resources"
]["/XObject"]["/Im0"]
print(
    "journal JPEG",
    j["/Filter"],
    sha256(j._data).hexdigest(),
    "jpeg_bitwise",
    j._data == Path("raw/src/Weiss_fig.jpg").read_bytes(),
)
print(
    "journal JPEG details",
    j.get("/ColorSpace"),
    j.get("/BitsPerComponent"),
    len(j.get_data()),
)
Path("work/journal-rgb.bin").write_bytes(j.get_data())
Path("work/journal-left.bin").write_bytes(j._data)
