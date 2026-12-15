"""Expose the preprint and journal paths for the CKS size-spacing comparison."""

from pathlib import Path
from pypdf import PdfReader
import re

for key in ["1706.06204", "w18final"]:
    doc = PdfReader("../kepler/raw/" + key + ".pdf")
    for index, p in enumerate(doc.pages):
        t = p.extract_text().replace("\n", " ")
        if not re.search("Figure *12[. ] *The *average", t):
            continue

        def save(b, name):
            print(index + 1, name, len(b), b.count(b" c\n"), b.count(b" c "))
            Path("work/" + name + ".bin").write_bytes(b)

        save(p.get_contents().get_data(), "size-" + key)
        if "/XObject" in p["/Resources"]:
            for name, c in p["/Resources"]["/XObject"].items():
                o = c.get_object()
                if o["/Subtype"] == "/Form":
                    save(o.get_data(), "size-" + key + "-" + name[1:])
