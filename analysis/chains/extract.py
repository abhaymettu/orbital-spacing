"""Inspect public aggregate charts, preserving the embedded source stream hashes."""

from pypdf import PdfReader
from pathlib import Path
from hashlib import sha256
import re
from collections import Counter


def scan(key, obj, seen):
    o = obj.get_object()
    if o.get("/Subtype") == "/Image":
        print(key, "image", o["/Width"], o["/Height"])
        return
    b = (o.get_contents() if hasattr(o, "get_contents") else o).get_data()
    print(key, len(b), sha256(b).hexdigest(), Counter(b.split()).most_common(9))
    Path("work/" + key + ".bin").write_bytes(b)
    for name, c in (
        o["/Resources"]["/XObject"].items() if "/XObject" in o["/Resources"] else []
    ):
        if c.idnum not in seen:
            seen.add(c.idnum)
            scan(key + "-" + str(name)[1:], c, seen)


if __name__ == "__main__":
    Path("work").mkdir(exist_ok=True)
    for file in ["chalmers", "preprint"]:
        path = Path("raw/" + file + ".pdf")
        if path.is_file():
            doc = PdfReader(path)
            for p in (7, 8) if file == "chalmers" else (6, 7):
                scan(file + str(p + 1), doc.pages[p], set())
