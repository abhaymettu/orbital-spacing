"""Expose supplementary constraints in submitted figures, exact archive onto disk."""

from pypdf import PdfReader
from pathlib import Path
from io import BytesIO
import tarfile, re

Path("work").mkdir(exist_ok=True)
with tarfile.open("raw/m24.tar.gz", "r:gz") as z:
    for name in (
        "Hist_period_npl",
        "Hist_pratio_npl25",
        "Hist_pratio_npl4",
        "Piechart",
        "Avgradius_pratio",
        "Avgmass_pratio",
        "Std_r_pratio_in",
        "Std_m_pratio_in",
    ):
        path = f"Figures/{name}.pdf"
        src = z.extractfile(path).read()
        doc = PdfReader(BytesIO(src))
        v = doc.pages[0].get_contents().get_data()
        Path("work/" + name + ".bin").write_bytes(v)
        print(
            name,
            "date",
            doc.metadata.get("/CreationDate"),
            "len",
            len(v),
            "n_mark",
            v.count(b"/P0 Do"),
            "n_paths",
            v.count(b"\nh\n"),
        )
        Path("work/" + name + ".txt").write_text(doc.pages[0].extract_text())
