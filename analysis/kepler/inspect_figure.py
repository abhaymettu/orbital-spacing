import re
from pypdf import PdfReader
from collections import Counter
from pathlib import Path

Path("work").mkdir(exist_ok=True)
for key, index in [("1706.06204", 5), ("w18final", 4)]:
    p = PdfReader("raw/" + key + ".pdf").pages[index]

    def summarize(c, k):
        b = c.get_data()
        Path("work/" + k + ".bin").write_bytes(b)
        ops = Counter(
            t.decode()
            for t in re.findall(
                rb"(?<!\S)(Do|cm|S|s|c|re|f\*?|m|l|h|q|Q|W|Tj|TJ)(?!\S)", b
            )
        )
        print(k, len(b), ops.most_common(9))

    summarize(p.get_contents(), key)
    objs = p["/Resources"].get("/XObject", {})
    if objs:
        for name, c in objs.get_object().items():
            o = c.get_object()
            if o["/Subtype"] == "/Form":
                summarize(o, key + "-" + str(name)[1:])
            else:
                print(name, o["/Subtype"], o.get("/Width"), o.get("/Height"))
