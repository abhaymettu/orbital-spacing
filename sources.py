"""Fetch the two fixed publications. No data from the live catalogue is needed."""

import hashlib
import io
import os
import tarfile
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "build" / "inputs"
SUBMISSION = (
    "https://arxiv.org/src/2410.23399v1",
    "7adea82cd60272d4e9a63efb37656aa854ce59965fbb67471bedce2433a5fe76",
)
TABLE = (
    "https://content.cld.iop.org/journals/1538-3881/155/1/48/revision1/ajaa9ff6t1_mrt.txt",
    "5c55be46c6162c11e76af3d6d2283dfa8b769f3f76355090ebec765ba87874d7",
)
FIGURES = {
    "Figures/Pratio_pratio4.pdf": "4bea6b24708a0eb1c638084190cc62197e046fa78c5c2242aa9866d8704c4163",
    "Figures/Pratio_pratio25.pdf": "0668100b8702a3770a1c38389809d18f36f7c43fef39396573ff74fe589a99c9",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def verify(data, digest, name):
    found = hashlib.sha256(data).hexdigest()
    require(found == digest, f"{name} SHA-256 {found}, expected {digest}")
    return data


def download(url):
    print(f"Fetching {url}", flush=True)
    request = urllib.request.Request(url, headers={"User-Agent": "orbital-spacing/1.0"})
    with urllib.request.urlopen(request, timeout=120) as result:
        require(result.geturl().startswith("https://"), "Insecure redirect")
        return result.read()


def fetch(name, source, *, offline=False, cache=CACHE, check=verify):
    """Verify on every read, including cache hits. Only publish complete files."""
    url, digest = source
    target = cache / name
    if target.is_file():
        return check(target.read_bytes(), digest, target)
    if offline:
        raise FileNotFoundError(f"Missing {target}. Run once without --offline.")
    data = check(download(url), digest, url)
    cache.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=cache, delete=False) as tmp:
        try:
            tmp.write(data)
            tmp.close()
            os.replace(tmp.name, target)
        finally:
            Path(tmp.name).unlink(missing_ok=True)
    return data


def members(archive, wanted):
    """Read only requested regular files. Never extract an archive onto disk."""
    result = {}
    with tarfile.open(fileobj=io.BytesIO(archive), mode="r:gz") as src:
        for item in src:
            if item.name not in wanted:
                continue
            require(
                item.name not in result and item.isfile(), f"Bad member {item.name}"
            )
            with src.extractfile(item) as stream:
                result[item.name] = verify(stream.read(), wanted[item.name], item.name)
    require(result.keys() == wanted.keys(), f"Missing {wanted.keys() - result.keys()}")
    return result
