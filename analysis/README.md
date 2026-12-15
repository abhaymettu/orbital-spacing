# Extended reproduction

This path checks the proposed star and planet identities against archive measurements, verifies the journal graphics, rebuilds the two parent samples and tests how far the interpretation travels. The [smaller experiment](../README.md) needs neither these packages nor access to the current NASA tables.

## Run

Use a POSIX shell with Bash, Python 3.12–3.14, base R and Poppler's `pdftoppm` for PNG output. From the repository root on Linux or macOS, with the chosen Python on your path, run

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install --require-hashes --only-binary=:all: -r analysis/requirements.txt
bash analysis/reproduce.sh
```

The script runs sequentially and uses one thread for numerical libraries. It prints the versions in use. [Package pins](requirements.txt) list compatible wheels by SHA-256. If no wheel is available for a platform, run the [standard-library check](../README.md) or choose a supported Python. No administrator privileges or API keys are needed. For separate interpreters set `ANALYSIS_PYTHON` (NumPy and SciPy), `PDF_PYTHON` (pypdf) and `IMAGE_PYTHON` (Pillow) explicitly. Keep Python assertions enabled.

The first run fetches publications, four NASA tables and historical orbital references. [Inputs](inputs.py) are verified before analysis. A successful run reports `Core checks passed.`, `7264 fields checked, including all 331 host assignments` and `EXTENDED REPLAY PASS`. Regenerate from the verified cache with `bash analysis/reproduce.sh --offline`.

The data come from evolving services. [queries.json](queries.json) records the exact queries, counts and digests for the 15 December 2026 retrieval. Table checks ignore ordering while retaining repeated rows. They cover the header and each complete row. The journal host generates a dated cover, so the check covers 57 decoded article and embedded graphic streams after the cover. Only the relevant measurements and reference metadata from three changing archive pages are cached. See [sources and attribution](../SOURCES.md).

If a remote source changes, the extended run stops at verification. Keep the failing URL and digest. A previously verified copy can be restored to the paths below. Use a separate checkout to investigate a new vintage. Editing checksums to match fresh files would change the experiment.

## Read the results

| Question | Code | Output under `analysis/` |
|---|---|---|
| Which 2018 points were actually drawn? | [Sort the table](kepler/cks.py), [check two PDFs](kepler/point_check.py) | `kepler/results/` |
| Can the later plot be built from its wider version? | [Journal marks](chains/nesting.py), [source marks](panels/sourcepoints.py), [run links](panels/graph.py) | `chains/results/` and `panels/results/direct.json` |
| Which stars and triples recur? | [Candidate fits](panels/catalogue.py), [alternative orders](panels/union.py), [identities](panels/overlap.py) | `panels/results/right.csv` and `join.csv` |
| What can the histograms identify? | [Catalogue reconstruction](panels/parent.py), [ranges](panels/rangecheck.py) | `panels/results/parent.json` and `range.json` |
| Does order add a signal? | [Conditional permutations](panels/arrange.py), [exact law](panels/pathlaw.py), [R check](panels/ordercheck.R) | `panels/results/arrange.json` |
| How do selection and detection matter? | [Independent sampling](panels/detect.py), [fixed spans](panels/span.py), [empirical comparisons](panels/pairing.py), [strata](panels/selection.py) | `panels/results/` |
| What changes after excluding small pairs? | [Size and mass](panels/downstream.py), [within stars](panels/residual.py), [alternative cuts](panels/context_check.py) | `panels/results/size_components.csv` and `threshold.csv` |

The three analysis directories use `raw/` for source downloads, `work/` for intermediates and `results/` for computed tables. The two small fixed sources are also cached under `build/inputs/` at the repository root. [Base R](verify_core.R) checks the sample counts, nominal tests, jackknife and decomposition. [compare_public.py](compare_public.py) then compares the reconstructed samples and derived tables against [published evidence](../evidence/). Four charts appear in `analysis/regenerated/`.

The two implementations use independent random streams. Their 50,000-shuffle means are 0.298528 and 0.298571. A small difference is expected. The rank law is exact in both implementations. The extended paired contrasts use journal coordinates. The short R check uses the machine-readable table and submitted vector positions.
