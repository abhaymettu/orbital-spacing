# Reproducing orbital-spacing

Start with the question and expected output in [README.md](README.md). Run commands at the repository root. No account, token or write access to a remote repository is required.

## Smallest check

```sh
python3 -B -m unittest discover -s tests -v
python3 -B reproduce.py
python3 -B reproduce.py --compare
python3 -B reproduce.py --compare --offline
```

Python 3.10+ is sufficient. The offline unit tests compare exact counts with exhaustive small systems and the simulation with literal rearrangements. They also exercise corrupt caches, unsafe archive members and ambiguous chains. Each reproduction ends in `PASS`. Expect 331 points, 218 compact runs, rank distance 286 and 129 matches in the comparison.

- [sources.py](sources.py) verifies the arXiv source and CKS table even on cache hits. The first online run writes to `build/inputs/`. A missing or changed source fails closed. Restore the exact version from the [listed providers](SOURCES.md). Move a bad cache file aside before retrying. Check changed publications separately and keep the old hashes.
- [spacing.py](spacing.py) takes natural logs, matches the second coordinate to the next first coordinate and rejects ambiguous matches. Keep runs separate across excluded gaps. Keep each observed gap exactly once within a run during shuffling, including runs with just two gaps. The exact rank sum omits the constant from such runs.
- [compare.py](compare.py) uses one-based mark numbers and ordered planet identifiers. A blank match is meaningful. A similar point at a resonance is insufficient evidence of identity. Verify any assignment change with the extended analysis.
- `build/result.json` summarizes the most recent run. A plain run omits the comparison. Compare to [quick.json](evidence/quick.json) from `--compare`. The sorted draws, integer rank histogram and point-to-run assignments are under `build/`. Generated files from different modes may coexist. Use a clean checkout for release checks.

## Figures and extended analysis

```sh
Rscript --vanilla figures.R
```

Run after `--compare`. Base R writes `build/nominal.csv`, `build/contrasts.csv` and three PDFs in `build/figures/`. Poppler's `pdftoppm` adds PNGs. [paired.R](paired.R) checks four paired contrasts against [the reference intervals](evidence/contrasts.csv) with an independent random stream.

Follow [analysis/README.md](analysis/README.md) for the optional archive queries, the size plot, all historical checks and their dependencies. Changes to the extended analysis need its full replay. Never commit downloaded PDFs, source archives, raw tables or environments. Keep changes to the reference evidence explicit and explain any numerical differences. The source publications retain their own terms.

## Research note

The source is [Note.typ](Note.typ). With Typst 0.15.1 and the tracked figures, run `typst compile --root . Note.typ build/Note.pdf` after the small check. Inspect the seven pages, labels and links. The rendered [note](Note.pdf) is checked in so reading it needs no toolchain. Keep the shuffle question first, use the matched triple result as a sample check, and distinguish the plotted counts from the original catalogue.
