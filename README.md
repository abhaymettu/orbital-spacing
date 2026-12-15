# Orbital spacing

Do neighboring gaps in a planetary system resemble each other because of **where they fall in the sequence**?

Shuffle the observed gaps within each uninterrupted run in [Muresan et al. (2024), Figure 8](https://doi.org/10.1051/0004-6361/202451353). The correlation between adjacent log period ratios is **0.295** in the plot and averages **0.299** over 50,000 shuffles. The positive correlation survives even when the order is random.

A gap is the orbital period of one planet divided by that of its inner neighbor. Each run keeps its own gaps. A system can still have unusually similar spacings. This check asks whether the *order* adds anything once those spacings are known.

![The observed correlation of 0.2951 falls near the center of the distribution from 50,000 within-run permutations. Its mean is 0.2985.](figures/shuffle.png)

[Read the seven-page note](Note.pdf) · [Check the statistics](METHODS.md)

## Reproduce it

Python 3.10 or later, standard library only. The first run downloads the [submitted figure files](https://arxiv.org/src/2410.23399v1) from arXiv and verifies their SHA-256 hashes.

```sh
git clone https://github.com/abhaymettu/orbital-spacing.git
cd orbital-spacing
python3 reproduce.py
```

```text
331 marks | 218 runs | 81 informative for ranks
Log Pearson r = 0.2951 | shuffle mean = 0.2985
Central 95% of shuffles = [0.2557, 0.3408]
Rank distance = 286 | expected = 296 | exact p = 0.178663
PASS
```

One point compares two consecutive period ratios. When a run continues, the second ratio reappears as the first ratio of the next point. [The code](spacing.py) finds those links in the vector graphics and checks each run against the wider plot. It needs no star names.

A run of three planets has only two gaps. Reversing them leaves the distance between their ranks unchanged. That leaves 81 runs for the [exact order test](evidence/quick.json). Small ordering effects and other physical patterns remain possible.

## Compare the catalogues

```sh
python3 reproduce.py --compare
Rscript --vanilla figures.R
```

The first command adds [Weiss et al. (2018), Table 1](https://doi.org/10.3847/1538-3881/aa9ff6) and the [inferred planet identities](evidence/host-map.csv). The optional base R step rebuilds the charts and resamples whole stars, giving a star the same weight in both panels.

The two samples share 90 stars. On the **129 identical planet triples**, the correlations are **0.42655 and 0.42638**. The [full panels](figures/figure8-as-plotted.png) differ substantially in membership. [Requiring consecutive triples](figures/figure8-corrected.png) removes three comparisons from the earlier panel and none from the later one.

[Evidence tables](evidence/README.md) · [Full catalogue reconstruction](analysis/README.md) · [Sources](SOURCES.md) · [Reproduction guide](AGENTS.md) · [MIT license](LICENSE)
