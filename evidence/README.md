# Reading the evidence

[The note](../Note.pdf) gives the argument. [Methods](../METHODS.md) define the observations, reference distributions and uncertainty. The tables give the results before rounding. All mark numbers start at one.

## Order and overlap

- [Quick result](quick.json) comes from `python3 reproduce.py --compare`. The order test runs first, without the planet assignments. [Extended results](order.json) include the exact tails, a reversal control, the mean absolute log difference and analyses that reapply the cut after shuffling. `W` denotes the 2018 sample, `P` the 2024 period sample. `drawn` uses the published points. `triples` enforces consecutiveness. `complete4` requires all gaps below four. `uncut` in the 2024 analysis depends on an inferred catalogue. The radius and mass samples have different coverage.
- [The crosswalk](host-map.csv) assigns each right-hand mark to a host and three ordered planets. KIC is the Kepler Input Catalog identifier where available. The KOI column gives the proposed earlier identifiers on shared hosts. Blank and unknown identifiers never establish a match. Regenerate the earlier sample and the matched mark numbers in `build/left.csv` and `build/join.csv`.
- [Contrasts](contrasts.csv) are signed later minus earlier. The intervals resample the union of stars with the same weights on both sides. The p column is the two-sided Wald comparison. The first two rows concern the pooled samples. The last two condition on overlap.

## How much depends on selection?

- [Discovery and coverage subsets](selection.csv) use different indicators for measured transits, transit discovery and radius availability. The [cutoff grid](cutoff_sensitivity.csv) shows dependence on the largest allowed ratio and on how a star contributes. [Tail counts](tail.csv) distinguish two large ratios in succession from an inclusive correlation below a cutoff.
- [Gap allocations](allocation_totals.csv) let a star receive other stars' gaps, either in any slot or preserving orbital position. [Outer-gap exchanges](swap_totals.csv) compare matched stars under alternative span restrictions. These controls address how similar a system's gaps are. The fixed-gap test instead asks whether their sequence is unusual.
- [Size exclusions](threshold.csv), [alternative transformations and cuts](size_rival.csv) and [within-star versus between-star analyses](size_components.csv) address Figure 10. Removing 21 small pairs weakens the log correlation from 0.171 to 0.121. The nominal p is 0.0051, below 0.05 but above a two-sided three-sigma threshold. With an extra ratio cut or a different scale, the qualitative verdict can change. The retained within-star correlation is −0.028.

These are overlapping sensitivity analyses. Corrections for multiple tests refer to the families defined in each calculation. No global significance level is claimed across the entire project.

## Independent checks and limits

Separate calculations recovered the earlier points from the machine-readable table and both PDFs, the later samples from the vector figures, and the size and mass memberships from the graphics. A proximity-only match failed on near-resonant systems. Whole sequences and identifiers resolved the disagreement. Python and R recompute the key statistics by different routes. Model agents assisted in calculation and independent checks. There has been no journal peer review.

The [extended replay](../analysis/README.md) reconstructs the crosswalk and aggregate results. The public files contain our inferences and derived statistics. Retrieve the measurements from the [original providers](../SOURCES.md).
