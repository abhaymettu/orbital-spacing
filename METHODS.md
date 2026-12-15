# Does the order of the gaps matter?

For three planets in order of increasing orbital period, plot the ratio of the middle period to the first against the ratio of the last period to the middle one. In [the compact 2024 panel](https://doi.org/10.1051/0004-6361/202451353), both ratios have to be below four. We use the natural logarithm of each ratio. Changing the log base leaves the correlation unchanged.

The figure pools **331 overlapping comparisons across 217 stars**. A positive correlation might reflect unusually similar spacings at the same star, a tendency for similar spacings to occur next to one another, or both. These are different scientific claims.

## Hold the gaps fixed

Take a run of consecutive qualifying gaps. Keep all its values and randomly reorder them. Make the adjacent comparisons again, including the ones that share a gap. Repeat independently for each run, pooling the resulting comparisons into a single Pearson correlation per draw. A host with two runs keeps both. This reference holds the observed membership, gap distribution and end-to-end period span of every run fixed.

| Quantity | Result |
|---|---:|
| Observed log correlation | 0.29510 |
| Mean over 50,000 permutations | 0.29853 |
| Central 95% of permutations | 0.25565 to 0.34079 |
| Two-sided Monte Carlo p | 0.869 |
| Sum of absolute jumps in rank | 286, expected 296 |
| Two-sided exact rank p | 0.17866 |

[Standard-library output](evidence/quick.json) · [Independent implementation and other selections](evidence/order.json)

The range in the table describes permutations conditional on these runs. It is **not a confidence interval for a population correlation**. A two-sided simulation p doubles the smaller inclusive tail, using the observed statistic as an extra draw. We cap it at one.

### Why the correlation survives

Take a random edge from a random permutation, with runs weighted in proportion to their number of edges. If a run has *m* log gaps, mean *u* and population variance *v*, a pair of distinct positions is a sample without replacement. Both positions have mean *u* and variance *v*. Their covariance is −*v*/(*m* − 1). Pooling adds the variance of the run means. With weights proportional to *m* − 1,

$$
r_{\rm mixture} =
\frac{\operatorname{Var}_w(u)-\mathbb E_w[v/(m-1)]}
{\operatorname{Var}_w(u)+\mathbb E_w[v]}
=\frac{0.040552-0.019103}{0.072099}=0.29749.
$$

That is the correlation of one edge drawn from the mixture. The mean of the sample correlations differs a little because each permutation changes the two endpoints and hence the denominator of Pearson's statistic.

### An exact second test

Rank the gaps from smallest to largest within each run. Sum the absolute differences in rank between neighbors. Smaller totals indicate smoother sequences. A run of *m* distinct gaps has *m* − 1 steps, each with expected length (*m* + 1)/3 under random order. Two gaps always contribute one. Dropping 137 such constants gives the values above for the 81 informative runs.

[The short implementation](spacing.py) enumerates rank orders at each length and convolves integer counts across runs. [A separate calculation](analysis/panels/pathlaw.py) uses subsets and their final ranks. The exact p doubles the smaller inclusive tail and caps it at one. In a family of alternatives weighting orders by exp(θD), where D is the summed distance, the 95% interval for the reduction in expected distance is −1.45% to +8.20%. The interval is specific to this family. Ranks can miss differences in magnitude and effects that vary across systems.

### Change the question and the answer changes

If gaps are drawn **across stars**, a typical system no longer gets to keep its own spacing scale. A reconstruction of the [2018 transit sensitivity exercise](analysis/panels/detect.py) recovers 504 of 554 eligible swaps. Drawing gaps independently across hosts, redrawing an inner period and applying a 1,071-day window and signal-to-noise threshold of 10 gives a mean log correlation close to zero. None of 10,000 trials reaches the observed 0.464 in the consecutive sample. In 91 complete detectable systems, instead hold the radii at their orbital ranks and each star's gaps fixed, allowing only detectable orders. Only one of the 91 loses any permutations. The observed 0.466 compares with a mean of 0.438 and two-sided p = 0.371.

Across 198 complete compact systems in the reconstructed 2024 list, mean log-gap variance is 0.0281. [Log-uniform interior periods at fixed endpoints](analysis/panels/span.py), with gap ratios bounded by 1.17 and 4, give 0.0731. [Reallocating gaps by multiplicity, orbital position and radius coverage](analysis/panels/pairing.py) gives 0.0385. On the 100 complete systems outside the earlier catalogue the empirical comparison weakens to 0.0353 against 0.0409 (p = 0.067, Holm-adjusted p = 0.135). The geometric and empirical controls preserve different features. Neither models the full discovery process or orbital stability. A failure to reject random order cannot establish exchangeability or disprove a spacing pattern.

## Recover runs before assigning names

The submitted vector figures encode the successive translations of a scatter symbol. [Read the clip rectangle and accumulate the translations](spacing.py), accounting for the outer axis limit of 4.2 on the compact plot. Link a point's second log ratio to another point's first if the distance is below 10⁻⁹. Search all possible links. The largest accepted error is below 4.6 × 10⁻¹² and the nearest rejected link is above 1.6 × 10⁻⁶. No forks, merges or cycles occur. The links agree with drawing order. Every one of the 413 broader points satisfying both cuts matches a compact point in order. There are 331 such matches. [Journal graphics](analysis/panels/reconstruct.py) have lower precision, so the extended procedure also checks multiplicity.

The broader panel has 141 links and 272 runs. The compact panel has 113 links and 218 runs, belonging to 217 distinct broader chains. One eight-planet system, identified as Kepler-90, splits at a ratio of 4.134 into runs of three and five planets. A run with *k* comparisons uses *k* + 1 pairs and *k* + 2 planets. Thus 331 comparisons touch **549 distinct adjacent pairs and 767 planets**, versus 548 and 765 in the caption. These totals count only the endpoints used in the plotted comparisons. All 331 points remain.

## Reconstruct the earlier panel

Group the [2018 table](SOURCES.md) by KOI host and sort each group by period. Adjacent period ratios match the published column to 4.5 × 10⁻¹¹. Retain the innermost row (stored ratio zero) and rows with ratio below four. Keep groups with at least three rows. Use the retained ratios without recomputing them. Iterating by pair rank and then host [reproduces all 165 marks](analysis/kepler/point_check.py) in drawing order, as well as 373 rows on 104 stars. This identifies a compatible calculation. The original plotting code is unknown.

Three comparisons join disjoint pairs across a gap excluded by the cut. The intervening ratios are 6.851 on Kepler-90, 4.480 on Kepler-82 and 6.738 on Kepler-62. Four denominator planets used in the plot are absent from the 373 retained rows, while one retained row is unused. Thus 376 distinct planets enter the original plot. [Require consecutive triples instead](figures/figure8-corrected.png) and 162 comparisons remain, covering 265 pairs and 368 planets on 103 stars. The log correlation increases from 0.4597 to 0.4641.

## Match planets, then resample stars

The overlap is a check on **what the two samples compare**. It does not test whether the order of gaps is special. [Assign hosts by whole period sequences](analysis/panels/catalogue.py) and require the same three ordered planet IDs for a common triple. A nearest-point match alone produced five false matches near resonances in an early check. The [assignment table](evidence/host-map.csv) records the proposed IDs by one-based mark. A question mark denotes an unmapped planet in a shared system. The short comparison consumes these assignments, while the extended analysis reconstructs them from source records.

| Sample | Earlier → later points | Difference in log Pearson r, later minus earlier | Star bootstrap 95% interval |
|---|---:|---:|---:|
| Original panels | 165 → 331 | −0.1646 | −0.305 to −0.018 |
| Consecutive triples | 162 → 331 | −0.1690 | −0.310 to −0.023 |
| The 90 shared stars | 144 → 139 | −0.0638 | −0.148 to +0.014 |
| The 129 common triples on 87 stars | 129 → 129 | −0.00018 | −0.00063 to +0.00002 |

[Unrounded contrasts](evidence/contrasts.csv) · [Figure](figures/shared-stars.png) · [Independent R calculation](paired.R)

Each bootstrap draw samples stars with replacement from the union, using identical weights on the two sides. This retains overlapping triples. There are 231 distinct stars in the full comparison. Use 50,000 draws and percentile intervals. Recompute midranks in each rank resample. Clustering assumes independent stars and does not remove selection bias. The [analytic check](analysis/panels/inference.py) sums influence contributions within each star, then differences those sums before estimating variance. Here pairing reduces the standard error from 0.094 to 0.073. Whole-star deletion gives 0.074. The log contrast has a Wald p of 0.023. The raw Pearson contrast gives 0.064. The scale matters.

## Scope of the statistical correction

Log Pearson reproduces the rounded labels on both sides of Figure 8. The conventional independent-point test uses *t* = *r* √((*n* − 2)/(1 − *r*²)) with *n* − 2 degrees of freedom. Applied to the plotted values, it gives **5.25 × 10⁻¹⁰** on the earlier side and **4.48 × 10⁻⁸** on the later side. Both printed upper bounds hold. The conventional p is smaller on the earlier side even at the rounding limits 0.455 and 0.305. Using raw Pearson on both sides or Spearman on both sides leaves that ordering intact.

The later sample provides greater precision. A claim of greater significance understood as a smaller conventional p would reverse the comparison. Overlapping observations violate the independent-point model, so those p-values reconstruct a labeling convention. The test of a difference uses shared stars above. Neither comparison implies a temporal change in planetary dynamics.

## What is known about the parent catalogue

The paper describes confirmed systems as of 28 June 2024 with at least three planets around a single star. It gives no deterministic rule for choosing among all period solutions. Eight direct reconstructions with modern archive rows failed to reproduce the sample. The [extended analysis](analysis/README.md) progressively relaxes the historical lookup. With release dates and exact observed multiplicity, 262 of 272 wider runs match. Allowing subsets gives 264. Including three historical planet records, references published by the cutoff but archived later, and two period limits as compatible values recovers 272 within 0.00003 log units. The limits at HD 191939 f and TOI-4010 e do not supply a measured gap to a retained compact triple.

An additional [histogram check](analysis/panels/parent.py) uses 864 cells by multiplicity and bin. Ten unseen three-planet stars and four external periods at visible stars complete one compatible 282-star, 991-planet reconstruction. [Many period selections fit](analysis/panels/rangecheck.py). Current discovery-method tags do not reproduce every reported total. The anonymous ordering result is independent of the choice of historical list.

This is an exploratory reanalysis. The initial suspicion that the compact 2024 plot would fail the wider-plot membership check was wrong. The order tests, sample splits and sensitivity checks use overlapping data. Their correction families are documented in the code and tables. The work makes no claim of a new planet, a formation mechanism or a complete survey model.
