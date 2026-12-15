#set document(title: "What survives shuffling the orbital gaps?", date: none)
#let ink=rgb("#142a3c")
#let blue=rgb("#005e92")
#let gray=rgb("#455d6f")
#let border=rgb("#c5d5df")
#let pale=rgb("#edf4f8")
#set page(paper:"us-letter", margin:(x:0.78in,top:0.82in,bottom:0.78in),
 header:context [#set text(size:8.4pt,fill:gray,font:"Libertinus Serif")
 #smallcaps[Orbital spacing #h(8pt) / #h(8pt) Independent reanalysis] #h(1fr) 15 December 2026 #v(3pt)#line(length:100%,stroke:0.5pt+border)],
 footer:context [#line(length:100%,stroke:0.5pt+border)#v(2pt)#set text(size:8.5pt,fill:gray); Orbital spacing   /   Methods and replication #h(1fr) #counter(page).display() #h(2pt) / #h(2pt) #counter(page).final().at(0)])
#set text(font:"Libertinus Serif",size:11.2pt,fill:ink)
#set par(leading:.62em,spacing:.75em,justify:false)
#show link: set text(fill:blue)
#let tag(body)=block(above:0pt,below:6pt)[#text(size:10pt,weight:"bold",fill:blue)[#body]]
#let title(body)=block(above:0pt,below:8pt)[#text(size:24pt,weight:"bold")[#body]]
#let head(body)=block(above:11pt,below:4pt)[#text(size:13.8pt,weight:"bold",fill:blue)[#body]]
#let caption(body)=block(above:5pt,below:6pt)[#set text(size:9.5pt,fill:gray);#set par(leading:.45em);#body]
#let note(body)=block(width:100%,fill:pale,inset:10pt,above:8pt,below:9pt)[#set text(size:11.1pt);#body]
#let chart(f)=image("figures/"+f+".png",width:100%)
#let gap=[$G_j = P_(j+1) / P_j$]
#let m=[#link("https://doi.org/10.1051/0004-6361/202451353")[Muresan et al. (2024)]]
#let w=[#link("https://doi.org/10.3847/1538-3881/aa9ff6")[Weiss et al. (2018)]]
#let hdr(..body)=table.header(..body)
#tag[Research note   /   Planetary systems]
#title[What survives shuffling the orbital gaps?]
#text(size:12.5pt,fill:gray)[A reanalysis of the two samples in #m, Figure 8]
#v(4pt)
#note[*Keep each run’s period ratios and change only their order.* The pooled correlation between neighboring log ratios is .295 in the published sample. Over 50,000 random rearrangements it averages .299.]
#image("figures/shuffle.png", width:100%, alt:"The observed correlation of .2951 is near the center of a permutation distribution with mean .2985.")
#caption[The 331 plotted comparisons form 218 uninterrupted runs. Each shuffle keeps every run’s period span, gaps and number of comparisons. The central 95% of the resulting correlations ranges from .256 to .341. This range describes random orders of the observed gaps.]
#head[What this experiment can distinguish]
A gap is the outer planet’s orbital period divided by the inner planet’s. Planets with periods of 4, 6 and 12 days give one point at (1.5, 2). Here both gaps must be below four.

A system can contain planets with unusually similar spacings. Even if those spacings are randomly ordered, the gaps around one star share a characteristic scale. Combining many stars in a single plot can then produce a positive correlation. Its presence alone says little about which gaps go next to each other.
#head[What the second sample adds]
The 2024 sample roughly doubles the number of comparisons in #w. The published graphics and measurements allow a point-by-point reconstruction. Some stars and even entire planet triples recur. Matching them checks which observations changed when the sample grew.
#pagebreak()
#tag[Comparing the published coefficients]
#title[The larger sample gives greater precision]
#text(size:13pt,fill:gray)[Reconstructing Figure 8 in #m from the original charts, planetary periods and catalogue identities]
#v(4pt)
#note[*The later plot contains twice as many points and a weaker positive association.* The usual independent-point test gives p = 5.25 × 10⁻¹⁰ on the left and 4.48 × 10⁻⁸ on the right. The second value is about 85 times larger. Both printed upper bounds are correct. Neither bound orders the two actual p-values.]
#chart("figure8-as-plotted")
#caption[*Figure 1.* A reconstruction of the published comparison. Each inner and outer pair contributes the ratio of its longer to shorter orbital period. Three earlier points cross excluded gaps. Filled points identify identical ordered triples around the same star. Both axes are logarithmic.]
#head[The comparison can be checked from the printed coefficients]
For Pearson correlation $r$ with $n$ independent points, the usual test statistic is $t=r sqrt((n-2)/(1-r^2))$. Even the least favourable coefficients that round to .46 and .30 give at most $8.27 times 10^(-10)$ at left and at least $1.48 times 10^(-8)$ at right. Using Spearman correlations on both panels gives the same ordering. The larger panel gives a narrower interval for its coefficient. No test of either coefficient against zero establishes a difference between the two.
#pagebreak()
#tag[01   /   Reconstructing the sample]
#title[Count runs before counting planets]
Order the observed periods at a star. Write each gap as #gap. A consecutive triple gives $(G_j,G_(j+1))$. Keep the triple if both ratios are below four. Dropping a large gap before pairing the retained ratios can join two pairs that share no planet.
#chart("figure8-corrected")
#caption[*Figure 2.* Applying the same consecutive-triple definition on both sides removes three earlier points. The 2024 panel already passes that test against every eligible mark in its broader Figure 7. The samples contain 103 and 217 stars respectively.]
#head[Three exceptions on the left]
The earlier planet table and the original figure identify crossings of ratios 6.851 on Kepler-90, 4.480 on Kepler-82 and 6.738 on Kepler-62. The 373 retained rows can be reproduced by filtering the stored ratio column. The plotted pairs actually touch 376 distinct planets. Enforcing consecutiveness leaves 368 planets, 265 pairs and 162 triples. The correlation increases slightly.
#head[One split on the right]
The eight observed planets of Kepler-90 in 2024 form two runs, of three and five planets, separated by a ratio of 4.134. The 331 plotted triples form 218 runs on 217 stars. Each run of $k$ triples uses $k+1$ pairs and $k+2$ planets. The totals are therefore *549 pairs and 767 planets*, one more pair and two more planets than the caption states. This is a count correction. All 331 comparisons remain.
#pagebreak()
#tag[02   /   Estimation with overlapping stars]
#title[Which observations are new?]
A triple can overlap its neighbour by two planets. Most of the earlier stars recur. We match stars by catalogue identifiers and triples by all three ordered planet IDs. Then we resample the union of the stars, retaining each star’s triples together and using identical weights on the two sides.
#chart("shared-stars")
#caption[*Figure 3.* The estimated difference is negative on the log scale for both the original and the consecutive-triple samples. Restricting the original charts to shared hosts gives a less certain difference. Matching the exact triples removes almost all of it.]
#head[The shared observations change very little]
The two published panels have 90 stars in common. Of the 331 later triples, 129 occur on both sides, ten are new comparisons on shared stars and 192 come from additional stars. The shared triples give log correlations .42655 and .42638. Both Spearman correlations are .44837.
#head[Pairing sharpens this comparison]
The covariance of the two estimated correlations is positive. Accounting for overlapping stars reduces the linearized standard error of their difference from .094 to .073. The log-scale difference has Wald p = .023. Raw-scale Pearson gives p = .064 for its difference. The result is sensitive to the estimand. It cannot identify a physical change across the two epochs.
#pagebreak()
#tag[03   /   Testing a physical interpretation]
#title[A spacing scale and a spacing sequence]
#note[*The observed correlation survives scrambling the order of the gaps within each system.* This is compatible with a real tendency for a star to host planets with similar spacings. The similarity of a set of gaps and the ordering of that set ask different questions.]
#head[Condition on the observed spacings]
A second implementation gives mean pooled log correlation .299 and central 95% range .257 to .341 in a separate 50,000 draws. The observed .295 is close to the centre. A separate exact test ranks gaps within each run and sums absolute steps between adjacent ranks. Only 81 runs can distinguish different orders. The observed sum is 286 versus expectation 296, two-sided p = .179.
#v(3pt)
#table(columns:(1.95fr, .6fr,.6fr,.65fr,.72fr,.62fr),align:(left,right,right,right,right,right),inset:6pt,stroke:(x:none,y:.45pt+border),fill:(_,j)=>if j==0 {pale},
 hdr([*Sample*],[*Stars*],[*Points*],[*Log r*],[*Shuffle*],[*Rank p*]),
 [2018 consecutive],[103],[162],[.464],[.435],[.211],
 [2024 below 4],[217],[331],[.295],[.299],[.179],
 [2024 additional stars],[127],[192],[.247],[.257],[.493],
 [2024 below 25],[272],[413],[.306],[.274],[.252],
 [2024 unrestricted fit],[282],[427],[.200],[.196],[.325])
#caption[Shuffle is the mean correlation after rearrangement. Rank p tests the order of within-run ranks. The unrestricted fit depends on an inferred catalogue. No row is an independent repeat of the next.]
#head[Let a star receive different gaps]
Among 198 complete compact systems, the mean within-star variance of log gaps is .0281. Uniform log-period interiors with the observed endpoints and bounded gaps predict .0731. An empirical shuffle preserving multiplicity, radius coverage and orbital slot predicts .0385. Thus the observed gaps look unusually alike under both references. On 100 systems outside the entire earlier catalogue, the empirical comparison gives .0353 against .0409, p = .067, Holm-adjusted p = .135.
#head[Separate survey coverage from local order]
A reimplementation of the earlier detection experiment draws ratios across systems and applies a signal threshold and an observing window. None of 10,000 trials reached .464. A shuffle that keeps each star’s gaps and admits only detectable orders gives p = .371 on 91 complete detectable systems. These controls remove different sources of resemblance. Neither accounts for the full planet discovery process.
#head[Limits of extrapolation]
The 121 transit-discovery triples on stars outside the earlier catalogue give r = .085 with a host-based interval from −.098 to .269. The 156 on earlier stars give .420. Across six exploratory contrasts, adjusted p for this difference is .043 by influence scores and .053 by deleting stars. Independent confirmation needs a new survey sample with a specified detection model.
#pagebreak()
#tag[04   /   A related claim in the same paper]
#title[What survives a size exclusion?]
The abstract, §4 and the first author’s #link("https://research.chalmers.se/publication/554197/file/554197_Fulltext.pdf")[2026 thesis, page 92], describe disappearance of a size association after excluding small pairs. Removing pairs with mean radius below one Earth radius reduces the log correlation from .171 to .121.
#chart("size-and-spacing")
#caption[*Figure 4.* The full set has 554 pairs around 225 stars. Removing 21 pairs leaves 533 on 221 stars. Centering within stars tests whether a larger pair tends to have a wider gap relative to another pair in the same system.]
#head[What a stricter threshold would explain]
After exclusion, the conventional two-sided p is .00514. With the additional pairwise ratio limit of four it is .0384, or .0547 using a host-based variance. Both nominal results fall short of a three-sigma threshold. That higher bar would explain the wording, although the 2024 paper gives no explicit rule. The later thesis uses .05 as a conventional threshold. A physical importance threshold would need separate justification.
#head[The association is mainly between stars]
For the 533 retained pairs the coefficient .1211 equals a contribution of .1294 from host means and −.0083 from deviations around them. Shared stellar-radius errors and survey selection are possible contributors. The within-star interval allows effects of either sign.
#pagebreak()
#tag[05   /   Implications and limits]
#title[How to describe the comparison]
#head[Proposed replacement for the comparative statement]
#note[The larger catalogue also shows a positive association between adjacent period ratios in this sample. The estimated correlation on log ratios is weaker and its interval narrower. The two catalogues overlap substantially. On 129 ordered planet triples present in both samples, the estimated correlations are almost identical.]
#head[What can be settled without the original files]
The printed r and n values determine the conventional p ordering. The published vectors verify exact nesting of the compact panel and the extra run. At a limit of 2.5, 230 points yield r = .346, above the .306 at 25. A claim about the maximum needs the actual grid examined. An inclusive correlation also gives little evidence about very large gaps in succession. In the reconstructed sample, no host has two gaps of at least 25 to rearrange.
#head[What still depends on historical data]
Period sequences, aliases and published histogram bins support a compatible 282-star, 991-planet catalogue. The implied sample before either cut depends on references and historical planet statuses. Many choices of unplotted periods reproduce the same bins. Current discovery-method labels differ from the paper's totals. This historical reconstruction is useful for accounting. It cannot replace the original manifest or establish survey completeness.
#head[Scope of inference]
The analyses use the same observations repeatedly. The order test conditions on each observed set of gaps. The overlap check uses reconstructed identities. Neither estimates intrinsic orbital dynamics. The original historical catalogue, exact test definitions and a survey selection model would be needed to distinguish several possible interpretations. The point counts refer only to planets in the plotted comparisons.
#head[Primary sources]
#w, AJ 155, 48. Figures 7, 11 and 12, Table 1 and §4. #link("https://content.cld.iop.org/journals/1538-3881/155/1/48/revision1/ajaa9ff6t1_mrt.txt")[Machine-readable table.] #linebreak()
#m, A&A 692, A122. Figures 6–12, §§2–4. #link("https://arxiv.org/src/2410.23399v1")[Submitted source] and #link("https://research.chalmers.se/publication/544300/file/544300_Fulltext.pdf")[journal copy]. #linebreak()
#link("https://exoplanetarchive.ipac.caltech.edu/")[NASA Exoplanet Archive], planetary solutions and Kepler identifiers. #link("https://arxiv.org/abs/1908.05833")[Weiss & Petigura (2020)], selection effects. #link("https://doi.org/10.3847/1538-3881/abb01b")[Jiang et al. (2020)], compactness.
#caption[Reproduce from #link("https://github.com/abhaymettu/orbital-spacing")[the code and evidence on GitHub]. Independent numerical checks used Python and R. Model agents assisted the reconstruction and verification. This analysis has not undergone journal peer review.]
