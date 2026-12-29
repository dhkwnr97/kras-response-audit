# Why the H2122 screens disagree

**Secondary research question.** How much of the disagreement between independent CRISPR drug-response screens can be attributed to basal fitness and differences in score construction?

This question was added after observing the discrepancy. The existing analysis measures associations. A harmonized reanalysis is needed to distinguish score construction from differences in experimental conditions. See the [download and analysis plan](H3_PLAN.md).

**Decision.** Keep the screens separate. The same cell line and compound produced opposite fitness gradients in two different readouts. The contrast definition and basal fitness together provide a quantitative explanation for much of the discrepancy. The remaining disagreement prevents a claim of transportability. Neither the rankings nor the hit rules were changed.

This retrospective analysis follows the [diagnostic plan](PHASE05_PLAN.md). Diagnostics and candidate follow-up are exploratory. All screen-to-screen comparisons use the reported effect direction. The ranking benchmark correlates priority with the *negative* effect instead.

## Evidence and provenance

| Feature | Mukhopadhyay et al. | IJMS 27, 10902 |
|---|---|---|
| Source | [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC10841254/), [GSE240110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240110) | [Methods 4.3 and Table S1](https://doi.org/10.3390/ijms272310902) |
| Screen | TKOv3 knockout, approximately 500 cells per guide initially | H3 knockout, 200 to 300 transduced cells per guide initially |
| H2122 exposure | Adagrasib at twice the line-specific IC50, eight population doublings | Adagrasib at 0.15 micromolar, approximately four weeks |
| Data available here | Two vehicle, two drug and two Day 0 count files, plus the authors' MAGeCK summaries | Two reported biological replicates, with only aggregate gene scores available locally |
| Contrast | Median guide log response for drug versus vehicle, with Day 0 used for representation | Separate transformed RRA scores for each endpoint versus Day 0, followed by drug minus vehicle |
| Interpretation | Negative indicates depletion relative to vehicle | Positive indicates relative enrichment. The authors also require a positive drug score above their threshold to call resistance. |

The GEO study is PMID 37729426. The JDQ443 paper is unrelated to this accession. The [RNA series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240111) supplies the 48-hour rankings, not the knockout readout. Use the genome-wide H3 table rather than the separate druggable library in IJMS section 4.8. Doses cannot be ordered without comparable potency measurements. Equal time and equal population doublings need not yield equal opportunities for depletion.

## 1. Does the local pipeline invert the effect?

The new author workbook was downloaded from the supplementary material on the PMC article page. The analysis reads the negative-selection LFC and FDR fields, rejects ambiguous or nontext gene names, and checks the original sample hashes. Twenty-six workbook rows per model were excluded before matching. No Excel date was converted back to a guessed symbol.

| Model | Matched genes | Local vs author LFC | Vehicle pair | Drug pair | Day 0 pair | Gene differences | Disjoint halves |
|---|---:|---:|---:|---:|---:|---:|---:|
| H2030 | 17,532 | 0.990 | 0.994 | 0.993 | 0.993 | 0.836 | 0.246 |
| H2122 | 17,591 | 0.996 | 0.953 | 0.962 | 0.839 | 0.874 | 0.402 |
| H23 | 17,596 | 0.996 | 0.987 | 0.982 | 0.997 | 0.936 | 0.394 |
| HCC44 | 17,593 | 0.994 | 0.975 | 0.981 | 0.978 | 0.777 | 0.170 |

All values are Spearman correlations. The three pair columns use all guide abundances. Gene differences compare the two drug-minus-vehicle contrasts, pairing by replicate suffix. Crossed pairing gives 0.871 in H2122. Disjoint halves use two different guides per replicate for genes with exactly four eligible guides in one seeded split. This changes both guide coverage and guide identity. It highlights uncertainty in gene-level transfer across libraries, without estimating a pure library effect. The published estimates use the same experiment and verify implementation only.

In 17,160 matched H2122 genes, the local and published effects correlate with IJMS at −0.335 and −0.336. In 201 shared transcription factors (TFs), both give −0.379. All four endpoint pairings give −0.333 to −0.331 genome-wide. Guide means give −0.342. A simple local sign error or one endpoint replicate is unlikely to account for the disagreement.

**Sample flag.** GSM7681633 and GSM7681634 have median log2(CPM + 1) gaps of −0.354 and −1.366 between common-essential and other guides. The two vehicle gaps are −0.360 and −0.355, compared with −1.637 and −1.638 under drug. The unusual second baseline warrants a sample-sheet check. It does not establish a swap. Retaining the original matched universe and recomputing guide eligibility with no baseline filter, the first baseline only or the second only gives −0.335, −0.335 and −0.331, respectively. These checks cannot rule out upstream sample attribution problems.

## 2. Where does the inverse correlation arise?

Let X denote the GEO effect, A the IJMS drug score, V the vehicle score and D = A − V. A transformed enrichment statistic is nonlinear. Subtracting two such statistics need not reproduce a direct fold change. Even a common Day 0 cannot generally cancel after separate transformations.

| Matched set | X vs A | X vs V | X vs D | D vs V | D vs A |
|---|---:|---:|---:|---:|---:|
| All 17,160 genes | 0.283 | 0.392 | −0.335 | −0.824 | −0.011 |
| 201 TFs | 0.392 | 0.468 | −0.379 | −0.902 | −0.245 |

These are rank correlations. For an exact additive check, use the original scales and divide both covariance terms by the same standard deviations.

$$
r(X,D) = \frac{\operatorname{Cov}(X,A)}{s_X s_D} - \frac{\operatorname{Cov}(X,V)}{s_X s_D}
= 0.226 - 0.733 = -0.507.
$$

The vehicle score has twice the standard deviation of the drug score (0.816 versus 0.404). The subtracted covariance outweighs the positive drug covariance. The strong negative association of D with V is partly mathematical because V appears in D. It cannot prove a vehicle artifact. In 1,945 common essentials the median GEO effect is −1.232, whereas IJMS median drug, vehicle and difference scores are −0.403, −1.443 and +0.995. Medians are calculated separately. A gene can deplete in both arms and still have a positive difference.

**Shared vehicle.** Both IJMS drugs use identical per-gene vehicle scores. Across 19,061 H2122 genes, drug scores correlate at 0.394 and differences at 0.660. In H358 the corresponding values are 0.587 and 0.559. The covariance of two differences includes a positive vehicle variance and two subtracted cross-covariances. The shared reference can alter agreement in either direction. The two comparisons cannot count as independent replications.

## 3. How much tracks basal fitness?

Removing common essentials weakens agreement in magnitude to −0.162 across 15,215 genes and −0.299 across 172 TFs. A binary filter misses graded fitness effects. The external DepMap 26Q3 Chronos profile for ACH-000311 provides a continuous check. On matched genes it correlates at +0.367 with GEO and −0.331 with IJMS. This profile is an untreated dependency proxy from another experiment.

Standardize pooled midranks X and D to unit population variance within each matched set. Partition their mean product into the covariance of the Chronos bin means and the mean within-bin covariance, weighting each bin by its size. The two terms add to Spearman's rho. Correlation after centering within bins uses a different denominator.

| Set | n | Original rho | Between deciles | Within deciles | Residual correlation | Residual with 20 bins |
|---|---:|---:|---:|---:|---:|---:|
| Genes | 15,861 | −0.335 | −0.203 | −0.132 | −0.166 | −0.161 |
| TFs | 200 | −0.381 | −0.233 | −0.148 | −0.199 | −0.196 |

Approximately 61% of the negative rank covariance lies between fitness deciles in both sets. This is a descriptive partition, not a causal percentage or explained variance. Fitness and score construction overlap and their contributions cannot be added. Residuals remain negative. Gene counts are not biological replicate counts.

## 4. What remains unresolved?

1. The strongest measured mechanism is the combination of a broad vehicle score distribution and opposite basal fitness gradients. Differences in cumulative growth under treatment could produce this pattern. The available tables cannot distinguish growth effects from scoring or guide-level biases.
2. Library design, representation and guide efficacy are plausible contributors. Different guide halves reproduce less well, although they also contain fewer guides. A shared sign at KEAP1 (GEO +0.398, IJMS +3.406) illustrates why a global sign flip would be misleading. This example was examined post hoc.
3. Verify sample provenance and arm-specific growth records before attributing residual differences to cell state, stock divergence or drug adaptation. No direct evidence here resolves those causes.

[Billmann et al.](https://pubmed.ncbi.nlm.nih.gov/37201508/) motivate separating differential reproducibility from count agreement. The [MAGeCKFlute vignette](https://github.com/WubingZhang/MAGeCKFlute/blob/master/vignettes/MAGeCKFlute.Rmd) discusses growth normalization for beta scores. That correction was not applied to transformed RRA values. [DrugZ](https://pmc.ncbi.nlm.nih.gov/articles/PMC6706933/) provides a separate direct-contrast sensitivity analysis once both count matrices are available.

## 5. Data required for a direct test

The [GSA-Human record](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA022251) lists controlled access under PRJCA079041 and HDAC001525. The [verified run list](HRA022251.csv) records both paired file sizes from public metadata on 2026-12-27. The minimum H2122 set comprises HRR3734313 through HRR3734317 (about 10.64 GB). Adding the two sotorasib runs brings the total to 15.42 GB. One Day 0 run is listed. Two mates do not constitute two biological replicates.

Use the [access request](https://ngdc.cncb.ac.cn/gsa-human/request/HRA022251) or obtain a permitted H3 guide-by-sample count matrix, guide mapping and sample sheet from the authors. No request was submitted. No controlled reads are included.

Before inspecting new results, fix the following comparisons. Reconstruct a direct vehicle contrast on both studies with the same normalization, identifiers, guide rules and replicate reporting. Recreate each arm versus Day 0 using documented tRRA settings and verify against Table S1. Compare direct versus transformed scores within each study, then compare the same metric across studies. If the direct contrasts converge while the transformed contrasts disagree, prioritize score construction. If comparable contrasts remain discordant, investigate coverage, growth records, batch and library effects. If either study fails replicate QC, leave replication unresolved. Preserve all estimates regardless of direction.

## Reproduction

After the original discovery run, use the repository root and the existing raw data layout. Place the PMC workbook at `../data/validation/v1.1/Mukhopadhyay/NIHMS1934261-supplement-2.xlsx`. Its SHA-256 is `94ea7af154e12e48c63be4327af2c179219bc59ee3e4329eaf9ed1219233bff2`. The source workbook, gene-level outputs and controlled data remain outside the public demonstration.

```sh
uv run python validation.py
uv run python ijms.py
uv run python heterogeneity.py
uv run python contrast_audit.py
uv run python rank_review.py
uv run python -m unittest
```

See `work/v1.1/phase05/` for the QC, sensitivity, decomposition, partition, shared-control and candidate tables, the matched Parquet file and diagnostics.png. The [candidate review](REVIEW.md) describes the separate outputs under `work/v1.1/review/`.
