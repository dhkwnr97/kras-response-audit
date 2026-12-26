# Does transcription factor activity improve target selection?

Design v3 �� Retrospective study protocol �� 26 December 2026

## 1. Decision and scope

A laboratory can follow up a limited number of regulators. Given a budget of 20 transcription factors (TFs), does a ranking based on their downstream expression programs retrieve more genetic sensitizers than a ranking based on the TFs' own RNA changes? The primary comparison uses H358 cells and ARS-1620 in both studies. The perturbation assay was performed by a different group.

Two secondary decisions follow. Which response program can be measured in an acquired-resistant model? What additional evidence would be needed to claim that suppressing a regulator delays regrowth? A shared model name supports a comparison across studies. It does not establish that the same cells were measured.

The thresholds below are engineering and research choices for this project. Freeze them and the reasons for any amendments before inspecting the corresponding outcomes. Consult [the source register](SOURCES.md) for access and exclusions.

## 2. Lock two competing rankings

1. Check sparse count integrity, barcode uniqueness within each library, gene identifiers and the sample map. Report cells, counts, detected genes, mitochondrial fraction, doublet flags and excluded fractions by sample. Predefine QC flags before viewing the screen. Inspect unusually high RNA content separately to avoid deleting a state of interest. RNA abundance cannot establish ploidy.
2. Sum raw counts by library. Form log2(CPM + 1) profiles after library-size normalization and retain genes with CPM of at least 1 in at least two of the four H358 libraries. The primary vector is the 72 h profile minus the 24 h profile. This measures late change under continued exposure. Baseline and 4 h help distinguish transient suppression, rebound and continued induction. A rise alone does not prove rebound or regrowth.
3. Use a locked human signed network. Drop ambiguous identifiers, self-edges, unresolved complexes and edges with conflicting signs. For each TF, require a detected transcript and at least 20 distinct measured targets. Record the number lost at each step.
4. **Expression comparator.** Rank eligible TFs by their own 72 h minus 24 h log expression change, in descending order.
5. **Network method.** For each TF, regress the gene-change vector on its signed target weights with an intercept. Set non-target weights to zero and use the slope t statistic from [decoupler ULM](https://decoupler.scverse.org/en/latest/api/generated/decoupler.mt.ulm.html) as a directional score. Rank in descending order. Genes share regulatory inputs, so this statistic is a ranking device and its model-based p-value cannot establish a treatment effect.
6. Resolve ties by stable gene ID. Save both complete rankings, the list of eligible TFs, data hashes and the protocol commit before loading the functional results. Flag known literature controls separately. Repeat the locked calculation in H2122 and SW1573 to describe model specificity. Do not use these lines to select the best H358 settings.

Each model and time point has one listed library. Report effect sizes and trajectories. No cell-level treatment test, cell-wise bootstrap confidence interval or artificial splitting of libraries can supply biological replication. No time-matched vehicle course is available. See [Squair et al.](https://doi.org/10.1038/s41467-021-25960-2).

## 3. Evaluate genetic sensitization

**Outcome.** Use the H358 sensitivity phenotype from Lou et al., Data file S2. Check that negative scores indicate greater depletion under ARS-1620 than vehicle. Prespecify a sensitizer as a published gene-level differential score strictly below ?0.5, following the negative direction of the study's hit definition. Distinguish the drug contrast from growth under vehicle. Check two documented examples to detect sign errors before opening any comparison output.

**Denominator.** Intersect both rankings with all unambiguously mapped TFs with a finite screen value. Retain exactly the same universe for both methods. Do not use the published hit list alone. Report unmeasured candidates, unmapped genes and conflicting mappings. Use the authors' gene summary. Never select the most favorable transcript after seeing the results.

**Primary measure.** Count sensitizers among the first 20 of each ranking, divide each count by 20 and report the paired difference in percentage points. One extra hit is five percentage points. Show the shared, gained and lost nominations by name. Report the universe hit rate and the direction of the continuous phenotype alongside the binary result. If fewer than 100 TFs or fewer than five hits remain, switch to a descriptive analysis and record the reason. These minimums are feasibility rules, not a power calculation.

**Challenge the result.** Repeat at budgets of 10 and 50. Remove common essentials and then documented controls in separate sensitivity analyses. Report associations with basal expression, regulon size and proliferation. Compare with 10,000 random sets matched to network nominees by baseline-expression and regulon-size tertiles, sampling without replacement within the same eligible universe. Use seed 20261226 and report the reference distribution. It is a descriptive check against a matched random set, not a test of superiority over the expression ranking.

**Adoption rule.** Keep the network method as the preferred ranking only if it retrieves at least two additional hits at 20 and its advantage remains positive after removing common essentials. Otherwise retain the expression baseline and explain the trade-off. This is a practical threshold for one screen. It does not demonstrate generalization. Report any advantage that disappears when literature controls are removed. A negative result is a completed comparison.

**Blocked access.** Verify S2 during week 1 without using outcomes for tuning. If S2 cannot be obtained, evaluate whether S1 permits a documented reconstruction with sign and control checks. Do not silently substitute basal DepMap dependency or the confounded kinome study. If neither file supports the comparison, stop this benchmark and label all remaining claims exploratory.

## 4. Test a marker separately

Before inspecting bulk expression, select the highest-ranked positive-activity TF among the preferred method's top 20 that sensitizes H358 and is not commonly essential. If none qualifies, report a failed target nomination. The highest positive activity program may still be evaluated as a marker, explicitly separated from target status.

- Freeze up to ten activated and ten repressed target genes from that regulon. Within each sign, select the genes with the largest concordant signed changes in the discovery contrast. Require at least five genes on each side. Use stable IDs to resolve ties. Do not optimize in the bulk data.
- Calculate the mean within-sample percentile rank of the activated genes minus the corresponding mean for repressed genes, using a shared gene background. Require at least 80% coverage of each arm in every evaluation dataset. Publish the fixed gene lists and missingness.
- **Primary transfer question.** In GSE288707, compare resistant and parental LU65 cells under DMSO. LU65 is a new model, with a different inhibitor history. H358 in this dataset is a same-model comparison. Report all six values per model, the difference in means and direction. Distinguish biological replicates from independent origins of resistance. Describe a consistent signal as a candidate state marker. A contradictory or absent signal limits transfer.
- **Mechanistic follow-up.** Fit a separate edgeR quasi-likelihood model within each cell line using raw bulk counts, low-expression filtering, TMM normalization and a state-by-exposure interaction. Check full rank, residual degrees of freedom, dispersion and sample quality. Fit a batch term only when documented and estimable. Report the resistant-minus-parental contrast under vehicle and the difference between the SR-4835 effects in resistant and parental cells. Control the Benjamini?Hochberg false discovery rate within each prespecified model and contrast. The interaction concerns SR-4835. It cannot measure the effect of a sotorasib rechallenge.
- **Optional baseline association.** Link one pretreatment profile per DepMap model to the exact sotorasib PRISM primary endpoint using stable model and compound IDs. Keep KRAS G12C lung models separate. Higher log fold change means greater relative viability. Test the prespecified expectation that a higher baseline score tracks greater viability. With at least 20 unique complete models, report Spearman correlation, a model-level bootstrap interval and leave-one-model-out sensitivity. With fewer models, show labeled points only. Do not pool other genotypes to inflate sample size.

A state marker, a pretreatment response association and a clinically predictive biomarker are three different claims. The last requires treatment-comparative patient evidence beyond this project.

## 5. Separate recovery from short-term sensitivity

Reconstruct the withdrawal and continued-exposure trajectories from Furukawa et al., Supplementary Data 1, Fig. 1g. Verify the model and drug labels first. For each supported comparison, normalize each curve to its own day 0 if the source has not already done so. Use the final common observation before a recorded plateau. Report the difference in normalized cell number between withdrawal and continued exposure at that time. Do not extrapolate after confluence. Show the raw series and the selected horizon.

An individual well is a technical unit. Use independent experiment IDs for inference only when explicitly available. If the workbook supplies summary means, report descriptive contrasts. Never pair these curves with unrelated cells, RNA measurements or candidate-specific perturbations. The recovery plot establishes the phenotype to measure next. It cannot validate a nominated TF's effect on recovery.

## 6. Decide what to test

| Evidence | Interpretation | Decision |
|---|---|---|
| Positive activity, sensitizing differential screen and no broad essentiality warning | Candidate dependency during exposure | Advance for an orthogonal test. Mark transfer separately. |
| State program transfers but the perturbation is neutral or unavailable | Candidate marker with insufficient functional support | Retain the marker and hold the target. |
| Opposite perturbation direction or major vehicle growth loss | Counterevidence or general fitness concern | Reject the proposed inhibition direction or request a specificity test. |
| No assay coverage | Unknown | Request evidence. Never encode absence as zero activity. |

For a maximum of two candidates, record the TF, direct genetic evidence, marker genes, LU65 transfer, baseline fitness, normal-tissue expression, direct chemical evidence, contradictory observations and a falsifier. Include one rejected example when available.

For chemical evidence, prioritize direct human single-protein assays with a clear target assignment. Separate Ki, Kd and IC50, exact and censored values, and binding and cellular assays. Deduplicate parent structures and count distinct scaffolds with RDKit. Show comparable off-target measurements where available. A pathway inhibitor does not establish direct TF tractability. TCGA expression adds tumor context. GTEx expression flags tissues for review. Neither establishes a therapeutic window.

The next proposed experiment compares control and target perturbation, each with vehicle and inhibitor, in the nominated model and a contrasting model. Evaluate early viability and recovery following withdrawal separately. Include an independent perturbation and a rescue control where feasible. Compare recovery from equal viable starting populations and record the total surviving burden separately. If recovery is unchanged after accounting for baseline fitness and starting cell number, reject the specific regrowth hypothesis even if the acute assay was positive.
