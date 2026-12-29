# Public screen comparison and functional follow-up

**Decision.** Retain the original benchmark. The public extension supports a descriptive assessment of heterogeneity. It cannot identify the separate causal effects of scoring, library and exposure. The controlled H3 reads remain unavailable. No biomarker is nominated.

## Independent screen and metadata audit

The [Prahallad study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10722132/) describes a genome-wide screen using the tool compound KRASG12Ci1 and SHP099. Its title and summary also discuss JDQ443 and TNO155. Those names should not be assigned to the screening counts. [GSE246804](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246804) is a separate experiment from [GSE240110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240110). Only H23 and HCC44 overlap. Neither the compound nor the library matches the H2122 experiment.

We used biospecimen, pool, agent, dose pattern and DMSO control identifiers in the deposited tables. FVH342 matches the KRAS inhibitor by its 750 dose and reduction to 375 for H1373. LMD099 matches the SHP2 inhibitor by its dose of 10. This is an inferred mapping. We excluded LMD099 and combination rows. The [H23 sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7877297) has discordant title and characteristics. The [HCC44 protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM7877309) gives 0.75 micromolar for the KRAS inhibitor, but the table uses mg for HCC44 pools 2 and 3. The deposited collection time is 504 hours and the protocol describes harvest on day 22. No units were silently corrected. Interpret HCC44 with caution. Restricting to the nM-labeled first pool still gives a positive association (0.268, 5,797 genes).

We normalized each drug and DMSO library separately within each pool and calculated the median guide difference in log2(CPM + 1). We excluded repeated guide identifiers within each pool and genes appearing across multiple pools, required at least three guides and matched exact gene symbols. Each EPIC pool has a single treated sample and a single control. Pools cover different gene sets. They do not provide three biological replicates. No replicated EPIC FDR was estimated.

| Model | Shared genes | Recomputed EPIC vs authors | Across studies | Without common essentials | Chronos subset | Residual within deciles |
|---|---:|---:|---:|---:|---:|---:|
| H23 | 17,054 | 0.999 | 0.177 | 0.130 | 0.174 | 0.092 |
| HCC44 | 17,051 | 0.995 | 0.247 | 0.234 | 0.247 | 0.238 |

All six pool-specific comparisons were positive (0.153–0.268). The overall values were independently reproduced using DuckDB midranks. H23 shows stronger attenuation after fitness stratification than HCC44. The direction in these two comparisons does not explain the H2122 inversion by itself.

## Phase 05 and 06 | Regional bias and scoring

For 15,861 H2122 genes with Chronos values, we mapped the median guide coordinate and inspected standardized GEO depletion ranks centered within fitness deciles. Adjacent genes had Pearson r = 0.098 versus a mean of 0.039 after 999 within-chromosome permutations (one-sided empirical p = 0.001). Excluding 775 genes with extreme local medians among 15,401 full 21-gene windows changed the raw screen correlation from −0.335 to −0.331 and the residual correlation from −0.166 to −0.160. Regional clustering exists. The mask is a sensitivity analysis and cannot establish or remove copy-number effects.

[CRISPRcleanR](https://github.com/francescojm/CRISPRcleanR) was not run. No working Rscript was available and the H3 guide counts are inaccessible. A future correction must retain the uncorrected arm, check library coordinates and control assignment, and report how corrected counts affect the matched comparison. Applying regional correction to published gene-level H3 tRRA differences would not recover the original guide measurements.

We ran [MAGeCK2 0.4.0](https://pypi.org/project/mageck2/0.4.0/) on four GSE240110 models with two drug and two vehicle samples each. The Windows build of the C++ RRA helper crashed. The bundled Python RRA implementation ran successfully. The migration backend requires all guides to be marked as chosen, so zero-count guides were retained. We used median normalization, median gene LFC and unique sequence identifiers, without the benchmark's Day 0 representation filter. This is a separate scoring check. No EPIC or H3 count was substituted for a TKOv3 replicate.

| Model | Matched genes | LFC rho vs published | Negative FDR ≤ 0.05, published / rerun / shared | Cross-study rho before / after |
|---|---:|---:|---:|---:|
| H2122 | 18,024 | 0.998 | 713 / 711 / 706 | −0.335 / −0.335 |
| H23 | 18,024 | 0.998 | 297 / 293 / 293 | 0.177 / 0.179 |
| HCC44 | 18,024 | 0.997 | 17 / 17 / 17 | 0.247 / 0.246 |
| H2030 | 18,023 | 0.996 | 127 / 102 / 101 | Unavailable |

High global agreement does not guarantee identical significance calls, particularly in H2030. Only the GSE240110 side was rescored. The comparison does not resolve how the H3 transformation affects replication.

## Phase 07 | Functional analysis

The [analysis plan](PUBLIC_PLAN.md) distinguishes differences in relative depletion from the mean of the two screens. Positive values denote stronger depletion. We used standardized midranks centered by Chronos decile and recentered within each annotated universe. The matched backgrounds included 12,575 GO genes and 4,053 Hallmark genes. For each term we compared the mean with random sets of equal size and the same decile counts. The initial two-sided normal approximation uses the finite-population variance of the stratified mean. Benjamini–Hochberg correction covered 4,988 tests across 2,444 GO terms and 50 Hallmark sets, each tested for a gap and a mean.

Twenty-three GO terms and one Hallmark set passed q < 0.05 for the gap. Three GO terms and no Hallmark sets passed for the mean. An average cannot certify agreement. Many sets overlap and the gene-level null does not capture co-regulation or biological replicate uncertainty.

| Term | Matched genes | GEO depletion | H3 depletion | 48 h RNA rank | Common essentials |
|---|---:|---:|---:|---:|---:|
| Mitochondrial translation | 90 | +0.773 | −0.589 | −0.552 | 80 |
| Oxidative phosphorylation | 170 | +0.275 | −0.388 | −0.257 | 90 |

RNA values summarize ranked changes for 85 and 166 measured genes, respectively. They do not measure respiration or genetic sensitivity. H23 showed greater relative mitochondrial translation depletion in both studies. HCC44 showed weaker relative depletion in both, with a much larger magnitude in EPIC. The heatmap uses the full matched background for each model, so its values differ slightly from library-specific centering. These follow-ups were selected after inspecting the results. The [GENEVA study](https://www.nature.com/articles/s43018-026-01130-5) provides context on mitochondrial state and KRAS inhibition. Its reanalysis of the H358 CRISPRi data must not be counted as an independent replication.

### Conditional sensitivity analysis

No gap met q < 0.05 after matching both Chronos decile and common-essential status. This post hoc check shuffled the paired score difference within each joint stratum, kept gene sets fixed and used 199,999 permutations (seed 20261228). Two-sided empirical p-values include the observed draw. Benjamini–Hochberg adjustment spanned all 2,494 gap tests. An initial 19,999 permutations yielded no discoveries. The larger run increased tail resolution without changing that decision.

The mitochondrial translation gap fell from 1.362 to 0.469 (empirical p = 0.000425, q = 0.106). The oxidative phosphorylation gap fell from 0.662 to 0.343 (p = 0.000275, q = 0.106). The smallest adjusted value was 0.0561. Treat both mitochondrial patterns as exploratory. The sensitivity check changed the matching scheme, null calibration and multiplicity family. A change in q cannot be assigned to essentiality alone. Neither null represents independent experiments.

## Phase 08 | Candidate review

In the original median-guide analysis, TP73 and FOSL1 both showed negative effects in H23 and HCC44 across both studies. Their H23 effects changed sign with MAGeCK2. YBX1 changed sign between studies in both models. NKX2-1 changed sign between studies in HCC44. None of the four reached a negative-selection FDR of 0.05 in any MAGeCK2 rerun. H2122 YBX1 was closest at 0.0598. Signed CollecTRI target summaries also differed across the two H2122 screens for TP73 and FOSL1. They characterize target sets and cannot validate the regulators themselves.

## Reproduction and inputs

Start after [Phase 05](PHASE05.md). Keep the original data outside the Git repository. Download both compressed tables from the [GEO directory](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246804/suppl/) to the GSE246804 subfolder of `../data/validation/v1.1/`. Save the two [Enrichr libraries](https://maayanlab.cloud/Enrichr/#libraries) as UTF-8 tab-separated GMT files with LF endings and one final newline in the sibling Enrichr folder. Use [MSigDB Hallmark 2020](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=MSigDB_Hallmark_2020) and [GO Biological Process 2025](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=GO_Biological_Process_2025). The locally saved text files were retrieved as tab-delimited text and checked against the displayed library sizes. See the input manifest for exact filenames and hashes.

Run the following scripts in order. The last command needs statsmodels and MAGeCK2 0.4.0. For the local source-tree option, place the verified source tarball and its extracted directory in work/tools/. The Python RRA backend requires no compiled helper for these tests. The project environment has not been independently rebuilt.

```sh
uv run python public_extension.py
uv run python epic_review.py
uv run python pathway_followup.py
uv run python mageck_bridge.py
uv run python -m unittest
```

Outputs are under `work/v1.1/public/`. Inspect epic_qc.csv, cross_study.csv, regional.json, mageck2.csv, functional.parquet, conditional.csv, network.csv, four_genes.csv and pathways.png. All raw and continuous gene measurements remain outside the public demonstration.
