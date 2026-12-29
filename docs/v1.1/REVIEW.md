# External evidence review after Phase 05

The [screen audit](PHASE05.md) supports separate reporting. These checks are retrospective sensitivity analyses. They do not amend the [locked benchmark](PROTOCOL.md) or the [cross-drug protocol](IJMS.md).

## Phase 06 | Check the published effect estimates

We joined the original authors' MAGeCK negative-selection log fold changes (LFCs) to every regulator in the two locked GEO evaluations. The outcome here is negative LFC, so higher values indicate greater depletion. We also counted genes with negative LFC and a reported negative-selection false discovery rate (FDR) at or below 0.05. This retrospective diagnostic uses the workbook's correction across the original screen. The primary relative tail remains unchanged.

| Model | Ranking | Original rho | Author rho | Top 20 in original tail | Top 20 at FDR threshold |
|---|---|---:|---:|---:|---:|
| H2030 | RNA | 0.035 | 0.033 | 0 | 0 |
| H2030 | Activity | −0.021 | −0.021 | 2 | 0 |
| H2122 | RNA | −0.118 | −0.118 | 0 | 0 |
| H2122 | Activity | −0.027 | −0.032 | 0 | 1 |

Four of 214 H2030 and seven of 201 H2122 regulators met the FDR criterion. The sole H2122 activity top-20 overlap was CTCF, a common essential ranked 16th (FDR 0.041). It did not meet the original tail criterion. The two rules answer different questions. The author workbook checks scoring on existing measurements. It does not provide another independent screen. MAGeCK was not refitted and no gene-level differential expression test was made.

## Phase 07 | Check sensitivity to RNA sample choice

For each line, omit one of three vehicle libraries and one of three drug libraries in every combination. Keep the gene universe, network, eligible TFs, and screen labels fixed. Recalculate both scores on the remaining two libraries per arm. The full-sample reconstruction matches the saved values. The nine overlapping subsets measure sensitivity to sample choice. Their ranges are descriptive and cannot be interpreted as confidence intervals.

| Model | Ranking | Rho with full ranks | Top-20 overlap | Rho with depletion | Tail hits at 20 |
|---|---|---:|---:|---:|---:|
| H2030 | RNA | 0.985 to 0.992 | 18 to 20 | 0.016 to 0.052 | 0 to 1 |
| H2030 | Activity | 0.995 to 0.997 | 18 to 20 | −0.030 to −0.013 | 2 |
| H2122 | RNA | 0.976 to 0.988 | 17 to 19 | −0.136 to −0.083 | 0 |
| H2122 | Activity | 0.992 to 0.996 | 18 to 19 | −0.037 to −0.019 | 0 to 1 |

Stable RNA inputs do not ensure agreement with genetic perturbation. Neither ranking shows a consistent positive relationship with depletion across models. These tests cannot diagnose the screen-to-screen inversion because neither RNA ranking enters that correlation.

## Phase 08 | Four candidates retained for review

| Gene | Observed evidence | Decision |
|---|---|---|
| TP73 | H2030 activity ranks 3–7 in all nine subsets. Both paired GEO effects are negative, but the published FDR is 0.612. H2122 lacks a matched TF rank. H358 shows opposite IJMS differences across drugs. | Retain as an H2030 hypothesis. A missing rank is not a negative observation. |
| YBX1 | H2030 activity ranks 13–18, with FDR 0.501. H2122 GEO LFC is −1.324 (FDR 0.061). IJMS drug and vehicle scores of −0.333 and −2.580 give a difference of +2.246. | Flag basal fitness. The positive difference does not meet the authors' additional drug-score criterion for resistance. |
| FOSL1 | H358 ARS-1620 CRISPRi effect is −0.658. The H358 IJMS knockout differences are +0.110 with adagrasib and −0.084 with sotorasib. H2030 activity ranks 9–14, with FDR 1.000. | Retain the discovery observation. Cross-drug evidence is weak and mixed. |
| NKX2-1 | H358 ARS-1620 CRISPRi effect is −0.527. Both H358 IJMS differences are positive. H2122 GEO LFC is +0.191 (FDR 1.000), whereas IJMS adagrasib gives −0.437. | Keep model, compound and knockdown versus knockout separate. Direction does not transfer consistently. |

The H358 measurements differ in perturbation modality and compound. Only signs are compared across scales. None of the four justifies a validated biomarker claim. Revisit all four together after the harmonized H3 contrast, including failed and missing results. Do not replace a failed candidate with a newly observed hit.

## Phase 09 | Release decision

Hold a harmonized replication claim. A descriptive release can report the observed discrepancy and the limits of the available data. Preserve the original version 1.0 demonstration. Keep restricted reads, paper workbooks, local measurement tables and model-level files out of the public archive. Recheck the demo, notebook, licensing and release manifest before distribution.

Outputs from `rank_review.py` are `author_review.csv`, `sample_omission.csv` and `candidate_ranks.csv` under `work/v1.1/review/`. Related tables under `work/v1.1/phase05/` include `candidates.csv`, `examples.csv` and `h358_review.csv`. H358 and H2122 IJMS columns in candidates.csv repeat across the two GEO model rows and must not be counted twice.
