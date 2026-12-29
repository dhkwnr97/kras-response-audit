# KRAS Response Audit

**Does transcription factor activity identify more genetic sensitizers to KRAS G12C inhibition than RNA expression alone?** In H358 lung cancer cells, the activity ranking recovered one sensitizer among the top 20. The RNA ranking recovered two. After excluding common essential genes and reranking, both recovered one.

**Decision for v1.1.0** / Retain RNA as the reference ranking. Keep all four candidates on hold. Independent screens disagreed even for the same cell line and inhibitor, and the mitochondrial pathway findings did not survive a stricter sensitivity analysis.

[Open the benchmark in Colab](https://colab.research.google.com/github/dhkwnr97/kras-response-audit/blob/v1.1.0/Walkthrough.ipynb) | [Explore the external audit in Colab](https://colab.research.google.com/github/dhkwnr97/kras-response-audit/blob/v1.1.0/External_review.ipynb) | [Download the offline companion](https://doi.org/10.5281/zenodo.25733670)

## 1. Formulate the hypothesis

A regulator can change activity without a corresponding change in its own RNA. We used a signed CollecTRI network to infer activity from target expression in a single-cell time course. We froze both rankings before scoring them against a separate ARS-1620 CRISPR interference screen. Five of 192 eligible regulators met the sensitizer definition. With so few positives, a one-hit difference offers little evidence of superiority.

![Recovery at fixed budgets and positions of the five sensitizers](data/comparison.png)

[Original protocol](STUDY_PROTOCOL.md) | [Methods](docs/v4/00_IMPLEMENTATION.md) | [Benchmark results](docs/v4/03_RESULTS.md)

## 2. Check independent evidence

We evaluated the rankings in additional models and asked whether the screens themselves agreed. Each row below compares two studies within one cell line. Spearman correlations measure agreement in gene ranks. The studies used different libraries and scoring procedures.

| Cell line | Comparison | Shared genes | Rank correlation |
|---|---|---:|---:|
| H2122 | Adagrasib in both studies | 17,160 | -0.335 |
| H23 | Adagrasib vs. KRASG12Ci1 | 17,054 | +0.177 |
| HCC44 | Adagrasib vs. KRASG12Ci1 | 17,051 | +0.247 |

The H2122 comparison combines a count-derived effect with a published difference in transformed scores. The other two comparisons use public guide counts on both sides. EPIC pools cover different genes and cannot serve as biological replicates. The compound mapping is inferred, and HCC44 dose labels conflict. Pooling these results would obscure the differences in what was measured.

## 3. Investigate disagreement

- **Scoring.** MAGeCK2 reproduced published log fold change ranks closely across four TKOv3 screens (0.996 to 0.998). Rescoring that side left the H2122 inversion intact. The H3 guide counts were unavailable.
- **Basal fitness.** Among 15,861 H2122 genes with Chronos scores, the correlation changed from -0.335 to -0.166 after centering ranks within fitness deciles. This describes an association. It cannot assign causality to fitness or score construction.
- **Pathways.** The initial analysis flagged mitochondrial translation and oxidative phosphorylation. After matching on fitness decile and common essentiality, neither passed correction (both q = 0.106). No gap passed a 5% false discovery rate across 2,494 tests. This post hoc analysis also changed the null distribution and test family.

[External benchmark](docs/v1.1/RESULTS.md) | [Fitness decomposition](docs/v1.1/PHASE05.md) | [Screen and pathway results](docs/v1.1/PUBLIC_RESULTS.md)

## 4. Decide what to advance

| Candidate | Reason for holding the candidate |
|---|---|
| TP73 and FOSL1 | The H23 effect changed sign when the scoring method changed. |
| YBX1 | The effect changed sign between studies in both H23 and HCC44. |
| NKX2-1 | The effect changed sign between studies in HCC44. |

None passed the negative-selection FDR threshold in the four MAGeCK2 reruns. A screen hit alone would still require separate evidence for a predictive biomarker. The [further study plan](docs/v1.1/FURTHER_STUDY.md) specifies what would change these decisions.

## Reproduce the audit

For a quick review, select **Runtime > Run all** in either notebook. The first uses synthetic counts and observed aggregate hit positions. The second recomputes the fitness decomposition and multiple-testing correction from summaries. The following commands run offline with standard Python.

```sh
python replay.py data/synthetic.json
python review_release.py
python -m unittest test_audit test_replay
```

For a full rebuild, follow the [source and execution guide](DELIVERY.md). The repository contains analysis code and aggregate outputs. Obtain upstream measurements separately under their original terms. Cite the [original sources](SOURCES.md), [external studies](docs/v1.1/PHASE05.md) and [additional inputs](docs/v1.1/PUBLIC_INPUTS.csv) when reusing the analysis.
