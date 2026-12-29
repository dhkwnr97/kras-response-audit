# External evaluation | Interim results

**Latest update.** Read the [public extension](PUBLIC_RESULTS.md) and [input manifest](PUBLIC_INPUTS.csv) for the additional EPIC screen, MAGeCK2 rerun, regional checks and conditional pathway results. The original tables below remain unchanged.

Run validation.py and then ijms.py from the repository root after the original discovery run. See PROTOCOL.md and IJMS.md for the decision rules. The inputs are [GSE240110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240110), [GSE240111](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240111) and [Table S1](https://doi.org/10.3390/ijms272310902). Tables S2 through S6 were retained for provenance. The primary analysis uses 12 RNA samples and 12 of the 36 CRISPR samples, including four baseline samples.

| Screen | Model | Drug | TFs | RNA rho | Activity rho | RNA hits at 20 | Activity hits at 20 |
|---|---|---|---:|---:|---:|---:|---:|
| GEO | H2030 | Adagrasib | 214 | 0.035 | -0.021 | 0 | 2 |
| GEO | H2122 | Adagrasib | 201 | -0.118 | -0.027 | 0 | 0 |
| IJMS | H358 | Sotorasib | 192 | -0.093 | -0.042 | 1 | 0 |
| IJMS | H358 | Adagrasib | 192 | -0.011 | -0.035 | 1 | 0 |
| IJMS | H2122 | Sotorasib | 203 | 0.024 | 0.104 | 1 | 1 |
| IJMS | H2122 | Adagrasib | 203 | 0.158 | 0.054 | 4 | 4 |

The primary endpoint does not support a consistent activity advantage. TP73 and YBX1 were among the 20 highest activity scores in H2030 and in the lower five percent of screen effects. Only one hit remained in the reranked list after removing common essentials. The tail is a descriptive percentile, not a significance test. The RNA contrasts and screening endpoints differ from those in version 1.0.

The H2122 adagrasib screens had a Spearman correlation of -0.379 across 201 shared regulators. Do not pool these screens. The GEO metric is a median guide response. IJMS uses a difference between transformed RRA scores, with positive selection pointing toward resistance. Verify replicate agreement, basal fitness and score construction before interpreting individual genes. No model was tuned. This interim analysis preceded the MAGeCK2 rerun and did not test differential expression.

## Diagnostic follow-up

The [Phase 05 audit](PHASE05.md) reconciles the GEO readout with the published MAGeCK summaries and quantifies the opposing basal fitness gradients. The [external review](REVIEW.md) covers rank stability, all four retained candidates and release limits. Use the [run manifest](HRA022251.csv) to identify the controlled H2122 data needed for a harmonized contrast.
