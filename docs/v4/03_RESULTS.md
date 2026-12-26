# H358 evidence review

## Decision

Keep RNA change as the default ranking for this assay. The activity ranking recovered one sensitizer among 20, compared with two for RNA. The single extra RNA hit disappeared on excluding common essentials. The data support neither a general RNA advantage nor a clinically actionable marker.

| Selection rule | Activity hits | RNA hits | Difference in precision |
| --- | ---: | ---: | ---: |
| First 10 | 0 | 0 | 0 pp |
| First 20 | 1 | 2 | -5 pp |
| First 50 | 2 | 2 | 0 pp |
| First 20 after excluding common essentials | 1 | 1 | 0 pp |
| First 20 after removing sign controls | 1 | 2 | -5 pp |

The 43,175 source pairs included 185 rows without references. Complete-case filtering retained 42,990. Removing self-links and AP1/NFKB complexes left 41,134 pairs with no conflicting duplicates. H358 contributed 12,794 measured genes and 192 eligible TFs. All 192 had a unique finite S2 value under exact symbol matching. Screen identifiers were not independently remapped through a historical alias database. SW1573 contributed 180 eligible TFs. H2122 had 2,954 raw barcodes at 24 h and no authors' cell annotations for that library. A high-UMI flag cannot certify a doublet. No independent doublet classifier was run.

Five of 192 TFs met the published directional cutoff (2.60%). The matched reference averaged 0.5612 hits among 20 and its central 95% range was 0 to 2. Rank correlations with negative differential phenotype were 0.060 for activity and -0.001 for RNA. The screen direction controls PTPN11 and SOS1 were both negative. Only PTPN11 crossed the cutoff. Neither control belonged to the TF universe, making that exclusion check uninformative.

### What changed at 20

| Nomination | Regulators |
| --- | --- |
| Shared | E2F2, MYBL2, E2F1, EZH2, FOXM1, TFDP1 |
| Activity only | NFYA, SMARCA1, KLF5, E2F3, TBP, NCOA3, FOXA1, NKX2-1, MYC, ZNF143, HR, TCF4, E2F4, CUX1 |
| RNA only | BRCA1, TP63, TFAP4, SRF, MYB, FOXA2, DNMT1, JDP2, TAF1, CEBPG, NRG1, FOSL1, ETV4, ZNF699 |

The six shared nominations included no hits. Activity uniquely recovered NKX2-1, close to the cutoff. RNA uniquely recovered FOSL1 and TFAP4. Both rankings missed CREBBP and CREB1 at 20. The latter was also close to the threshold. A follow-up screen should evaluate rank stability and continuous response before treating these five labels as ground truth.

## Evidence decisions

**FOSL1 | Retain as an exposure-specific hypothesis.** RNA ranked 15th and activity ranked 68th. The S2 differential phenotype was approximately -0.658, with a vehicle score of -0.161. The H358 late RNA change was +0.993 log units. Expression remained below baseline at 72 h. SW1573 showed the opposite late change (-0.810). The functional observation is specific to the H358 screen. A separate perturbation and baseline-fitness comparison would be needed to establish specificity. If the differential effect vanishes after accounting for baseline fitness, withdraw the nomination.

**TFAP4 | Hold.** RNA ranked 17th but activity ranked 129th. Its common-essential designation and negative vehicle phenotype weaken a selective interpretation. This is the sensitivity exclusion that eliminates the apparent RNA advantage.

**Marker | Failed eligibility.** Ten concordant activated genes were available, but only NQO1 and ITGAV met the repressed-arm criterion. Five are required per arm. No signature was transferred or reselected. In a separate exploratory analysis, resistant minus parental FOSL1 RNA under DMSO was +0.754 in LU65 and -0.551 in H358. The respective state-by-SR-4835 interactions were -0.152 and +0.003 log units. These opposing state directions argue against a shared single-transcript marker. SR-4835 is a separate exposure from sotorasib.

## Limits of external evidence

- The 11 complete lung models include eight LUAD models. Use the labeled local plot only. No predictive model, confidence interval or PRISM correlation was fitted.
- The 515 primary LUAD participants had median FOSL1 expression 6.7815 on the Xena scale. Twenty-eight normal tissue summaries included detectable lung expression. These sources have different processing and cannot establish a therapeutic window.
- The release 37 sequence scan found no P15407 header. Direct chemical evidence remains unresolved. No assay-level ChEMBL or scaffold assessment was completed.
- The independent withdrawal study yielded different early trajectories across conditions. It contains no FOSL1 perturbation. The private workbook analysis cannot establish that FOSL1 controls regrowth. The day 3 horizon is an early descriptive choice, not an estimated plateau.

For the next independent study, distinguish drug-specific sensitization from delayed recovery and require replication across models. Keep experimental outcomes separate from the discovery ranking.
