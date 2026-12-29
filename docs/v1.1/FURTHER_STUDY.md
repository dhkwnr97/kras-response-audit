# Further study

These proposals follow the v1.1 results. They are prospective and do not amend the original benchmark.

## Can score construction explain the H2122 disagreement?

Obtain an independently generated, replicated H2122 adagrasib dataset with baseline, vehicle and treatment counts. A direct test of the original discrepancy also requires authorized H3 guide counts or an equivalent release from the authors. Another dataset can test generalization but cannot reconstruct that missing contrast.

Before examining outcomes, freeze sample identities, library coordinates, control assignments, sign conventions and a common gene universe. Investigate the atypical baseline sample described in the [fitness audit](PHASE05.md). Report depth, guide representation, control separation and replicate agreement. Exclude a sample only under a documented quality rule.

On identical counts, compare direct drug versus vehicle effects with differences between separately transformed scores. Change one factor at a time. Report the change in Spearman correlation on the same genes, the sign of each candidate and leave-one-replicate-out stability. Estimate uncertainty from independent biological replicates where available. Distinct library pools and guide resamples cannot estimate biological replication.

If agreement improves only with the direct contrast, score construction becomes a plausible contributor. If disagreement persists, examine exposure duration, population doublings and model provenance. These observations alone cannot separate all causes.

## Does regional depletion matter?

Keep the uncorrected analysis as the reference. Verify genome builds and guide locations before applying CRISPRcleanR to eligible knockout counts. Compare corrected and original estimates against independent copy-number annotations where available. Check whether correction suppresses known essential controls. A regional mask alone cannot establish a copy-number artifact.

## What would reopen a candidate?

Retain TP73, YBX1, FOSL1 and NKX2-1 as a fixed family. Before a new screen, specify the expected direction, a minimum effect of interest and the replicate count required to detect it. Require a consistent direction in two independent, matched experiments, adequate guide support and an effect meeting the prespecified minimum with multiplicity control across the family. Report missing evidence separately from a failed test. Repeat the assessment after fitness adjustment. A method-dependent sign reversal keeps the candidate on hold.

For a predictive marker, freeze the baseline assay and scoring rule before evaluating a held-out panel. Test the treatment-by-marker interaction with a vehicle comparator. Separate basal growth, acute response and recovery after withdrawal. A reproducible genetic interaction would justify a mechanistic study, without establishing clinical utility.

## Can mitochondrial findings replicate?

Prespecify GO:0032543 and the Hallmark oxidative phosphorylation set in a new cohort. Keep the gene universe, matching strata and permutation procedure fixed. Compare the two null models using the same multiplicity family to isolate the influence of matching. Assess pathway direction separately by model and use replicate-level uncertainty. The v1.1 observations motivated these tests and cannot serve as their independent confirmation.
