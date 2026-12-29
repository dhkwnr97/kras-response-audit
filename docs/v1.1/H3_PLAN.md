# H2122 acquisition and analysis plan

**Deferred.** Controlled reads are unavailable. The [public alternative](PUBLIC_RESULTS.md) tests other models and compounds. It cannot fulfill the same-model H3 comparison.

Use the [GSA-Human record](https://ngdc.cncb.ac.cn/gsa-human/browse/HRA022251) and [run manifest](HRA022251.csv). The workbook lists metadata. Controlled reads require [access approval](https://ngdc.cncb.ac.cn/gsa-human/request/HRA022251). Keep all controlled files outside public releases.

With ten rows per page in the Files table, select HRR3734313 on page 1 and HRR3734314 through HRR3734317 on page 2. Add HRR3734318 on page 2 and HRR3734319 on page 3 for sotorasib. Retain both mates per run. The primary set contains ten files totaling approximately 10.64 GB. The extended set contains fourteen files totaling approximately 15.42 GB. Check the experiment titles against the manifest if sorting changes.

## Analysis decisions before access

1. Verify checksums, sample identities, library annotations and read orientation. Count each fragment once. Distinguish paired-end sequencing from a matched experimental design. Use independent groups unless biological pairing is documented.
2. Preserve the original benchmark. For the new harmonized comparison, evaluate [MAGeCK2 0.4.0](https://pypi.org/project/mageck2/0.4.0/) on the available TKOv3 data first. Verify gene coverage, depletion direction, rank agreement, controls and discrepancies against the published MAGeCK summaries. Freeze software and parameters before using H3. If compatibility fails, use the same verified legacy implementation for both screens and document the failure.
3. Compare drug directly with vehicle using the same RRA implementation in each study. Keep LFC, selection direction and FDR separate. Reconstruct the two Day 0 contrasts separately with the original IJMS versions and transformation where documented. Check both arms against Table S1 before interpreting the difference. A single Day 0 sample cannot estimate baseline variability.
4. Report all four within-study and cross-study comparisons of direct and transformed scores on matched genes and TFs. Repeat the Chronos partition. Use [DrugZ](https://github.com/hart-lab/drugz) only for a secondary direct-contrast check. Do not select a method by which gives the highest agreement.
5. Inspect spatial clustering of guide effects along chromosomes and copy-number evidence before a CRISPRcleanR sensitivity analysis. Keep the uncorrected results. Avoid pooling guide efficiencies across H3 and TKOv3. Use MLE only for identifiable covariates. Retain Chronos as an external fitness measure.
