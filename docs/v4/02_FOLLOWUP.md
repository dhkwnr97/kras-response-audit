# Follow-up logged after the screen

The FOSL1 program failed its repressed-arm minimum. The locked score is undefined. Do not replace the missing arm or select a second TF. Before reading bulk outcomes, specify the following exploratory analyses of FOSL1 RNA alone.

- Match the bulk count columns to all 24 GEO records. Within each line, estimate size factors by taking the median ratio to the geometric mean of genes positive in all 12 samples. Center factors to geometric mean one. Use log2(normalized count + 1). The four cell means in the factorial design give the DMSO state difference and the interaction, defined as the exposure change in resistant cells minus the change in parental cells. Preserve all replicates. No inference on resistance origins.
- Report default baseline expression, Chronos effect and primary PRISM log fold change per matched model. Do not fit a predictor. Summarize primary LUAD expression by participant and GTEx by tissue separately. Check for a sequence identifier in the ChEMBL FASTA. Lack of a match is inconclusive.
- Extract the three observations per time point in the source workbook and average before normalization. The unlabeled extra cells are excluded. Do not assume these are independent experiments or subtract an inferred blank. Retain a private audit trail.
- Report the full sign-specific marker failure even if an exploratory analysis is favorable.
