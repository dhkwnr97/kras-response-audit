# Version 4 blueprint and implementation map

Version 4 refines the design. Version 1.0 identifies the first executable release. The original [protocol](../../STUDY_PROTOCOL.md) and schedule provide historical context. The [amendment](01_PROTOCOL.md) defines the primary calculation. The [follow-up](02_FOLLOWUP.md) records the decision made after observing the primary result.

## Execution order

| Phase | Entry point and output | Acceptance criterion and observed status |
| --- | --- | --- |
| 0. Identity | audit.py, inventory.py, verify_secondary.py | 42 design rows, 63 files and 16 secondary assets verified. Six design-only samples never enter the benchmark. |
| 1. Cell QC | discovery.py produces qc.csv and expression profiles | All annotated barcodes map once within each library. H2122 has no usable 24 h contrast. SW1573 has limited coverage. |
| 2. Freeze | discovery.py produces edges.csv, rankings.csv and lock.json | Save both rankings before opening S2. Record the H358 and SW1573 profiles. Keep the first-run hash record under docs/v4. |
| 3. Screen | benchmark.py produces screen.csv, rho.csv, result.json and marker.json | Check direction, evaluate the common universe, record the adoption decision and hash the marker. Both feasibility gates passed. The adoption gate failed. |
| 4. Transfer | followup.py produces bulk.csv and followup.json | The two-arm signature failed the minimum gene count. The exploratory transcript analysis matched all 24 columns. |
| 5. Context | followup.py produces models.csv, tissue.csv and recovery.csv | Keep 11 individual models and independent recovery evidence descriptive. Do not infer specificity from basal fitness. |
| 6. Independent checks | sql_audit.py and report.py | Cross-check ranks and contrasts in SQL. Compare the replay with data/reference.json. Review the public figure and private diagnostics. |
| 7. Delivery | package_demo.py | Extract the ZIP in a temporary directory and run the CLI and notebook code without third-party packages. Hosted execution and redistribution review remain outstanding. |

## Statistical rationale

Use one pseudobulk vector per library. The 4,059 annotated H358 cells span four library conditions. They provide no replication of time within a model. No time-matched vehicle series separates time from exposure. Cell-level significance tests, imputed time points and artificial replicates would overstate precision. See [Squair et al.](https://doi.org/10.1038/s41467-021-25960-2).

For each TF, let x be the signed weight vector and y the late log-expression change across the same measured genes. The ordinary least squares slope with an intercept is the centered dot product divided by the centered sum of squares of x. Standardization gives the slope t statistic below, where r is the Pearson correlation and n is the number of genes.

$$
t = r \sqrt{\frac{n-2}{1-r^2}}
$$

A gene with zero weight contributes to the background. The signed statistic accommodates both increased activator targets and decreased repressor targets. Shared regulation violates a naive independent-gene interpretation. We use the statistic for ordering only. The implementation is checked against SciPy linear regression and follows the [ULM formulation](https://decoupler.scverse.org/en/latest/api/generated/decoupler.mt.ulm.html). It does not require fitting a neural network.

The comparison fixes a common denominator and a follow-up budget. Precision is the fraction of screened sensitizers among the first k. The paired difference counts gained hits minus lost hits divided by k. Overlap prevents an independent two-proportion interpretation. The matched draws preserve the activity list's crossed baseline and target-count strata. They cannot establish superiority to the other ranking. Vehicle fitness and basal essentiality are distinct checks. Vehicle fitness is a growth proxy. No independent proliferation phenotype was available.

A four-cell factorial model gives interpretable state and exposure contrasts with eight residual degrees of freedom per line. Without documented independent resistance derivations, retain descriptive contrasts. The single-transcript analysis is a post-screen question. No genome-wide edgeR model or FDR inference is reported. Five positive labels in one screen and four observation times per line do not support evaluating a tuned classifier or a time-series foundation model. A future extension should lock a new screen, new models and an external endpoint before fitting additional predictors.

## Rebuilding and storage

- Run pipeline.py from a Python 3.13 environment with the pinned dependencies. Each stage is a separate process. For partial reruns after a verified discovery run, use benchmark.py, followup.py, sql_audit.py, report.py and package_demo.py in that order.
- The two narrow caches use Zstandard-compressed Parquet. Their keys include input bytes and parser source. The stored Parquet hash is checked on every reuse. Set KRA_REBUILD=1 after changing the environment. Full inventory verification remains an independent step.
- The original ranking and marker digests are retained for comparison. Generated files may differ across platforms in line endings or floating-point serialization. Compare ranked identifiers and decision counts before interpreting a byte mismatch. The run hashes are local evidence, not independent preregistration.
- Preserve all failed checks. A new hypothesis requires a separately labeled analysis and a new validation source.
