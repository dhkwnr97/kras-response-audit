# Secondary data snapshot

Run `uv run --offline --no-project verify_secondary.py` here with Python 3.11 or later available locally. The script reads `../data/raw` by default. Pass a different raw data directory as the first argument if needed. Keep `secondary_snapshot.json` in place to compare file sizes, SHA-256 hashes, and cohort counts against the reference. If the file is absent, the script creates a new baseline.

The manifest lists all 16 relative paths. Obtain the original files from their providers and review their terms before redistribution.

| Source | Scope and purpose |
| --- | --- |
| [CollecTRI](https://zenodo.org/records/8192729) | The original human network CSV precedes analysis-specific filtering. |
| [DepMap Public 26Q3](https://depmap.org/portal/data_page/?tab=allData) | Model metadata, mutation calls, profiles, baseline expression, Chronos gene effects, common essentials, and release notes support model selection and dependency checks. |
| [PRISM 24Q2](https://doi.org/10.6084/m9.figshare.25917643.v1) | The extended primary screen includes AMG-510 (sotorasib). Its single-dose response does not measure recovery after drug withdrawal. |
| [TCGA-LUAD via Xena](https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap%2FHiSeqV2.gz) | Primary tumor barcodes represent 515 participants. Use this cohort for expression context only. |
| [GTEx via the Human Protein Atlas](https://www.proteinatlas.org/download/tsv/rna_tissue_gtex.tsv.zip) | The v26 summary covers 28 tissues. Do not calculate fold changes against the separately processed TCGA matrix. |
| [ChEMBL 37](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/chembl_37/) | FASTA headers link sequences to target identifiers. After nomination, retrieve human single-protein assay evidence separately and record the database release, query, units, and assay confidence. |

Of 15 KRAS G12C lung models, 11 have a finite sotorasib response and entries in both expression and gene effect matrices. Eight are annotated as LUAD. Check individual gene values for missingness after nomination. The matched cohort falls below the prespecified minimum of 20 models. Report individual observations as exploratory evidence and avoid claims of predictive validation.

