# Data register | Release 1.0

The [input manifest](data/raw_manifest.csv) lists every relative filename, byte count and SHA-256 digest. The reference snapshot contains 63 files totaling 2,156,837,050 bytes. Use a dedicated raw directory next to the repository at `../data/raw`. The acquisition routes below are reproducible instructions. Historical click sequences and original download timestamps were not recorded for the supplied files. The inventory hashes the local copies. A provider may update an unversioned download.

## Primary studies

| Study and local directory | Retrieval instructions and formats | Use in this release |
| --- | --- | --- |
| [Xue et al.](https://pubmed.ncbi.nlm.nih.gov/31915379/), [GSE137912](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137912) | Search GEO for the accession. Under supplementary files, extract the RAW TAR and keep the compressed Matrix Market, gene TSV and barcode TSV for each GSM. Place the 12 triplets in directories such as H358_24h using the sample sheet. Download the cell annotation, gene annotation and log-count CSV files separately. | The 36 matrix files and cell annotations define the analysis. Gene annotations and log counts are reference copies. The processed log matrix never enters the count sum. Use GSM mapping because H358 suffixes are not hours. |
| [Lou et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC6871662/), directory beginning KRAS_G12C | Open Supplementary Material and save Data files S1 through S5 as XLSX plus the article PDF. The manifest specifies the exact directory and filenames. | S1 contains guide-level evidence. S2 supplies the H358 gene outcomes. S3 and S4 contain MIA PaCa-2 guide and gene data. S5 contains phosphoproteomics. These three files and the PDF support interpretation only. Only S2 enters the comparison. |
| [GSE288707](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288707) | Search GEO and download GSE288707_read_counts_raw.tsv.gz under supplementary files. The first three columns identify genes. The remaining 24 columns contain counts. | Match AMGR to resistant cells and SR4835 to SR-4835. Read the replicate suffix as an integer. No SRA retrieval is necessary. |
| [Furukawa et al.](https://doi.org/10.1038/s42003-026-10374-x), Furukawa_2026 | Open Supplementary information and select Supplementary Data 1. Save 42003_2026_10374_MOESM4_ESM.xlsx. | Read the Fig. 1g worksheet by model, condition and day. Keep measurements and derived plots local. There is no matched TF perturbation. |

## Public resources

| Source and directory | Retrieval instructions | Data and purpose |
| --- | --- | --- |
| [CollecTRI](https://zenodo.org/records/8192729), CollecTRI/8192729 | Download CollecTRI_regulons.csv from Files. The snapshot uses the source CSV directly. See the [publication](https://doi.org/10.1093/nar/gkad841). | Signed TF-to-gene edges. The original MD5 is cee4a3943c059e6dd8796ced6dec44f6. |
| [DepMap](https://depmap.org/portal/data_page/?tab=allData), DepMap/26Q3 | Open Downloads, All Data, DepMap Public, 26Q3. Review the [terms](https://depmap.org/portal/terms/). Download the seven files below. | Six CSVs and one README provide model identifiers, variant status, reference fitness and expression. |
| [PRISM](https://doi.org/10.6084/m9.figshare.25917643.v1), PRISM/24Q2 | Open the Figshare release and select the five Repurposing_Public_24Q2 files below. | The extended primary matrix contains log fold changes. Match AMG-510 at 2.5 micromolar by compound ID BRD:BRD-K00010385-001-01-9. |
| [Xena LUAD](https://tcga.xenahubs.net/download/TCGA.LUAD.sampleMap%2FHiSeqV2.gz), TCGA/LUAD_Xena | Select TCGA Lung Adenocarcinoma, gene expression RNAseq, HiSeqV2. Save the compressed TSV as HiSeqV2.gz. | Legacy normalized expression. Select sample type 01 and the first sorted barcode per participant. This cohort has no assigned drug-response endpoint here. |
| [Human Protein Atlas](https://www.proteinatlas.org/download/tsv/rna_tissue_gtex.tsv.zip), GTEx/HPA26 | Choose the GTEx tissue RNA table from the download page. Keep the ZIP containing rna_tissue_gtex.tsv. Check the digest because the current link can change. | HPA v26 tissue aggregates, including nTPM. Do not combine these values with Xena measurements on a common scale. |
| [ChEMBL](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/chembl_37/), ChEMBL/37 | Select release 37 and download chembl_37.fa.gz. | Compressed sequence FASTA for an identifier check. This is insufficient to establish binding or chemical tractability. |

### DepMap and PRISM file roles

| Filename or suffix | Role |
| --- | --- |
| Model.csv | ModelID, cell line and Oncotree lineage |
| OmicsSomaticMutations.csv | Default KRAS p.G12C calls |
| OmicsProfiles.csv | Profile cross-reference retained for auditing |
| OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv | Default baseline profile per model |
| CRISPRGeneEffect.csv | Basal Chronos effect, distinct from the treatment contrast |
| CRISPRInferredCommonEssentials.csv | Exclusion list for a prespecified sensitivity analysis |
| README.txt | Release definitions |
| Extended_Primary_Compound_List.csv | Compound identifier, dose and name |
| Extended_Primary_Data_Matrix.csv | Drug-by-model responses |
| Treatment_Meta_Data.csv | Treatment metadata retained for review |
| Cell_Line_Meta_Data.csv | Model metadata retained for review |
| Readme.txt | Screen design and processing notes |

## Exclusions and reuse

The curated [sample sheet](data/samples.csv) includes six metadata records from [GSE275314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE275314). Its endpoint confounds resistance history and treatment. No measurements from this series were collected. Sample names across studies do not identify the same cells.

Raw availability does not imply permission to redistribute transformed records. Keep source measurements, workbooks, private figures and local caches out of public archives. The real replay contains derived ordinal and binary information and remains subject to a separate reuse review. The synthetic example is generated independently. Cite each provider and original study. Do not apply a blanket license to third-party data.

