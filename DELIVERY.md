# Reproducing version 1.1.0

## Offline companion

Extract the [Zenodo archive](https://doi.org/10.5281/zenodo.25733670) and run the following commands from its root. The notebooks can also run from this directory. SHA256SUMS lists the digest of each payload file.

```sh
python replay.py data/synthetic.json
python review_release.py
```

Walkthrough.ipynb illustrates the original analysis and checks aggregate hit counts. External_review.ipynb checks the external summary tables. In data/v1.1, partition.csv decomposes the standardized rank covariance and cross_study.csv reports EPIC comparisons by pool and model. mageck2.csv reports LFC correlations and negative-selection calls. gaps.csv retains all empirical p-values and adjusted q-values, labeling only the two focal pathways. Each row represents one test. The replay recalculates the adjustment without rerunning the permutations.

## Full analysis from source data

1. Follow [SOURCES.md](SOURCES.md) and [the original manifest](data/raw_manifest.csv) for the 63 inputs under ../data/raw. Keep validation inputs outside that directory.
2. Create ../data/validation/v1.1 and copy [inventory.csv](data/v1.1/inventory.csv) there without changing its bytes. Extract the supplementary count files from [GSE240110](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240110) and [GSE240111](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE240111) into subdirectories named after each accession. Keep individual files compressed. Match names and SHA-256 digests to the inventory.
3. Place [Table S1](https://doi.org/10.3390/ijms272310902) at IJMS2026/tables/Table S1.xlsx under the validation directory. Add the [published workbook](docs/v1.1/PHASE05.md) and [EPIC and gene set inputs](docs/v1.1/PUBLIC_RESULTS.md) as documented. Preserve the original bytes of locked protocols. H3 reads are unnecessary for this descriptive release.
4. Run the commands below from the repository root. Python 3.13 was used on Windows. A clean installation from the package index has not been verified. MAGeCK2 uses the Python RRA backend. See the [source archive option](docs/v1.1/PUBLIC_RESULTS.md) if installation fails.

```sh
uv sync --python 3.13
uv run python pipeline.py
uv run python validation.py
uv run python ijms.py
uv run python heterogeneity.py
uv run python contrast_audit.py
uv run python rank_review.py
uv run python public_extension.py
uv run python epic_review.py
uv run python pathway_followup.py
uv run --with statsmodels --with mageck2==0.4.0 python mageck_bridge.py
uv run python -m unittest
```

The original pipeline builds the baseline demonstration. Subsequent scripts write local audit outputs under work/v1.1. The external tests require the source inventory. The two offline replays require neither the full environment nor controlled data. The [H3 plan](docs/v1.1/H3_PLAN.md) remains prospective.
