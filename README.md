# KRAS Response Audit

**Can a signed transcription factor network recover more genetic sensitizers than changes in the regulators' own RNA?** This retrospective study compares two fixed rankings in H358 lung cancer cells exposed to ARS-1620. It links an annotated single-cell time course to a separate CRISPR interference screen.

At a budget of 20, activity recovered **1 of 20** and RNA recovered **2 of 20**. Both recovered one after excluding common essentials. Five of 192 eligible regulators qualified as sensitizers. The prespecified decision retains the RNA baseline for this screen. The data do not establish that either ranking generalizes.

![Counts by budget and ranks of the five sensitizers](data/comparison.png)

## Reproduce the comparison

[Open the step-by-step notebook in Colab](https://colab.research.google.com/github/dhkwnr97/kras-response-audit/blob/main/Walkthrough.ipynb) �� [Download the companion data](https://doi.org/10.5281/zenodo.25657720) �� [Read the evidence review](docs/v4/03_RESULTS.md)

Select **Runtime > Run all**. The notebook audits cell retention, illustrates pseudobulk normalization and signed regression with synthetic counts, then recomputes the study's precision and exclusion analysis from aggregate hit positions. The optional full rebuild requires the separately sourced measurements.

The offline commands below use an independent synthetic fixture. Its counts differ from the study.

```sh
python replay.py data/synthetic.json
python -m unittest test_audit test_replay
```

## Rebuild from source measurements

1. Follow the [data register](SOURCES.md) and [manifest](data/raw_manifest.csv). Place the dedicated raw folder at `../data/raw` relative to this repository.
2. Install uv and make Python 3.13 available. From the repository root, run the commands below. The first sync needs access to the package index. [Tested versions](requirements-tested.txt) record the observed Windows environment. A fresh installation from the public index has not been verified.
3. Review the outputs in `work/` and the local replay archive in `release/`. Both folders are ignored by Git.

```sh
uv sync --python 3.13
uv run python pipeline.py
```

The workflow checks 63 files, audits sample identities, aggregates annotated counts, freezes rankings, evaluates the screen and audits the secondary evidence. Parquet caches reduce repeat parsing. DuckDB independently checks selection counts and factorial contrasts. The full analysis ran on a CPU. No external model service is required.

## Interpret the result

FOSL1 remains a candidate for independent testing. Its signed marker failed the minimum gene count, and exploratory RNA changes differed in direction between LU65 and H358. Drug withdrawal, acute sensitivity and baseline fitness are separate endpoints. The study cannot establish clinical prediction or safety.

- [Implementation phases and statistical reasoning](docs/v4/00_IMPLEMENTATION.md)
- [Protocol amendment](docs/v4/01_PROTOCOL.md) and [exploratory follow-up](docs/v4/02_FOLLOWUP.md)
- [Original design](STUDY_PROTOCOL.md) and [input inventory](data/raw_manifest.csv)
- [Secondary data coverage](SECONDARY_DATA.md)

Please cite the original studies and database releases listed in the data register. No raw measurements are included here.
