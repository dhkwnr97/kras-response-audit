"""Check the secondary data snapshot without disclosing target-level outcomes."""

import csv
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
RAW = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT.parent / "data" / "raw"
D = RAW / "DepMap/26Q3"
P = RAW / "PRISM/24Q2"
PREFIX = "Repurposing_Public_24Q2_"
NET = RAW / "CollecTRI/8192729/CollecTRI_regulons.csv"
XENA = RAW / "TCGA/LUAD_Xena/HiSeqV2.gz"
GTEX = RAW / "GTEx/HPA26/rna_tissue_gtex.tsv.zip"
CHEM = RAW / "ChEMBL/37/chembl_37.fa.gz"
EXPR = D / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path, algorithm="sha256"):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def records(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle)


def matrix(path, offset, id_column, default=None):
    ids = []
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle)
        header = next(rows)
        for row in rows:
            require(len(row) == len(header), f"Ragged row in {path.name}")
            if default is None or row[default] == "Yes":
                ids.append(row[id_column])
    require(len(set(ids)) == len(ids), f"Duplicate model in {path.name}")
    return set(ids), len(header) - offset


def run():
    require(digest(NET, "md5") == "cee4a3943c059e6dd8796ced6dec44f6", "Unexpected network digest")
    edges = {(r["source"], r["target"]) for r in records(NET)}
    models = {r["ModelID"]: r for r in records(D / "Model.csv")}
    mutations = {r["ModelID"] for r in records(D / "OmicsSomaticMutations.csv")
                 if r["IsDefaultEntryForModel"] == "Yes" and r["HugoSymbol"] == "KRAS"
                 and r["ProteinChange"] == "p.G12C"}
    lung = {i for i in mutations if models[i]["OncotreeLineage"] == "Lung"}
    expression, n_expr = matrix(EXPR, 6, 3, 5)
    effects, n_genes = matrix(D / "CRISPRGeneEffect.csv", 1, 0)
    drugs = [r for r in records(P / (PREFIX + "Extended_Primary_Compound_List.csv"))
             if r["Drug.Name"] == "AMG-510" and float(r["dose"]) == 2.5]
    require(len(drugs) == 1, "Ambiguous sotorasib mapping")
    matched = []
    with (P / (PREFIX + "Extended_Primary_Data_Matrix.csv")).open(newline="") as handle:
        rows = csv.reader(handle)
        ids = next(rows)[1:]
        require(len(ids) == len(set(ids)), "Duplicate PRISM model")
        for count, row in enumerate(rows, 1):
            require(len(row) == len(ids) + 1, "Ragged PRISM matrix")
            if row[0] == drugs[0]["IDs"]:
                matched.append({i for i, x in zip(ids, row[1:])
                                if x not in {"NA", ""} and math.isfinite(float(x))})
    require(len(matched) == 1, "Expected exactly one PRISM response row")
    shared = lung & matched[0] & expression & effects
    with gzip.open(XENA, "rt") as handle:
        barcodes = next(handle).strip().split("\t")[1:]
        patients = {v[:12] for v in barcodes if v[13:15] == "01"}
        n_xena = sum(1 for _ in handle)
    with ZipFile(GTEX) as archive:
        with archive.open("rna_tissue_gtex.tsv") as handle:
            next(handle)
            tissues = {line.split(b"\t")[2] for line in handle}
    with gzip.open(CHEM, "rt") as handle:
        human = [line for line in handle if line.startswith(">") and "(Homo sapiens)" in line]
    files = [NET, XENA, GTEX, CHEM, *sorted(D.glob("*.csv")), D / "README.txt",
             *sorted(P.glob(PREFIX + "*"))]
    require(len(files) == 16, "Review the snapshot inventory")
    result = dict(network_pairs=len(edges), depmap_models=len(models), gene_effect_shape=[len(effects), n_genes],
                  default_expression_shape=[len(expression), n_expr], prism_shape=[count, len(ids)],
                  compound=drugs[0]["IDs"], sotorasib_finite=len(matched[0]), kras_g12c_lung=len(lung),
                  complete_models=sorted(shared), luad_models=sum(models[i]["OncotreeCode"] == "LUAD" for i in shared),
                  tcga_primary_participants=len(patients), tcga_genes=n_xena, gtex_tissues=len(tissues),
                  chembl_human_sequence_headers=len(human))
    print(json.dumps(result, indent=2))
    result["inputs"] = {p.relative_to(RAW).as_posix(): dict(bytes=p.stat().st_size, sha256=digest(p)) for p in files}
    print(sum(r["bytes"] for r in result["inputs"].values()))
    report = ROOT / "secondary_snapshot.json"
    if report.exists():
        require(json.loads(report.read_text(encoding="utf-8")) == result, "Snapshot mismatch")
    else:
        with report.open("x", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2, sort_keys=True)
            handle.write("\n")


if __name__ == "__main__":
    run()
