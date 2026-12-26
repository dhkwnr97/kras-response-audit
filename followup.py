"""Describe individual endpoints after the nomination decision."""
import csv
from cache_io import cached
import gzip
import json
import openpyxl
import numpy as np
import pandas as pd
from discovery import ROOT, RAW, OUT, save, check, sha


def bulk():
    raw = pd.read_csv(next(RAW.glob("GSE288707/*.gz")), sep="\t")
    meta = pd.read_csv(ROOT/"data/samples.csv").query("assay == 'bulkRNA'").copy()
    meta["column"] = [r.model + ("_AMGR" if r.state == "resistant" else "") +
                      "_" + r.exposure.replace("-", "") + "_" + str(int(r.replicate))
                      for r in meta.itertuples()]
    check(set(raw.columns[3:]) == set(meta.column) and meta.column.nunique() == 24, "Bulk map")
    idx = raw.GencodeID.str.split(".").str[0] == "ENSG00000175592"
    check(idx.sum() == 1 and raw.loc[idx,"GeneName"].iloc[0] == "FOSL1", "Bulk identifier")
    results = {}
    for model, g in meta.groupby("model"):
        x = raw[g.column].to_numpy(float)
        check(np.all(x >= 0) and np.all(x % 1 == 0), "Invalid bulk counts")
        ref = x[(x > 0).all(axis=1)]
        factors = np.median(ref / np.exp(np.log(ref).mean(axis=1, keepdims=True)), axis=0)
        factors /= np.exp(np.log(factors).mean())
        y = np.log2(1 + x[idx.to_numpy()][0] / factors)
        meta.loc[g.index,"library"] = x.sum(axis=0)
        meta.loc[g.index,"size_factor"] = factors
        meta.loc[g.index,"log_FOSL1"] = y
        a = (g.state == "resistant").to_numpy(float)
        b = (g.exposure == "SR-4835").to_numpy(float)
        design = np.column_stack([np.ones(len(g)), a, b, a*b])
        beta, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
        check(rank == 4 and len(y) == 12 and len(g.groupby(["state","exposure"])) == 4,
              "Nonestimable factorial design")
        results[model] = dict(dmso=beta[1], interaction=beta[3], residual_df=8)
    meta.to_csv(OUT/"bulk.csv", index=False)
    return results


def recovery():
    sheet = openpyxl.load_workbook(next(RAW.glob("Furukawa*/*.xlsx")),
                                   read_only=True, data_only=True)["Fig. 1g"]
    rows = list(sheet.values)
    records = []
    for model, i in [("MiaPaCa2",1), ("H358",9)]:
        check(rows[3][i] == model, "Recovery model")
        for label, j in [("SotTR",i+2), ("AdaTR",i+4)]:
            check(rows[4][j:j+2] == (label, label+"-withdrawal"), "Recovery arms")
            for k in range(5,30,4):
                vals = np.array([r[j:j+2] for r in rows[k:k+3]], dtype=float)
                check(np.isfinite(vals).all(), "Missing recovery measurements")
                means = vals.mean(axis=0)
                if k == 5:
                    start = means
                c, w = means/start
                records.append([model,label,rows[k][i],*means,c,w,w-c])
    df = pd.DataFrame(records, columns=["model","arm","day","mean_cont","mean_withdraw",
                                        "continued","withdrawn","difference"])
    df.to_csv(OUT/"recovery.csv", index=False)
    return df[df.day=="Day3"][["model","arm","difference"]].to_dict("records")


def model_table():
    snap = json.loads((ROOT/"secondary_snapshot.json").read_text())
    d = RAW/"DepMap/26Q3"
    ids = snap["complete_models"]
    data = pd.read_csv(d/"Model.csv",index_col="ModelID").loc[ids, ["CellLineName","OncotreeCode"]]
    for path, label, key in [(next(d.glob("OmicsExpression*")), "baseline", 3),
                             (d/"CRISPRGeneEffect.csv", "chronos", 0)]:
        with path.open(newline="") as f:
            reader = csv.reader(f)
            col, = [i for i,x in enumerate(next(reader)) if x.startswith("FOSL1 (")]
            values = [(r[key], float(r[col])) for r in reader if r[key] in ids
                      and (not key or r[5] == "Yes")]
            check(len(values) == len(dict(values)), "Duplicate model")
            data[label] = pd.Series(dict(values))
    with next(RAW.glob("PRISM/*/*Data_Matrix.csv")).open(newline="") as f:
        rows = csv.reader(f)
        header = next(rows)
        hit = next(r for r in rows if r[0] == snap["compound"])
        data["response"] = [float(hit[header.index(i)]) for i in ids]
    return data


def context():
    sources = [ROOT/"followup.py", ROOT/"secondary_snapshot.json",
               next(RAW.glob("DepMap/*/Model.csv")), next(RAW.glob("DepMap/*/OmicsExpression*")),
               next(RAW.glob("DepMap/*/CRISPRGeneEffect.csv")), next(RAW.glob("PRISM/*/*Data_Matrix.csv"))]
    data = cached("model_slice", sources, model_table)
    data.to_csv(OUT/"models.csv")
    with gzip.open(next(RAW.glob("TCGA/*/*.gz")), "rt") as f:
        names = next(f).strip().split("\t")[1:]
        gene, = [x for x in f if x.split("\t")[0] == "FOSL1"]
        vals = {}
        for name, value in sorted(zip(names, gene.strip().split("\t")[1:], strict=True)):
            if name[13:15] == "01":
                vals.setdefault(name[:12], float(value))
    tissue = pd.read_csv(next(RAW.glob("GTEx/*/*.zip")),sep="\t")
    tissue = tissue[tissue.Gene == "ENSG00000175592"].sort_values("nTPM",ascending=False)
    tissue.to_csv(OUT/"tissue.csv",index=False)
    with gzip.open(next(RAW.glob("ChEMBL/*/*.gz")), "rt") as f:
        matches = [s.strip() for s in f if s.startswith(">") and "P15407" in s]
    return dict(models=len(data.dropna()), luad_n=len(vals),
                luad_quartiles=np.percentile(list(vals.values()),[25,50,75]).tolist(),
                tissues=len(tissue), chembl_headers=matches)


def run():
    marker = json.loads((OUT/"marker.json").read_text())
    lock = json.loads((OUT/"marker_lock.json").read_text())
    check(lock["marker"] == sha(OUT/"marker.json") and lock["screen"] == sha(OUT/"screen.csv"),
          "Changed nomination")
    check(marker["program"] == "FOSL1" and not marker["valid"] and marker["nominated"],
          "This exploratory follow-up is specific to the frozen FOSL1 decision.")
    results = dict(bulk=bulk(), recovery=recovery(), context=context())
    print(results)
    save("followup.json", results)


if __name__ == "__main__":
    run()




