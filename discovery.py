"""Build two rankings without reading the genetic screen."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import mmread

ROOT = Path(__file__).resolve().parent
RAW = ROOT.parent / "data/raw"
OUT = ROOT / "work"
SC = RAW / "GSE137912"
PROTOCOL = ROOT / "docs/v4/01_PROTOCOL.md"


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def save(name, obj):
    (OUT / name).write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")


def ulm(x, y):
    """Return the t statistic for a slope with an intercept."""
    a, b = x - x.mean(), y - y.mean()
    r = (a * b).sum() / np.sqrt((a*a).sum() * (b*b).sum())
    check(abs(r) < 1, "Degenerate regression")
    return r * np.sqrt((len(x) - 2) / (1 - r*r))


def library(row, ann):
    folder = SC / f"{row.model}_{row.time}"
    def path(kind):
        return next(folder.glob(f"{row.sample}_*.{kind}.gz"))
    genes = pd.read_csv(path("genes.tsv"), sep="\t", header=None, keep_default_na=False)
    bar = pd.read_csv(path("barcodes.tsv"), header=None)[0].str.split("-").str[0]
    mat = mmread(str(path("matrix.mtx"))).tocsc()
    check(mat.shape == (len(genes), len(bar)) and bar.is_unique and genes[0].is_unique, row.sample)
    check(np.all(mat.data >= 0) and np.all(mat.data % 1 == 0), "Invalid counts")
    sub = ann[(ann.Line == row.model) & (ann.Hours == int(row.time[:-1]))]
    ids = sub.index.str.split("_").str[-1]
    keep = bar.isin(ids).to_numpy()
    check(ids.is_unique and keep.sum() == len(sub), f"Barcode mismatch in {row.sample}")
    qc = dict(sample=row.sample, model=row.model, time=row.time, raw=len(bar),
              retained=len(ids), excluded_fraction=1-len(ids)/len(bar))
    if not len(ids):
        return qc, None, genes
    x = mat[:, keep]
    total = x.sum(axis=0).A1
    check(total.min() > 0, "Empty annotated cell")
    mt = x[genes[1].str.startswith("MT-").to_numpy()].sum(axis=0).A1 / total
    n = x.getnnz(axis=0)
    qc.update(umis=int(total.sum()), median_genes=np.median(n), median_mt=np.median(mt),
              high_mt=sum((mt > .2).tolist()), low_genes=int((n < 200).sum()),
              high_umi=int((total >= np.quantile(total, .99)).sum()))
    counts = pd.Series(x.sum(axis=1).A1, index=genes[1]).groupby(level=0).sum()
    return qc, counts * 1e6 / total.sum(), genes


def run():
    OUT.mkdir(exist_ok=True)
    ann = pd.read_csv(next(SC.glob("*cell.annotation*")), index_col=0)
    samples = pd.read_csv(ROOT / "data/samples.csv")
    net = pd.read_csv(next(RAW.glob("CollecTRI/*/*.csv"))).dropna()
    net = net[(net.source != net.target) & ~net.source.isin(["AP1", "NFKB"])]
    edges = net[["source", "target", "weight"]].drop_duplicates().drop_duplicates(
        ["source", "target"], keep=False)
    edges.to_csv(OUT / "edges.csv", index=False)
    qc, rankings = [], []
    for model, group in samples[samples.assay == "scRNA"].groupby("model"):
        data = {}
        for row in group.itertuples():
            rec, counts, genes = library(row, ann)
            qc.append(rec)
            print(rec["sample"], rec["retained"], flush=True)
            if counts is not None:
                data[row.time] = counts
        if "24h" not in data:
            check(model == "H2122", "Unexpected missing library")
            continue
        cpm = pd.DataFrame(data)
        check(cpm.shape[1] == 4 and not cpm.isna().any().any(), "Incomplete course")
        profile = np.log2(1 + cpm[(cpm >= 1).sum(axis=1) >= 2])
        profile.index.name = "gene"
        profile.to_csv(OUT / f"{model}.csv")
        delta = profile["72h"] - profile["24h"]
        stable = genes.drop_duplicates(1, keep=False).set_index(1)[0]
        for tf, g in edges[edges.target.isin(profile.index)].groupby("source"):
            if tf not in stable or tf not in delta or len(g) < 20:
                continue
            x = g.set_index("target").weight.reindex(delta.index, fill_value=0).to_numpy()
            rankings.append(dict(model=model, tf=tf, ens=stable[tf], degree=len(g),
                                 baseline=profile.at[tf, "0h"], expression=delta[tf],
                                 activity=ulm(x, delta.to_numpy())))
    pd.DataFrame(qc).to_csv(OUT / "qc.csv", index=False)
    df = pd.DataFrame(rankings).sort_values(["model", "ens"])
    for col in ["expression", "activity"]:
        df[col + "_rank"] = df.groupby("model")[col].rank(method="first", ascending=False)
    df.to_csv(OUT / "rankings.csv", index=False)
    print(df.groupby("model").size())
    save("lock.json", {str(p.relative_to(ROOT).as_posix()): sha(p) for p in
         [PROTOCOL, ROOT / "discovery.py", ROOT / "data/samples.csv", OUT / "edges.csv",
          OUT / "rankings.csv", OUT / "H358.csv", OUT / "SW1573.csv", OUT / "qc.csv"]})


if __name__ == "__main__":
    run()
