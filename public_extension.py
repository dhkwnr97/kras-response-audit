"""Explore regional effects, functional gene sets and signed target networks."""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

from heterogeneity import DEST, FOCUS, W, V, OUT, check, sha, read, logcpm, rho

REPORT = W / "public"
LIB = {
    "MSigDB_Hallmark_2020": ("c5d03bcbc8fb76555847d96471a4c005ba8ffaaa63ef831c43a91419ce6fbed8", 50, 4383),
    "GO_Biological_Process_2025": ("1da706f11c4e298b9e2f1c35c6c9758750f3cf80d193ab46f29d4c750d05a075", 5343, 14674),
}
SEED = 20261228


def center(a, g):
    r = a.rank()
    return (r - r.groupby(g).transform("mean")) / r.std(ddof=0)


def regional(f):
    return f.groupby("chrom").geo_z.transform(lambda a: a.rolling(21, center=True).median())


def competitive(a, x, bins):
    """Mean and finite-population standard error under stratified sampling."""
    n = np.asarray(a.sum(axis=1)).ravel()
    var = np.zeros(len(n))
    for g in np.unique(bins):
        mask = bins == g
        k = np.asarray(a[:, mask].sum(axis=1)).ravel().astype(float)
        if mask.sum() > 1:
            var += k * (1 - k/mask.sum()) * x[mask].var(ddof=1)
    return (a @ x)/n, np.sqrt(var)/n


def audit(x):
    counts = read("GSE240110", 7681629, 6)
    ids = counts.index.to_series()
    loc = ids.str.extract(r"^(?P<gene>.+?)_exon_\d+_chr(?P<chrom>[^:]+):(?P<pos>\d+)-")
    loc = loc[~ids.str.split("_").str[-1].duplicated(keep=False) &
              counts.iloc[:, 4:].mean(axis=1).ge(30)].dropna()
    loc.pos = loc.pos.astype(int)
    loc = loc.groupby("gene").agg(chrom=("chrom","first"), nc=("chrom","nunique"),
                                 pos=("pos","median"), guides=("pos","size"))
    f = x.join(loc.query("nc == 1 and guides >= 3"), how="inner").sort_values(["chrom","pos"])
    check(len(f) > .9*len(x), "Insufficient mapped coordinates")
    f["local_median"] = regional(f)
    f["extreme"] = f.local_median.abs() >= f.local_median.abs().quantile(.95)
    f.to_parquet(REPORT/"regions.parquet")
    groups = [v.geo_z.to_numpy() for _,v in f.groupby("chrom") if len(v)>1]
    def adjacent(values):
        return np.corrcoef(np.concatenate([b[:-1] for b in values]),
                           np.concatenate([b[1:] for b in values]))[0,1]
    actual = adjacent(groups)
    rng = np.random.default_rng(SEED)
    null = np.array([adjacent([rng.permutation(b) for b in groups]) for _ in range(999)])
    kept = f[~f.extreme]
    eligible = f[f.local_median.notna()]
    result = dict(mapped=len(f), windows=len(eligible), excluded=int(f.extreme.sum()),
                  adjacent_r=float(actual), null_mean=float(null.mean()),
                  upper_p=float((1+(null>=actual).sum())/1000),
                  before=rho(f.geo,f["diff"]), after=rho(kept.geo,kept["diff"]),
                  residual_before=f.geo_z.corr(f.ijms_z), residual_after=kept.geo_z.corr(kept.ijms_z))
    print(result, flush=True)
    (REPORT/"regional.json").write_text(json.dumps(result,indent=2))


def gene_sets(key):
    f = V/"Enrichr"/(key+".gmt")
    digest, count, size = LIB[key]
    check(sha(f)==digest, "Library changed")
    sets = {}
    for line in f.read_text(encoding="utf-8").splitlines():
        name, _, *genes = line.split("\t")
        sets[name] = set(genes) - {""}
    check(len(sets)==count and len(set.union(*sets.values()))==size, "Invalid GMT")
    return sets


def test_library(x, key):
    sets = gene_sets(key)
    f = x[x.index.isin(set.union(*sets.values()))].sort_index().copy()
    for z in ["geo_z","ijms_z","rna_z"]:
        f[z] -= f.groupby("bin")[z].transform("mean")
    idx, names = [], []
    lookup = dict(zip(f.index, range(len(f))))
    for name, genes in sets.items():
        ids = sorted(lookup[g] for g in genes if g in lookup)
        if 15 <= len(ids) <= 500:
            idx.append(ids)
            names.append(name)
    n = np.array(list(map(len, idx)))
    a = sparse.csr_matrix((np.ones(n.sum()), np.concatenate(idx), np.r_[0,n.cumsum()]),
                          shape=(len(names),len(f)))
    table = pd.DataFrame(dict(library=key,term=names,n=n,background=len(f)))
    for z in ["geo_z","ijms_z","rna_z","essential"]:
        v = f[z].to_numpy(dtype=float)
        valid = a @ np.isfinite(v).astype(float)
        table[z] = (a @ np.nan_to_num(v))/np.where(valid>0, valid, np.nan)
        if z=="rna_z":
            table["rna_n"] = valid.astype(int)
    bins = f["bin"].to_numpy()
    outputs = []
    for mode,v in [("gap",f.geo_z-f.ijms_z),("mean",(f.geo_z+f.ijms_z)/2)]:
        value, se = competitive(a,v.to_numpy(),bins)
        z = np.divide(value,se,out=np.zeros_like(value),where=se>0)
        outputs.append(table.assign(contrast=mode,score=value,se=se,z=z,p=2*stats.norm.sf(abs(z))))
    return pd.concat(outputs,ignore_index=True)


def network(x):
    edges = pd.read_csv(OUT/"edges.csv")
    links = edges[edges.source.isin(FOCUS)].join(x,on="target",how="inner")
    links.to_csv(REPORT/"regulons.csv",index=False)
    rows = []
    for tf, sub in links.groupby("source"):
        out = {"tf":tf, "matched":len(sub),"rna_n":sub.rna_z.count()}
        for col in ["geo_z","ijms_z","rna_z"]:
            out[col]=(sub.weight*sub[col]).mean()
        rows.append(out)
    table = pd.DataFrame(rows)
    table.to_csv(REPORT/"network.csv",index=False)
    print(table.round(3).to_string(index=False))


def main():
    REPORT.mkdir(parents=True,exist_ok=True)
    lock = json.loads((W/"lock.json").read_text())
    check(sha(V/"inventory.csv")==lock["inventory"] and sha(OUT/"edges.csv")==lock["network"],"Drift")
    x = pd.read_parquet(DEST/"h2122.parquet").dropna(subset=["fitness"]).copy()
    check(len(x)==15861 and x.index.is_unique and np.isclose(rho(x.geo,x["diff"]),-.33503549363468305),
          "Unexpected screen overlap")
    x["bin"] = pd.qcut(x.fitness,10,labels=False)
    x["geo_z"] = center(-x.geo,x["bin"])
    x["ijms_z"] = center(-x["diff"],x["bin"])
    check(np.isclose(x.geo_z.corr(x.ijms_z),-.166,atol=.001),"Unexpected residual")
    audit(x)
    r = logcpm(read("GSE240111",7681659,6))
    r = r[(r>=1).sum(axis=1)>=2]
    x["rna"] = r.iloc[:,3:].mean(axis=1)-r.iloc[:,:3].mean(axis=1)
    x["rna_z"] = center(x.rna,x["bin"])
    network(x)
    table = pd.concat([test_library(x,k) for k in LIB],ignore_index=True)
    table["q"] = stats.false_discovery_control(table.p.to_numpy(),method="bh")
    table = table.sort_values("q")
    table.to_csv(REPORT/"functional.csv",index=False)
    table.to_parquet(REPORT/"functional.parquet",index=False)
    for key,v in table.groupby(["library","contrast"]):
        print(key,len(v),int((v.q<.05).sum()),v.background.iloc[0])
        print(v[["term","n","geo_z","ijms_z","rna_z","z","q"]].head(4).to_string(index=False))


if __name__=="__main__":
    main()
