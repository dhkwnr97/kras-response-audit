"""Evaluate frozen RNA rankings against an external knockout screen."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from discovery import ROOT, OUT, RAW, sha, check, ulm

V = RAW.parent / "validation/v1.1"
W = OUT / "v1.1"
W.mkdir(exist_ok=True, parents=True)
protocol = ROOT/"docs/v1.1/PROTOCOL.md"
check(sha(protocol)=="5776a4d91d252ab8f15b829caf7110616ffc944533a253b84ae5f306a95b9cad","Changed plan")
manifest = pd.read_csv(V/"inventory.csv").set_index("name")


def read(series, start, size):
    cols = []
    for code in range(start,start+size):
        file, = (V/series).glob(f"GSM{code}_*.gz")
        check(sha(file)==manifest.at[file.name,"sha256"].lower(),"Hash mismatch")
        col = pd.read_csv(file,sep="\t",header=None,index_col=0,keep_default_na=False)[1]
        check(col.ge(0).all() and col.sum()>0,"Invalid counts")
        cols.append(col.groupby(level=0).sum().rename(code))
    x = pd.concat(cols,axis=1)
    check(not x.isna().any().any(),"Feature mismatch")
    return x


def logcpm(x):
    return np.log2(1+x/x.sum()*1e6)


def rank(start):
    x = logcpm(read("GSE240111",start,6))
    x = x[(x>=1).sum(axis=1)>=2]
    change = x.iloc[:,3:].mean(axis=1)-x.iloc[:,:3].mean(axis=1)
    net = pd.read_csv(OUT/"edges.csv")
    rows = []
    for tf,g in net[net.target.isin(x.index)].groupby("source"):
        if tf in x.index and len(g)>=20:
            weights = g.set_index("target").weight.reindex(x.index,fill_value=0)
            rows.append((tf,change[tf],ulm(weights.to_numpy(),change.to_numpy()),len(g)))
    return pd.DataFrame(rows,columns=["tf","RNA","Activity","targets"]).set_index("tf")


def score(start):
    counts = read("GSE240110",start,6)
    ids = counts.index.to_series()
    genes = ids.str.extract(r"^(.+?)_exon_",expand=False)
    distinct = ids.str.split("_").str[-1]
    valid = genes.notna() & ~distinct.duplicated(keep=False) & counts.iloc[:,4:].mean(axis=1).ge(30)
    y = logcpm(counts)[valid]
    v = y.iloc[:,:2].mean(axis=1)
    g = pd.DataFrame(dict(effect=y.iloc[:,2:4].mean(axis=1)-v,fitness=v-y.iloc[:,4:].mean(axis=1)))
    screen = g.groupby(genes).median()
    screen["guides"] = genes[valid].value_counts()
    screen = screen[screen.guides>=3].copy()
    screen["tail"] = screen.effect.rank(method="first")<=len(screen)//20
    print("Guide QC",len(ids),genes.notna().sum(),valid.sum(),len(screen))
    return screen


def run():
    models = {"H2030":(7681653,7681619),"H2122":(7681659,7681629)}
    lock = {"protocol":sha(protocol),"network":sha(OUT/"edges.csv"),"inventory":sha(V/"inventory.csv")}
    for model,(rna,_) in models.items():
        file = W/(model+".csv")
        rank(rna).to_csv(file)
        lock[model] = sha(file)
    frozen = W/"lock.json"
    if frozen.exists():
        check(json.loads(frozen.read_text())==lock,"Rank change")
    else:
        frozen.write_text(json.dumps(lock,indent=2))
    ess = pd.read_csv(next(RAW.glob("DepMap/*/*Essentials.csv"))).Essentials.str.split().str[0]
    rows=[]
    for model,(_,ko) in models.items():
        ranks=pd.read_csv(W/(model+".csv"),index_col=0)
        screen=score(ko)
        frame=ranks.join(screen,how="inner").sort_index()
        frame.to_csv(W/(model+"_joined.csv"))
        print(model,len(ranks),len(frame))
        for group,f in [("all",frame),("restricted",frame[~frame.index.isin(ess)])]:
            for method in ["RNA","Activity"]:
                a=f.sort_values(method,ascending=False,kind="stable")
                hit=a["tail"].astype(int).to_numpy()
                ap=(hit.cumsum()/(np.arange(len(hit))+1))[hit==1].mean() if hit.sum() else np.nan
                rows.append([model,group,method,len(a),hit.sum(),spearmanr(a[method],-a.effect).statistic,
                             *[hit[:k].sum() for k in (10,20,50)],ap])
    result=pd.DataFrame(rows,columns="model group method n hits rho k10 k20 k50 AP".split())
    print(result.to_string(index=False))
    result.to_csv(W/"results.csv",index=False)


if __name__=="__main__":
    run()
