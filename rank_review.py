"""Stress-test fixed transcriptome inputs separately from screen outcomes."""
from itertools import product
from heterogeneity import AUTHOR, FOCUS, W, OUT, V, check, json, openpyxl, published, rho, sha
from validation import np, pd, ulm, read, logcpm

REVIEW = W/"review"


def subset_scores(model, start):
    """Hold gene and regulator membership constant across the nine omissions."""
    locked = pd.read_csv(W/f"{model}.csv", index_col=0)
    joined = pd.read_csv(W/f"{model}_joined.csv", index_col=0)
    x = logcpm(read("GSE240111", start, 6))
    x = x[(x>=1).sum(axis=1)>=2]
    edges = pd.read_csv(OUT/"edges.csv")
    net = edges[edges.target.isin(x.index)].groupby("source")
    changes = {"full":x.iloc[:,3:].mean(axis=1)-x.iloc[:,:3].mean(axis=1)}
    for i,j in product(range(3),range(3,6)):
        changes[f"omit_{start+i}_{start+j}"] = (x.iloc[:,3:].drop(columns=start+j).mean(axis=1)
                                              - x.iloc[:,:3].drop(columns=start+i).mean(axis=1))
    results = {k:[] for k in changes}
    for gene in joined.index:
        weight = net.get_group(gene).set_index("target").weight.reindex(x.index,fill_value=0).to_numpy()
        for k,v in changes.items():
            results[k].append([v[gene],ulm(weight,v.to_numpy())])
    frames = {k:pd.DataFrame(rows,index=joined.index,columns=["RNA","Activity"])
              for k,rows in results.items()}
    check(np.allclose(frames["full"],locked.loc[joined.index,["RNA","Activity"]]),"Frozen scores differ")
    return frames, joined


def ordered(frame, key):
    return frame.sort_index().sort_values(key,ascending=False,kind="stable").index


def run():
    REVIEW.mkdir(exist_ok=True)
    lock = json.loads((W/"lock.json").read_text())
    check(sha(AUTHOR)=="94ea7af154e12e48c63be4327af2c179219bc59ee3e4329eaf9ed1219233bff2","Workbook drift")
    check(sha(V/"inventory.csv")==lock["inventory"] and sha(OUT/"edges.csv")==lock["network"],"Input drift")
    workbook = openpyxl.load_workbook(AUTHOR,read_only=True,data_only=True)
    rows, ranks, ref = [], [], []
    for model, start in [("H2030",7681653),("H2122",7681659)]:
        check(sha(W/f"{model}.csv")==lock[model],"Rank drift")
        sheet, = [s for s in workbook if s.title.startswith(model+" ")]
        paper,_ = published(sheet)
        frames, joined = subset_scores(model,start)
        match = joined.join(paper,how="inner")
        check(len(match)==len(joined),"Missing MAGeCK statistics")
        for method in ["RNA","Activity"]:
            full = frames["full"]
            top = ordered(full,method)[:20]
            calls = (match.lfc<0) & (match.fdr<=.05)
            ref.append([model,method,len(match),rho(match[method],-match.effect),rho(match[method],-match.lfc),
                        calls.sum(),calls.loc[top].sum(),match.loc[top,"tail"].sum()])
            for label, frame in frames.items():
                idx = ordered(frame,method)
                rows.append([model,method,label,rho(frame[method],full[method]),
                             len(idx[:20].intersection(top)),rho(frame[method],-match.effect),
                             match.loc[idx[:20],"tail"].sum()])
                for gene in FOCUS:
                    ranks.append([model,method,label,gene,idx.get_loc(gene)+1 if gene in idx else None])
    workbook.close()
    summary = pd.DataFrame(ref,columns="model method n primary_rho author_rho fdr_hits top20_fdr top20_tail".split())
    summary.to_csv(REVIEW/"author_review.csv",index=False)
    tests = pd.DataFrame(rows,columns="model method subset full_rho overlap20 response_rho tail20".split())
    tests.to_csv(REVIEW/"sample_omission.csv",index=False)
    genes = pd.DataFrame(ranks, columns="model method subset gene rank".split())
    genes["rank"] = genes["rank"].astype("Int64")
    genes["top20"] = genes["rank"]<=20
    genes.to_csv(REVIEW/"candidate_ranks.csv",index=False)
    print(summary.round(4).to_string(index=False))
    print(tests.query("subset != 'full'").groupby(["model","method"])[
        ["full_rho","overlap20","response_rho","tail20"]].agg(["min","max"]).round(3).to_string())
    print(genes.query("subset != 'full'").groupby(["model","method","gene"]).agg(
        low=("rank","min"), high=("rank","max"), observed=("rank","count"), retained=("top20","sum")))


if __name__=="__main__":
    run()
