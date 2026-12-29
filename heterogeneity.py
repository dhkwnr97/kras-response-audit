"""Post hoc audit of matched H2122 screens. Leave the locked benchmark untouched."""
import csv, functools
import openpyxl
from validation import RAW, W, V, ROOT, OUT, np, pd, read, logcpm, check, sha, json

DEST = W / "phase05"
MODELS = {"H2030":7681619, "H2122":7681629, "H23":7681639, "HCC44":7681647}
FOCUS = ["TP73", "YBX1", "FOSL1", "NKX2-1"]
AUTHOR = V/"Mukhopadhyay/NIHMS1934261-supplement-2.xlsx"
IJMS = V/"IJMS2026/tables/Table S1.xlsx"
DEP = RAW/"DepMap/26Q3"
ESS = DEP/"CRISPRInferredCommonEssentials.csv"


def rho(a, b):
    return a.corr(b, method="spearman")


def decomposition(x, a, b):
    """Exact Pearson decomposition of a covariance with a difference."""
    x, a, b = map(np.asarray, (x, a, b))
    scale = x.std(ddof=1) * (a-b).std(ddof=1)
    return np.cov(x,a)[0,1]/scale, -np.cov(x,b)[0,1]/scale, np.corrcoef(x,a-b)[0,1]


def within(x, n):
    """Remove group means from both rank vectors before correlating."""
    ranks = x[["geo","diff"]].rank()
    group = pd.qcut(x.fitness, n, labels=False, duplicates="drop")
    e = ranks - ranks.groupby(group).transform("mean")
    return e.geo.corr(e["diff"])


def author_frame(rows):
    a = pd.DataFrame(rows, columns=["gene","fdr","lfc"])
    a = a[a.gene.map(lambda s:isinstance(s,str))].drop_duplicates("gene",keep=False)
    return a.set_index("gene").astype(float)


def published(sheet):
    rows = sheet.iter_rows(values_only=True)
    head = next(rows)
    if head[0] != "id":
        head = next(rows)
    check((head[0],head[4],head[7])==("id","neg|fdr","neg|lfc"),"Unexpected author fields")
    records = []
    for row in rows:
        if row[0] is not None:
            records.append((row[0],row[4],row[7]))
    return author_frame(records),len(records)


@functools.cache
def ijms(model,drug):
    frame = pd.read_excel(IJMS,sheet_name=f"Score_{model}_{drug}",keep_default_na=False)
    check(frame.Gene.is_unique and len(frame)==19061,"IJMS identifier failure")
    frame = frame.set_index("Gene")
    check(np.allclose(frame["Score_"+drug]-frame.Score_DMSO,frame.Score_diff,atol=.001),"IJMS sign")
    return frame.rename(columns={"Score_"+drug:"drug","Score_DMSO":"vehicle","Score_diff":"diff"})


def chronos():
    source = DEP/"CRISPRGeneEffect.csv"
    models = pd.read_csv(DEP/"Model.csv", index_col="ModelID")
    check(models.at["ACH-000311","StrippedCellLineName"]=="NCIH2122","Model mismatch")
    with source.open(newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        row, = [r for r in reader if r[0]=="ACH-000311"]
    c = pd.Series(row[1:],index=[h.split(" (")[0] for h in header[1:]], name="fitness")
    return pd.to_numeric(c[~c.index.duplicated(keep=False)],errors="coerce")


def process(model, start, essential):
    counts = read("GSE240110",start,6)
    ids = counts.index.to_series()
    gene = ids.str.extract(r"^(.+?)_exon_",expand=False)
    unique = gene.notna() & ~ids.str.split("_").str[-1].duplicated(keep=False)
    t0 = counts.iloc[:,4:]
    y = logcpm(counts)
    guide = y.iloc[:,2:4].mean(axis=1)-y.iloc[:,:2].mean(axis=1)
    valid = unique & t0.mean(axis=1).ge(30)
    groups = gene[valid].value_counts()
    valid &= gene.isin(groups[groups>=3].index)
    def median(v):
        return v[valid].groupby(gene[valid]).median()
    a = pd.DataFrame({"geo":median(guide), "mean":guide[valid].groupby(gene[valid]).mean()})
    for i in range(2):
        for j in range(2):
            a[f"D{i+1}_V{j+1}"] = median(y.iloc[:,2+i]-y.iloc[:,j])
    for name,selection in {"no_filter":unique,"day0_1":unique & t0.iloc[:,0].ge(30),
                           "day0_2":unique & t0.iloc[:,1].ge(30)}.items():
        group = guide[selection].groupby(gene[selection])
        a[name] = group.median()[group.size()>=3]
    e = gene.isin(essential)
    qc = []
    for k,c in enumerate(counts):
        label = ["Ctrl","MRTX","T0"][k//2]+str(k%2+1)
        file, = (V/"GSE240110").glob(f"GSM{c}_*")
        check(model in file.name and label in file.name,"Sample mismatch")
        qc.append([model,c,label,counts[c].sum(),(counts[c]==0).sum(),
                   y.loc[e,c].median()-y.loc[~e & unique,c].median()])
    if model=="H2122":
        y.loc[valid].corr("spearman").to_csv(DEST/"sample_rho.csv")
    r1, r2 = y.iloc[:,2]-y.iloc[:,0], y.iloc[:,3]-y.iloc[:,1]
    # Use disjoint guides and disjoint replicate columns to reduce shared noise.
    g = pd.DataFrame({"gene":gene,"one":r1,"two":r2})[valid & gene.isin(groups[groups==4].index)]
    g = g.sample(frac=1,random_state=20261227)
    half = g.groupby("gene").cumcount()<2
    split = rho(g[half].groupby("gene").one.median(),g[~half].groupby("gene").two.median())
    agreement = [rho(y.iloc[:,i],y.iloc[:,i+1]) for i in [0,2,4]]
    agreement += [rho(r1[valid],r2[valid]),rho(a.D1_V1,a.D2_V2),rho(a.D1_V2,a.D2_V1),split]
    return a, qc, agreement


def metrics(name,x):
    out = dict(group=name,n=len(x),geo_ijms=rho(x.geo,x["diff"]),author_ijms=rho(x.lfc,x["diff"]),
               geo_author=rho(x.geo,x.lfc),geo_drug=rho(x.geo,x.drug),geo_vehicle=rho(x.geo,x.vehicle),
               drug_diff=rho(x.drug,x["diff"]),vehicle_diff=rho(x.vehicle,x["diff"]),
               cross_drug=rho(x["diff"],x.sot))
    out["drug_term"],out["minus_vehicle_term"],out["pearson"] = decomposition(x.geo,x.drug,x.vehicle)
    y = x.dropna(subset=["fitness"])
    out.update(chronos_n=len(y), raw_subset=rho(y.geo,y["diff"]), geo_chronos=rho(y.geo,y.fitness),
               ijms_chronos=rho(y["diff"],y.fitness), within10=within(y,10),within20=within(y,20))
    return out

def run():
    DEST.mkdir(exist_ok=True,parents=True)
    check(sha(AUTHOR)=="94ea7af154e12e48c63be4327af2c179219bc59ee3e4329eaf9ed1219233bff2","Source changed")
    check(sha(IJMS)=="a3ae9c7a4210fa58ea0a880e41348a8c1ec0c092cbe15be537fe8d79aa9f31b1","S1 changed")
    lock = json.loads((W/"lock.json").read_text())
    check(sha(V/"inventory.csv")==lock["inventory"],"Manifest changed")
    for model in ["H2030", "H2122"]:
        check(sha(W/f"{model}.csv")==lock[model],"Rank change")
    inputs = json.loads((ROOT/"secondary_snapshot.json").read_text())["inputs"]
    for file in [ESS, DEP/"Model.csv", DEP/"CRISPRGeneEffect.csv"]:
        check(sha(file)==inputs[file.relative_to(RAW).as_posix()]["sha256"],"DepMap mismatch")
    ess = pd.read_csv(ESS).Essentials.str.split().str[0]
    book = openpyxl.load_workbook(AUTHOR,read_only=True,data_only=True)
    qc, agreement, candidates = [], [], []
    for model, start in MODELS.items():
        sheet, = [s for s in book if s.title.startswith(model+" ")]
        paper, total = published(sheet)
        a, samples, rep = process(model,start,ess)
        qc.extend(samples)
        x = a.join(paper,how="inner")
        agreement.append([model,total,total-len(paper),len(x),rho(x.geo,x.lfc),*rep])
        if model in ("H2030","H2122"):
            old = pd.read_csv(W/f"{model}_joined.csv",index_col=0)
            locked = pd.read_csv(W/f"{model}.csv", index_col=0)
            check(set(old.index)==set(locked.index).intersection(a.index),"Changed TF membership")
            check(np.allclose(old.effect,a.loc[old.index,"geo"]),"Benchmark drift")
            f = x.reindex(FOCUS)[["geo","lfc","fdr","D1_V1","D2_V2"]].copy()
            f["model"] = model
            f["essential"] = f.index.isin(ess)
            f["in_tf_list"] = f.index.isin(old.index)
            candidates.append(f)
        if model=="H2122":
            data = x.join(ijms(model,"Adagrasib"),how="inner")
            data["sot"] = ijms(model,"Sotorasib")["diff"]
            data["tf"] = data.index.isin(old.index)
    book.close()
    data["essential"] = data.index.isin(ess)
    data = data.join(chronos())
    data.index.name = "gene"
    data.to_parquet(DEST/"h2122.parquet")
    tf = data[data.tf]
    check(len(tf)==201 and np.isclose(rho(tf.geo,tf["diff"]),-.3793660410817202),"Frozen result changed")
    groups = {"all":data,"excluding_essentials":data[~data.essential],"essentials":data[data.essential],
              "TF":tf,"TF_nonessential":tf[~tf.essential],"TF_essential":tf[tf.essential]}
    comp = pd.DataFrame([metrics(k,v) for k,v in groups.items()])
    comp.to_csv(DEST/"decomposition.csv",index=False)
    agreement = pd.DataFrame(agreement,columns=("model author_rows rejected n geo_author vehicle_rep "
        "drug_rep day0_rep guide_delta gene_delta crossed_delta disjoint_delta").split())
    agreement.to_csv(DEST/"agreement.csv",index=False)
    pd.DataFrame(qc,columns="model GSM label reads zeros essential_gap".split()).to_csv(DEST/"QC.csv",index=False)
    tests=[]
    for k,v in groups.items():
        for col in ["geo","lfc","mean","no_filter","day0_1","day0_2","D1_V1","D1_V2","D2_V1","D2_V2"]:
            t=v[[col,"diff"]].dropna()
            tests.append((k,col,len(t),rho(t[col],t["diff"])))
    pd.DataFrame(tests,columns=["group","contrast","n","rho"]).to_csv(DEST/"sensitivity.csv",index=False)
    c = pd.concat(candidates)
    for model in ["H358","H2122"]:
        for drug in ["Adagrasib","Sotorasib"]:
            c[model+"_"+drug] = ijms(model,drug)["diff"].reindex(c.index).to_numpy()
    c.rename_axis("gene").to_csv(DEST/"candidates.csv")
    print(agreement.round(3).to_string(index=False))
    print(comp.round(3).to_string(index=False))
    print(c.round(3).to_string())


if __name__=="__main__":
    run()


