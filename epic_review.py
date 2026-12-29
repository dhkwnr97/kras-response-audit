"""Cross-study, cross-compound comparisons on overlapping NSCLC models."""
import csv
import json
import numpy as np
import pandas as pd
from validation import ROOT, V, W, OUT, RAW, check, sha, score
from heterogeneity import DEP, ESS, FOCUS, ijms, rho
from public_extension import REPORT, center, gene_sets
from cache_io import cached
from benchmark import screen

FILES = V/"GSE246804"
GENE = FILES/"GSE246804_geneData.txt.gz"
GUIDE = FILES/"GSE246804_sgRNAData.txt.gz"
MODELS = {"H23":("NCI-H23",7681639),"HCC44":("HCC-44",7681647)}
MODEL_IDS = {"H23":"ACH-000900","HCC44":"ACH-000667","H358":"ACH-000860",
             "H2030":"ACH-000521","H2122":"ACH-000311"}


def unique_genes(series):
    return series[~series.index.duplicated(keep=False)]


def pool_lfc(x):
    def lc(k):
        return np.log2(1 + 1e6*x[k]/x.groupby("POOL_NAME")[k].transform("sum"))
    return lc("SAMPLE_COUNT") - lc("CONTROL_SAMPLE_COUNT")


def load_epic():
    def relevant(name):
        return (name.AGENT_NAME=="FVH342") & name.BIOSPECIMEN_NAME.str.startswith(("NCI-H23_","HCC-44_"))
    cols = ("CRISPR_NAME Gene SAMPLE_NAME BIOSPECIMEN_NAME POOL_NAME AGENT_NAME DOSAGE "
            "DOSAGE_UNIT SAMPLE_COUNT CONTROL_SAMPLE_COUNT CONTROL_COMPOUND_NAME COLLECTION_TIME "
            "XTreatment_Control_LogFC SAMPLE_SMF_ID CONTROL_SAMPLE_SMF_ID").split()
    rows = []
    for chunk in pd.read_csv(GUIDE,sep="\t",chunksize=200000,usecols=cols,keep_default_na=False,
                             dtype={"DOSAGE":str}):
        rows.append(chunk[relevant(chunk)].copy())
    g = pd.concat(rows,ignore_index=True)
    check(g.CONTROL_COMPOUND_NAME.str.startswith("DMSO").all() and g.DOSAGE.eq("750").all()
          and g.COLLECTION_TIME.eq(504).all(), "Check treatment metadata")
    check((g[["SAMPLE_COUNT","CONTROL_SAMPLE_COUNT"]]>=0).all().all(), "Negative counts")
    qc = g.groupby(["BIOSPECIMEN_NAME","POOL_NAME","DOSAGE_UNIT"]).agg(
        guides=("Gene","size"), genes=("Gene","nunique"), treated=("SAMPLE_COUNT","sum"),
        control=("CONTROL_SAMPLE_COUNT","sum"), drugs=("SAMPLE_SMF_ID","nunique"),
        controls=("CONTROL_SAMPLE_SMF_ID","nunique"))
    check(len(qc)==6 and (qc.drugs==1).all() and (qc.controls==1).all(),"Unexpected EPIC layout")
    qc.to_csv(REPORT/"epic_qc.csv")
    paper = pd.read_csv(GENE,sep="\t",keep_default_na=False)
    paper = paper[relevant(paper)]
    result = []
    for model,(name,_) in MODELS.items():
        d = g[g.BIOSPECIMEN_NAME.str.startswith(name+"_")].copy()
        check(d.POOL_NAME.nunique()==3, "Missing pool")
        d["effect"] = pool_lfc(d)
        d = d[~d.duplicated(["POOL_NAME","CRISPR_NAME"],keep=False) & d.Gene.ne("")]
        groups = d.groupby(["Gene","POOL_NAME"])
        y = groups.agg(epic=("effect","median"),guides=("effect","size"),
                       supplied=("XTreatment_Control_LogFC","median")).reset_index()
        y = unique_genes(y.set_index("Gene"))
        ref = paper[paper.BIOSPECIMEN_NAME.str.startswith(name+"_")]
        ref = unique_genes(ref.set_index("Gene")["XTreatment_Control_LogFC.med"]).astype(float)
        y = y[y.guides>=3].join(ref.rename("author"),how="inner")
        y.index.name = "gene"
        result.append(y.assign(model=model))
    return pd.concat(result).reset_index()


def chronos_table():
    ids = {v:k for k,v in MODEL_IDS.items()}
    models = pd.read_csv(DEP/"Model.csv",index_col="ModelID")
    with (DEP/"CRISPRGeneEffect.csv").open(newline="") as src:
        it = csv.reader(src)
        header = [h.split(" (")[0] for h in next(it)[1:]]
        table = {}
        for row in it:
            if row[0] in ids:
                model = ids[row[0]]
                check(models.at[row[0],"StrippedCellLineName"] in (model,"NCI"+model),"ID mismatch")
                table[model] = unique_genes(pd.to_numeric(pd.Series(row[1:],index=header),errors="coerce"))
    return pd.DataFrame(table)


def main():
    REPORT.mkdir(exist_ok=True,parents=True)
    check(sha(GENE)=="0e663094c3fbd0a93ad08a9267058e115e5927b3a20904efa9693527bfc96e4d"
          and sha(GUIDE)=="7d6d300d7b8e9b31a39f635935573e3c585c42d22eff77a13cb85b9ab70e4ce2","EPIC drift")
    check(sha(V/"inventory.csv")==json.loads((W/"lock.json").read_text())["inventory"],"GEO drift")
    inputs = json.loads((ROOT/"secondary_snapshot.json").read_text())["inputs"]
    for file in [ESS,DEP/"Model.csv",DEP/"CRISPRGeneEffect.csv"]:
        check(sha(file)==inputs[file.relative_to(RAW).as_posix()]["sha256"],"DepMap mismatch")
    epic = cached("epic", [GENE,GUIDE,ROOT/"epic_review.py"],load_epic)
    chronos = chronos_table()
    ess = pd.read_csv(ESS).Essentials.str.split().str[0]
    all_sets = {**gene_sets("GO_Biological_Process_2025"),**gene_sets("MSigDB_Hallmark_2020")}
    terms = ["Mitochondrial Translation (GO:0032543)","Oxidative Phosphorylation"]
    cross, follow, candidates = [], [], []
    for model,(name,start) in {**MODELS,"H2030":("",7681619),"H2122":("",7681629),"H358":("",0)}.items():
        if start:
            f = score(start).effect.rename("GEO").to_frame()
        else:
            f = cached("lou",[ROOT/"benchmark.py",next(RAW.glob("KRAS*/*S2.xlsx"))],screen).delta.rename("Lou").to_frame()
        if model in MODELS:
            ep = epic[epic.model==model].set_index("gene")
            f = f.join(ep[["epic","author","supplied","POOL_NAME"]],how="inner")
            check(len(f)>12000 and f.index.is_unique, "Low EPIC overlap")
            for pool,y in [("all",f),*list(f.groupby("POOL_NAME"))]:
                v = y.join(chronos[model].rename("fit")).dropna()
                g = pd.qcut(v.fit,10,labels=False)
                s = y[~y.index.isin(ess)]
                cross.append(dict(model=model,pool=pool,n=len(y),rho=rho(y.GEO,y.epic),
                                  author_rho=rho(y.GEO,y.author),epic_check=rho(y.epic,y.author),
                                  supplied_check=rho(y.supplied,y.author),nonessential_n=len(s),
                                  nonessential=rho(s.GEO,s.epic),matched=len(v),baseline=rho(v.GEO,v.epic),
                                  residual=center(v.GEO,g).corr(center(v.epic,g))))
            f.to_parquet(REPORT/f"{model}_matched.parquet")
            f = f[["GEO","epic"]]
        if model in ["H358","H2122"]:
            for d in ["Adagrasib","Sotorasib"]:
                f = f.join(ijms(model,d)["diff"].rename("IJMS_"+d),how="inner")
        candidates.append(f.reindex(FOCUS).rename_axis("gene").assign(model=model))
        f = f.join(chronos[model].rename("fit")).dropna()
        for group,s in [("all",f),("without_essentials",f[~f.index.isin(ess)]),("essential",f[f.index.isin(ess)])]:
            bins = pd.qcut(s.fit,10,labels=False)
            for col in s.columns.drop("fit"):
                z = center(-s[col],bins)
                for term in terms:
                    x = z[z.index.isin(all_sets[term])]
                    follow.append([model,group,col,term,len(x),x.mean()])
    tab = pd.DataFrame(cross)
    tab.to_csv(REPORT/"cross_study.csv",index=False)
    print(tab.round(3).to_string(index=False))
    pd.concat(candidates).to_csv(REPORT/"four_genes.csv")
    t = pd.DataFrame(follow,columns="model group study term n depletion".split())
    t.to_csv(REPORT/"mitochondria.csv",index=False)
    print(t.pivot(index=["model","study"],columns=["term","group"],values="depletion").round(3).to_string())


if __name__=="__main__":
    main()
