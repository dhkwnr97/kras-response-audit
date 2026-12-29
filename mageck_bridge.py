"""Run MAGeCK2 on replicated TKOv3 endpoints and check published effect estimates."""
import os

import subprocess
import sys
import openpyxl
import pandas as pd
from heterogeneity import MODELS, FOCUS, AUTHOR, DEST, ROOT, OUT, V, read, check, sha, rho, json, published
from public_extension import REPORT

TOOL = OUT/"tools/mageck2-0.4.0"


def count_frame(x):
    ids = x.index.to_series()
    gene = ids.str.extract(r"^(.+?)_exon_",expand=False)
    valid = gene.notna() & ~ids.str.split("_").str[-1].duplicated(keep=False)
    out = x[valid].copy()
    out.insert(0,"Gene",gene[valid])
    return out.rename_axis("sgRNA")


def main():
    check(sha(V/"inventory.csv")==json.loads((OUT/"v1.1/lock.json").read_text())["inventory"],"Manifest drift")
    check(sha(AUTHOR)=="94ea7af154e12e48c63be4327af2c179219bc59ee3e4329eaf9ed1219233bff2","Workbook drift")
    env = os.environ.copy()
    if TOOL.exists():
        check(sha(TOOL.parent/"mageck2-0.4.0.tar.gz")=="0c3df99097958613c0e160e6c25a417d6d098b864c904baf917e8f042ce2dec1","Source drift")
        env["PYTHONPATH"] = str(TOOL)
        env["PATH"] = str(TOOL/"rra/bin")+os.pathsep+env["PATH"]
        cmd = [sys.executable,"-B",str(TOOL/"bin/mageck2")]
    else:
        from importlib.metadata import version
        check(version("mageck2")=="0.4.0","Require MAGeCK2 0.4.0")
        cmd = ["mageck2"]
    env["MAGECK2_RRA_IMPL"] = "python"

    book = openpyxl.load_workbook(AUTHOR,read_only=True,data_only=True)
    summary,genes = [],[]
    for model in ["H2122","H23","HCC44","H2030"]:
        directory = REPORT/"mageck2"/model
        directory.mkdir(parents=True,exist_ok=True)
        counts = count_frame(read("GSE240110",MODELS[model],4))
        counts.columns = ["Gene","vehicle1","vehicle2","drug1","drug2"]
        counts.to_csv(directory/"counts.tsv",sep="\t")
        args = ["test","-k","counts.tsv","-t","drug1,drug2","-c","vehicle1,vehicle2",
                "--remove-zero","none","--norm-method","median","--gene-lfc-method","median","-n","audit"]
        with (directory/"run.log").open("w") as log:
            subprocess.run(cmd+args,env=env,cwd=directory,stdout=log,stderr=subprocess.STDOUT,check=True)
        a = pd.read_csv(directory/"audit.gene_summary.txt",sep="\t",index_col=0,keep_default_na=False)
        a = a[["neg|lfc","neg|fdr"]].astype(float).rename(columns={"neg|lfc":"new","neg|fdr":"new_fdr"})
        sheet, = [s for s in book if s.title.startswith(model+" ")]
        b,_ = published(sheet)
        x = a.join(b,how="inner")
        check(x.index.is_unique and len(x)>15000, "Unexpected coverage")
        row = dict(model=model,guides=len(counts),n=len(x),published=rho(x.new,x.lfc),
                   published_calls=int((x.fdr<=.05).sum()),new_calls=int((x.new_fdr<=.05).sum()),
                   both=int(((x.new_fdr<=.05)&(x.fdr<=.05)).sum()))
        if model != "H2030":
            comp = pd.read_parquet(DEST/"h2122.parquet" if model=="H2122" else REPORT/f"{model}_matched.parquet")
            t = a.join(comp,how="inner")
            target,old = ("diff","geo") if model=="H2122" else ("epic","GEO")
            row.update(shared=len(t),before=rho(t[old],t[target]),after=rho(t.new,t[target]))
        print(row,flush=True)
        summary.append(row)
        genes.append(x.reindex(FOCUS).rename_axis("gene").assign(model=model))
    book.close()
    pd.DataFrame(summary).to_csv(REPORT/"mageck2.csv",index=False)
    pd.concat(genes).to_csv(REPORT/"mageck_candidates.csv")


if __name__=="__main__":
    main()


