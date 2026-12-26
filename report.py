"""Generate a publication summary and private diagnostic plots."""
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from discovery import ROOT, OUT, check

navy, teal, orange = "#122D48", "#067E79", "#BA4E24"
plt.rcParams.update({"text.color":navy, "axes.labelcolor":navy, "axes.spines.top":False,
                     "axes.spines.right":False, "font.size":10, "axes.titleweight":"bold"})


def run():
    ref = json.loads((ROOT/"data/reference.json").read_text())
    check(ref == json.loads((OUT/"result.json").read_text()), "Benchmark changed")
    df = pd.read_csv(OUT/"screen.csv").set_index("tf")
    a, b = df.activity_rank <= 20, df.expression_rank <= 20
    short = df[a | b].copy()
    short["list"] = np.where((a & b)[a | b], "both", np.where(a[a | b],"activity","expression"))
    short.to_csv(OUT/"shortlist.csv")
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    fig.subplots_adjust(left=.07, right=.97, bottom=.18, top=.73, wspace=.32)
    fig.text(.07,.90,"H358   /   ARS-1620     ?     192 transcription factors",color=teal,weight="bold")
    fig.text(.07,.81,"Activity ranking did not improve recovery at a budget of 20",size=17,weight="bold")
    ax = axes[0]
    for col, label, color, offset in [("expression","RNA change",navy,-.18),("activity","Activity",teal,.18)]:
        vals = [ref[f"all_{k}"][col] for k in (10,20,50)]
        bars = ax.bar(np.arange(3)+offset,vals,width=.34,label=label,color=color)
        ax.bar_label(bars,padding=3)
    ax.set(xticks=range(3),xticklabels=["10","20","50"],ylim=(0,3),yticks=[0,1,2],
           xlabel="Number selected",ylabel="Sensitizers recovered")
    ax.legend(frameon=False,ncol=2,loc="upper left")
    ax = axes[1]
    x,y = df.expression_rank,df.activity_rank
    ax.scatter(x,y,s=10,color="#BBCBD6")
    ax.axvline(20,ls=":",color=teal)
    ax.axhline(20,ls=":",color=teal)
    for tf in df.index[df.hit]:
        ax.scatter(x[tf],y[tf],s=35,color=orange)
        ax.annotate(tf,(x[tf],y[tf]),xytext=(-5 if x[tf]>100 else 6,5),
                    ha="right" if x[tf]>100 else "left", textcoords="offset points",size=9)
    ax.set(xlim=(0,197),ylim=(197,-10),xlabel="RNA rank (1 is best)",ylabel="Activity rank (1 is best)")
    fig.savefig(ROOT/"data/comparison.png",dpi=170)
    plt.close(fig)
    fig,axes = plt.subplots(2,2,figsize=(13,9),layout="constrained")
    bulk = pd.read_csv(OUT/"bulk.csv")
    for i,model in enumerate(["LU65","H358"]):
        ax=axes[0,i]
        for j,(state,drug) in enumerate([("parental","DMSO"),("resistant","DMSO"),
                                         ("parental","SR-4835"),("resistant","SR-4835")]):
            v=bulk.loc[(bulk.model==model)&(bulk.state==state)&(bulk.exposure==drug),"log_FOSL1"]
            ax.scatter(j+np.linspace(-.06,.06,3),v,color=[navy,teal][j%2])
            ax.hlines(v.mean(),j-.17,j+.17,color=orange)
        ax.set(title=model+"   /   exploratory RNA", ylabel="FOSL1 log2(normalized count + 1)",
               xticks=range(4),xticklabels=["P / DMSO","R / DMSO","P / SR-4835","R / SR-4835"])
    ax=axes[1,0]
    for r in pd.read_csv(OUT/"models.csv").itertuples():
        ax.scatter(r.baseline,r.response,color=teal)
        ax.annotate(r.CellLineName,(r.baseline,r.response),xytext=(4,4),textcoords="offset points",size=8)
    ax.margins(.18)
    ax.set(title="Sotorasib   /   11 lung models",xlabel="Baseline FOSL1 (DepMap)",ylabel="PRISM log fold change")
    ax=axes[1,1]
    for (model,arm),g in pd.read_csv(OUT/"recovery.csv").groupby(["model","arm"]):
        ax.plot(g.day.str[3:].astype(int),g.difference,marker="o",label=model+" "+arm)
    ax.axvline(3,color="grey",ls=":")
    ax.legend(frameon=False)
    ax.set(title="Separate withdrawal experiment",xlabel="Day",ylabel="Withdrawal minus continued (day 0 units)")
    fig.savefig(OUT/"diagnostics.png",dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
