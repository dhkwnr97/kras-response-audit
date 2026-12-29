"""Quantify fitness gradients and shared-control coupling on the matched gene set."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from heterogeneity import DEST, FOCUS, IJMS, OUT, check, ijms, np, pd, rho, sha


def partition(frame, n=10):
    """Partition Spearman's rho exactly using one set of pooled midranks."""
    x = frame.dropna(subset=["fitness", "geo", "diff"]).copy()
    r = x[["geo", "diff"]].rank()
    z = (r - r.mean()) / r.std(ddof=0)
    group = pd.qcut(x.fitness, n, labels=False, duplicates="drop")
    center = z.groupby(group).transform("mean")
    residual = z - center
    between = (center.geo * center["diff"]).mean()
    within = (residual.geo * residual["diff"]).mean()
    total = rho(x.geo, x["diff"])
    check(np.isclose(between + within, total), "Rank covariance mismatch")
    bins = z.groupby(group).mean().assign(size=group.value_counts())
    return [len(x), total, between, within], bins


def same_vehicle(a, b):
    """Check the shared reference before decomposing the cross-drug correlation."""
    b = b.loc[a.index]
    check(np.allclose(a.vehicle, b.vehicle, atol=1e-8, rtol=0), "Distinct vehicles")
    d, s, v = a.drug, b.drug, a.vehicle
    denom = (d-v).std() * (s-v).std()
    terms = np.array([d.cov(s), -d.cov(v), -s.cov(v), v.var()]) / denom
    total = (d-v).corr(s-v)
    check(np.isclose(terms.sum(), total), "Shared reference mismatch")
    return [len(a), rho(d,s), rho(a["diff"],b["diff"]), *terms, total]


def figure(x, bins):
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.5), layout="constrained")
    dark, orange, slate = "#11646a", "#ba4a25", "#263d55"
    groups = [x, x.loc[x.tf]]
    labels = ["All matched genes", "Without common essentials", "With Chronos data",
              "Within Chronos deciles"]
    vals = pd.read_csv(DEST/"decomposition.csv").set_index("group")
    for i, (title, keys, col) in enumerate([("Genes", ["all","excluding_essentials"], dark),
                                             ("Regulators", ["TF","TF_nonessential"], orange)]):
        scores = [*vals.loc[keys,"geo_ijms"], *vals.loc[keys[0],["raw_subset","within10"]]]
        ax[0].barh(np.arange(4)+i*.35,scores,height=.31,label=title,color=col)
    ax[0].set_yticks(np.arange(4)+.175, labels)
    ax[0].set_xlim(-.45,0)
    ax[0].invert_yaxis()
    ax[0].set_title("A   Screen agreement")
    ax[0].set_xlabel("Spearman or residual rank correlation")
    ax[0].legend(loc="upper left", bbox_to_anchor=(0,-.21),ncol=2,frameon=False)
    for key, name, color in [("geo","GEO",dark),("diff","IJMS",orange)]:
        ax[1].plot(bins.index+1,bins[key],marker="o",color=color,label=name)
    ax[1].set_title("B   Basal fitness gradient")
    ax[1].set_xlabel("Chronos decile (1 = strongest dependency)")
    ax[1].set_ylabel("Mean standardized rank")
    ax[1].legend(frameon=False)
    for i, (group,color) in enumerate(zip(groups,[dark,orange])):
        scores = [rho(group.geo,group[k]) for k in ["drug","vehicle","diff"]]
        ax[2].bar(np.arange(3)+i*.36,scores,width=.32,color=color)
    ax[2].set_xticks(np.arange(3)+.18,["Drug","Vehicle","Difference"])
    ax[2].set_title("C   IJMS score components")
    ax[2].set_ylabel("Spearman correlation with GEO")
    ax[2].set_ylim(-.55,.55)
    for panel in ax:
        panel.spines[["top","right"]].set_visible(False)
        panel.tick_params(labelsize=9)
        panel.axhline(0,color=slate,lw=.7) if panel is not ax[0] else None
    fig.suptitle("H2122 under adagrasib   |   17,160 matched genes and 201 regulators",
                 fontsize=15,weight="bold",color=slate)
    fig.savefig(DEST/"diagnostics.png",dpi=170)
    plt.close(fig)


def run():
    x = pd.read_parquet(DEST/"h2122.parquet")
    check(sha(IJMS)=="a3ae9c7a4210fa58ea0a880e41348a8c1ec0c092cbe15be537fe8d79aa9f31b1","S1 changed")
    check(len(x)==17160 and x.tf.sum()==201 and x.index.is_unique,"Wrong set")
    rows = []
    for name, group in [("all",x), ("TF",x[x.tf])]:
        for n in [10,20]:
            fields, bins = partition(group,n)
            rows.append([name,n,*fields])
            if name=="all" and n==10:
                bins.to_csv(DEST/"fitness_bins.csv",index_label="zero_based_bin")
                figure(x,bins)
    parts = pd.DataFrame(rows,columns="set bins n rho between within".split())
    parts.to_csv(DEST/"partition.csv",index=False)
    print(parts.to_string(index=False))
    shared = []
    for model in ["H2122","H358"]:
        a,b = [ijms(model,d) for d in ["Adagrasib","Sotorasib"]]
        shared.append([model,*same_vehicle(a,b)])
    frame = pd.DataFrame(shared, columns=("model n arm_rho difference_rho drug_cov minus_ada_vehicle "
                                          "minus_sot_vehicle vehicle_var pearson").split())
    frame.to_csv(DEST/"shared_control.csv",index=False)
    print(frame.to_string(index=False))
    x.groupby("essential")[["geo","drug","vehicle","diff"]].median().to_csv(DEST/"medians.csv")
    x[["drug","vehicle","diff"]].describe().to_csv(DEST/"score_scale.csv")
    # These examples were inspected during exploration. They are not validation controls.
    x.loc[FOCUS+["KEAP1","NF1","PTEN"]].to_csv(DEST/"examples.csv")
    link = pd.read_csv(OUT/"screen.csv").query("model == 'H358'").set_index("tf").loc[FOCUS]
    for d in ["Adagrasib","Sotorasib"]:
        t = ijms("H358",d)
        link[d] = t["diff"]
        link[d+"_arm"] = t.drug
    link[["expression_rank","activity_rank","delta","Adagrasib","Adagrasib_arm",
          "Sotorasib","Sotorasib_arm"]].to_csv(DEST/"h358_review.csv")


if __name__=="__main__":
    run()
