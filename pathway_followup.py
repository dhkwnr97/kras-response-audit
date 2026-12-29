"""Check pathway discordance against fitness and essentiality matched gene sets."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse, stats
from public_extension import REPORT, LIB, SEED, gene_sets, check

B = 199999


def conditional(key):
    sets = gene_sets(key)
    x = pd.read_parquet(REPORT/"regions.parquet").sort_index()
    x = x[x.index.isin(set.union(*sets.values()))].copy()
    groups = x["bin"]*2 + x.essential.astype(int)
    x["gap"] = x.geo_z - x.ijms_z
    v = (x.gap - x.groupby(groups).gap.transform("mean")).to_numpy()
    lookup = dict(zip(x.index,range(len(x))))
    names, ids = [], []
    for name, genes in sets.items():
        a = sorted(lookup[g] for g in genes if g in lookup)
        if 15 <= len(a) <= 500:
            names.append(name)
            ids.append(a)
    size = np.array(list(map(len,ids)))
    a = sparse.csr_matrix((np.ones(size.sum()),np.concatenate(ids),np.r_[0,size.cumsum()]),
                          shape=(len(ids),len(x)))
    rng = np.random.default_rng(SEED)
    obs = a @ v
    hits = np.zeros(len(obs),dtype=int)
    blocks = [np.flatnonzero(groups.to_numpy()==i) for i in sorted(groups.unique())]
    for start in range(0,B,64):
        tmp = np.empty((len(x),min(64,B-start)))
        for block in blocks:
            tmp[block] = rng.permuted(np.broadcast_to(v[block,None],(len(block),tmp.shape[1])),axis=0)
        hits += (np.abs(a@tmp)>=np.abs(obs[:,None])-1e-10).sum(axis=1)
    return pd.DataFrame(dict(library=key,term=names,matched_gap=obs/size,p_perm=(hits+1)/(B+1)))


def plot():
    t = pd.read_csv(REPORT/"mitochondria.csv").query("group=='all'")
    d = t.pivot(index=["model","study"],columns="term",values="depletion")
    d = d.reindex([("H2122","GEO"),("H2122","IJMS_Adagrasib"),("H2122","IJMS_Sotorasib"),
                   ("H23","GEO"),("H23","epic"),("HCC44","GEO"),("HCC44","epic"),("H2030","GEO"),
                   ("H358","Lou"),("H358","IJMS_Adagrasib"),("H358","IJMS_Sotorasib")])
    check(np.isfinite(d.to_numpy()).all(),"Missing study")
    names = dict(GEO="TKOv3   /   adagrasib",epic="EPIC   /   KRASG12Ci1",
                 IJMS_Adagrasib="H3   /   adagrasib",IJMS_Sotorasib="H3   /   sotorasib",
                 Lou="CRISPRi   /   ARS-1620")
    fig,ax = plt.subplots(figsize=(9,6.5))
    fig.subplots_adjust(top=.78,left=.45,bottom=.14,right=.96)
    ax.imshow(d,cmap="RdBu",vmin=-1.45,vmax=1.45,aspect="auto")
    ax.set_yticks(range(len(d)),[f"{m}    {names[k]}" for m,k in d.index],fontsize=10)
    ax.set_xticks([0,1],["Mitochondrial\ntranslation","Oxidative\nphosphorylation"],fontsize=11)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=8)
    ax.spines[:].set_visible(False)
    for i in [2,4,6,7]:
        ax.axhline(i+.5,color="white",lw=3)
    for (i,j),z in np.ndenumerate(d.to_numpy()):
        ax.text(j,i,f"{z:+.2f}",ha="center",va="center",color="white" if abs(z)>.88 else "#152e43")
    fig.text(.05,.933,"Mitochondrial pathways vary across screens",fontsize=17,weight="bold",color="#152e43")
    fig.text(.05,.89,"Mean standardized depletion rank after centering within Chronos deciles",fontsize=11)
    fig.text(.05,.075,"Blue indicates stronger relative depletion. Red indicates weaker relative depletion.",fontsize=10)
    fig.text(.05,.04,"Each model uses its own matched genes. H3 scores are differences in transformed enrichment.",fontsize=9)
    fig.savefig(REPORT/"pathways.png",dpi=165)
    plt.close(fig)


if __name__=="__main__":
    plot()
    t = pd.concat([conditional(k) for k in LIB],ignore_index=True)
    check(len(t)==2494,"Changed tests")
    t["q_perm"] = stats.false_discovery_control(t.p_perm.to_numpy(),method="bh")
    t.sort_values("p_perm").to_csv(REPORT/"conditional.csv",index=False)
    print(t.nsmallest(10,"p_perm").to_string(index=False))
    print(t[t.term.eq("Oxidative Phosphorylation")].to_string(index=False))
    print("Terms at q < 0.05",int((t.q_perm<.05).sum()))

