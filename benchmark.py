"""Evaluate frozen rankings and lock the marker before opening bulk counts."""
import json
import openpyxl
import numpy as np
import pandas as pd
from discovery import ROOT, OUT, RAW, save, check, sha
from replay import evaluate
from cache_io import cached


def sensitizer(value):
    return value < -0.5


def screen():
    sheet = openpyxl.load_workbook(next(RAW.glob("KRAS*/*S2.xlsx")),
                                   data_only=True, read_only=True).active
    it = sheet.values
    h = [next(it) for _ in range(5)]
    check("H358" in h[0][0] and h[1][1] == "DMSO" and h[2][26] == "ave_Rep1_Rep2"
          and h[3][28] == "average phenotype of strongest 3", "Review S2 headers")
    df = pd.DataFrame([(x[0], x[28], x[13]) for x in it if x[0]],
                      columns=["tf", "delta", "vehicle"])
    return df.drop_duplicates("tf", keep=False).set_index("tf").apply(pd.to_numeric, errors="coerce")


def run():
    for name, digest in json.loads((OUT / "lock.json").read_text()).items():
        check(sha(ROOT / name) == digest, f"Changed input: {name}")
    scores = cached("lou", [ROOT/"benchmark.py", next(RAW.glob("KRAS*/*S2.xlsx"))], screen)
    controls = ["PTPN11", "SOS1"]
    print(scores.reindex(controls))
    check((scores.loc[controls, "delta"] < 0).all(), "Check the sign of the phenotype")
    ranks = pd.read_csv(OUT / "rankings.csv")
    df = ranks[ranks.model == "H358"].set_index("tf").join(scores)
    df[~np.isfinite(df.delta)].to_csv(OUT / "unmatched.csv")
    df = df[np.isfinite(df.delta)].copy()
    essentials = pd.read_csv(next(RAW.glob("DepMap/*/*Essentials.csv"))).Essentials.str.split().str[0]
    df["essential"] = df.index.isin(essentials)
    df["control"] = df.index.isin(controls)
    df["hit"] = df.delta.map(sensitizer)
    df["sensitivity"] = -df.delta
    df["stratum"] = sum(m * np.searchsorted(df[c].quantile([1/3, 2/3]), df[c])
                        for m, c in [(3, "baseline"), (1, "degree")])
    cols = ["activity", "expression"]
    for c in cols:
        df[c+"_rank"] = df[c+"_rank"].rank().astype(int)
    rows = df[[c+"_rank" for c in cols]+["hit","essential","control","stratum"]].astype(int)
    rows.columns = cols + list(rows.columns[2:])
    rows = rows.sort_values("activity").to_dict("records")
    save("replay.json", rows)
    info = evaluate(rows)
    save("result.json", info)
    print(info)
    df.to_csv(OUT / "screen.csv")
    df[cols + ["sensitivity","vehicle","degree","baseline"]].corr("spearman").to_csv(OUT/"rho.csv")
    best = df[df[info["preferred"]+"_rank"] <= 20]
    good = best[(best.activity > 0) & best.hit & ~best.essential]
    tf = (good if len(good) else df).sort_values(["activity","ens"], ascending=[False,True]).index[0]
    check(df.at[tf,"activity"] > 0, "No positive program")
    profile = pd.read_csv(OUT/"H358.csv", index_col=0)
    edges = pd.read_csv(OUT/"edges.csv")
    g = edges[edges.source == tf].set_index("target").join(profile, how="inner")
    g["effect"] = (g["72h"] - g["24h"]) * g.weight
    g = g[g.effect > 0].sort_values(["effect","target"], ascending=[False,True])
    arms = {name:g[g.weight == sign].index[:10].tolist() for name,sign in [("up",1),("down",-1)]}
    marker = dict(program=tf, nominated=bool(len(good)), **arms,
                  valid=min(map(len, arms.values())) >= 5)
    print(marker)
    save("marker.json", marker)
    save("marker_lock.json", {"marker":sha(OUT/"marker.json"), "screen":sha(OUT/"screen.csv")})


if __name__ == "__main__":
    run()

