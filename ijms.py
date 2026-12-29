"""Check cross-drug transport using the four complete IJMS score sheets."""
from validation import V,W,ROOT,OUT,sha,check,pd,np,spearmanr,json

def run():
    check(sha(ROOT/"docs/v1.1/IJMS.md")=="03f85b39c1d1ea94ca05aa8b699e8580e88b7612af0cb4c60795678165edbd1f","Changed plan")
    book=V/"IJMS2026/tables/Table S1.xlsx"
    check(sha(W/"H2122.csv")==json.loads((W/"lock.json").read_text())["H2122"],"H2122 drift")
    check(sha(OUT/"rankings.csv")==json.loads((ROOT/"docs/v4/discovery_lock.json").read_text())["work/rankings.csv"],"H358 drift")
    ranks=pd.read_csv(OUT/"rankings.csv").query("model=='H358'").set_index("tf")
    rows=[]
    for model,rank in [("H358",ranks.rename(columns={"expression":"RNA","activity":"Activity"})),
                       ("H2122",pd.read_csv(W/"H2122.csv",index_col=0))]:
        for drug in ["Sotorasib","Adagrasib"]:
            df=pd.read_excel(book,sheet_name=f"Score_{model}_{drug}").dropna(subset=["Gene"])
            df=df.drop_duplicates("Gene",keep=False).set_index("Gene").sort_index()
            df=df[np.isfinite(df.Score_diff)].copy()
            check(np.allclose(df.iloc[:,0]-df.Score_DMSO,df.Score_diff,atol=0.001),"Score sign")
            df["tail"]=df.Score_diff.rank(method="first")<=len(df)//20
            matched=rank.join(df,how="inner").sort_index()
            if model=="H2122" and drug=="Adagrasib":
                old=pd.read_csv(W/"H2122_joined.csv",index_col=0)
                both=matched.join(old[["effect"]],how="inner")
                print("Screen agreement",len(both),spearmanr(both.effect,both.Score_diff).statistic)
            for method in ["RNA","Activity"]:
                a=matched.sort_values(method,ascending=False,kind="stable")
                rows.append([model,drug,method,len(df),len(a),a["tail"].sum(),
                             spearmanr(a[method],-a.Score_diff).statistic,a["tail"].iloc[:20].sum()])
    result=pd.DataFrame(rows,columns="model drug method genes n hits rho k20".split())
    print(result.to_string(index=False))
    result.to_csv(W/"ijms.csv",index=False)

if __name__=="__main__":
    run()
