"""Independently recompute the top-k counts and bulk contrasts in DuckDB."""
import json
import duckdb
import pandas as pd
from discovery import OUT, ROOT, check


def run():
    ref = json.loads((ROOT/"data/reference.json").read_text())
    with duckdb.connect() as db:
        db.execute("SET threads=4")
        for name in ["bulk","rankings","screen","qc","recovery","models"]:
            data = pd.read_csv(OUT/(name+".csv"))
            path = OUT/(name+".parquet")
            data.to_parquet(path, index=False, compression="zstd")
            db.read_parquet(str(path)).create_view(name)
        for label, clause in [("all","TRUE"),("nonessential","NOT essential"),("no_controls","NOT control")]:
            for k in ([10,20,50] if label=="all" else [20]):
                for method in ["activity","expression"]:
                    count = db.execute(f"""
                        SELECT count(*) FROM (
                          SELECT delta FROM screen WHERE {clause}
                          ORDER BY {method} DESC, ens LIMIT {k}
                        ) WHERE delta < -0.5
                    """).fetchone()[0]
                    check(count == ref[f"{label}_{k}"][method], "SQL count mismatch")
        output = db.execute("""
            WITH means AS (
              SELECT model, exposure,
                avg(log_FOSL1) FILTER (WHERE state='resistant') -
                avg(log_FOSL1) FILTER (WHERE state='parental') AS d
              FROM bulk GROUP BY model, exposure
            )
            SELECT model, max(d) FILTER (WHERE exposure='DMSO') AS dmso,
              max(d) FILTER (WHERE exposure='SR-4835') -
              max(d) FILTER (WHERE exposure='DMSO') AS interaction
            FROM means GROUP BY model
        """).fetchall()
        expect = json.loads((OUT/"followup.json").read_text())["bulk"]
        check(len(output)==2, "Missing bulk model")
        for model, state, interaction in output:
            check(abs(state-expect[model]["dmso"])<1e-9 and
                  abs(interaction-expect[model]["interaction"])<1e-9, "Bulk mismatch")
        print("DuckDB confirmed all budget counts and both factorial contrasts.")


if __name__ == "__main__":
    run()
