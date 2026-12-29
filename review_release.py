"""Check the external audit using only aggregate statistics and standard Python."""
import csv
import io
import math
from pathlib import Path


def read_table(name):
    path = Path("data/v1.1") / name
    if path.is_file():
        text = path.read_text(encoding="utf-8-sig")
    elif "__file__" not in globals():
        from urllib.request import urlopen
        base = "https://raw.githubusercontent.com/dhkwnr97/kras-response-audit/v1.1.0/"
        with urlopen(base + path.as_posix(), timeout=30) as response:
            text = response.read().decode("utf-8-sig")
    else:
        raise FileNotFoundError(path)
    return list(csv.DictReader(io.StringIO(text)))


def screens():
    for row in read_table("mageck2.csv"):
        print(row["model"], "LFC agreement", round(float(row["published"]), 3),
              "shared calls", row["both"])
    for row in read_table("cross_study.csv"):
        if row["pool"] == "all":
            print(row["model"], row["n"], "genes, rho", round(float(row["rho"]), 3))


def fitness():
    row, = [r for r in read_table("partition.csv") if r["set"] == "all" and r["bins"] == "10"]
    total, between, within = (float(row[k]) for k in ("rho", "between", "within"))
    assert math.isclose(total, between + within)
    print("H2122 rank covariance on the standardized scale", total)
    print("Between-bin component / total", format(between / total, ".1%"))
    print("This ratio is descriptive. The within component is not a residual correlation.")


def pathways():
    rows = read_table("gaps.csv")
    assert len(rows) == 2494
    rows.sort(key=lambda r: float(r["p"]))
    q = 1.0
    discoveries = 0
    for rank in range(len(rows), 0, -1):
        row = rows[rank - 1]
        p = float(row["p"])
        assert 0 < p <= 1
        q = min(q, len(rows) * p / rank)
        assert math.isclose(q, float(row["q"]), abs_tol=1e-10)
        discoveries += q < 0.05
        if row["focus"]:
            print(row["focus"], "p =", p, "q =", round(q, 4))
    print("Minimum adjusted p-value", round(q, 6), "Discoveries", discoveries)
    assert discoveries == 0


if __name__ == "__main__":
    screens()
    fitness()
    pathways()
