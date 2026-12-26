"""Check the complete input tree against a versioned inventory."""
import csv
import sys
from discovery import RAW, ROOT, sha, check

manifest = ROOT / "data/raw_manifest.csv"


def run():
    rows = [(p.relative_to(RAW).as_posix(), str(p.stat().st_size), sha(p))
            for p in sorted(RAW.rglob("*")) if p.is_file()]
    rows.sort()
    if "--initialize" in sys.argv:
        with manifest.open("x", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["relative_path", "bytes", "sha256"])
            writer.writerows(rows)
    with manifest.open(encoding="utf-8") as f:
        check(rows == [tuple(r) for r in list(csv.reader(f))[1:]], "Input inventory mismatch")
    print("Verified files:", len(rows))


if __name__ == "__main__":
    run()
