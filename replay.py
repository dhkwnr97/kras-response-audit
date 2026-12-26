"""Replay a fixed-budget comparison with no third-party dependencies."""
import json
import random
import sys
from collections import Counter, defaultdict
from pathlib import Path


def evaluate(rows):
    n = len(rows)
    if n < 50:
        raise ValueError("At least 50 rows are needed for the full budget grid.")
    for key in ("activity", "expression"):
        if sorted(r[key] for r in rows) != list(range(1, n + 1)):
            raise ValueError("Each ranking must be a permutation.")
    if any(r["hit"] not in (0, 1) for r in rows):
        raise ValueError("Expected binary hits.")
    result = {"n": n, "hits": sum(r["hit"] for r in rows)}
    for label, pool in [("all", rows), ("nonessential", [r for r in rows if not r["essential"]]),
                        ("no_controls", [r for r in rows if not r["control"]])]:
        if len(pool) < 20:
            raise ValueError("The restricted cohort is too small.")
        for k in ([10, 20, 50] if label == "all" else [20]):
            a, b = [sum(r["hit"] for r in sorted(pool, key=lambda r: r[key])[:k])
                    for key in ("activity", "expression")]
            result[f"{label}_{k}"] = dict(activity=a, expression=b, gain=a-b,
                                           gain_pp=100*(a-b)/k)
    groups = defaultdict(list)
    for row in rows:
        groups[row["stratum"]].append(row["hit"])
    target = Counter(r["stratum"] for r in rows if r["activity"] <= 20)
    rng = random.Random(20261226)
    draws = sorted(sum(sum(rng.sample(groups[g], k)) for g, k in sorted(target.items()))
                   for _ in range(10000))
    result["matched"] = dict(mean=sum(draws)/len(draws), lower=draws[249], upper=draws[9749])
    result["descriptive"] = n < 100 or result["hits"] < 5
    result["preferred"] = "activity" if (not result["descriptive"] and
        result["all_20"]["gain"] >= 2 and result["nonessential_20"]["gain"] > 0) else "expression"
    return result


if __name__ == "__main__":
    print(json.dumps(evaluate(json.loads(Path(sys.argv[1]).read_text())), indent=2))
