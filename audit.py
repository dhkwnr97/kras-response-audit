"""Audit the experimental design of three public KRAS G12C studies."""

import csv
import hashlib
import json
from collections import Counter
from itertools import product
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "data" / "samples.csv"
FIELDS = "series sample assay model state exposure time replicate".split()
SC, BULK, SCREEN = "GSE137912", "GSE288707", "GSE275314"
ASSAYS = {SC: "scRNA", BULK: "bulkRNA", SCREEN: "kinome"}


def read_rows(path=SOURCE):
    """Read the curated sample sheet and reject unexpected headers."""
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames != FIELDS:
            raise ValueError("Unexpected sample sheet header.")
        return list(reader)


def audit(rows):
    """Validate this snapshot and summarize the contrasts its design supports."""
    seen = set()
    keys = set()
    for row in rows:
        if set(row) != set(FIELDS) or not all(row.values()):
            raise ValueError("Missing or extra fields.")
        sample = row["sample"]
        if not sample.startswith("GSM") or not sample[3:].isdigit() or sample in seen:
            raise ValueError(f"Invalid or duplicate sample ID: {sample}")
        seen.add(sample)
        if ASSAYS.get(row["series"]) != row["assay"]:
            raise ValueError(f"Unexpected assay or series for {sample}.")
        key = tuple(row[k] for k in FIELDS if k not in {"sample", "assay"})
        if key in keys:
            raise ValueError(f"Duplicate design slot for {sample}.")
        keys.add(key)

    expected = {
        (SC, model, "unspecified", "baseline" if time == "0h" else "ARS-1620", time, "NA")
        for model, time in product(["H358", "H2122", "SW1573"], ["0h", "4h", "24h", "72h"])
    }
    states = ["parental", "resistant"]
    bulk = {}
    for model in ["H358", "LU65"]:
        arms = list(product(states, ["DMSO", "SR-4835"]))
        counts = Counter((r["state"], r["exposure"]) for r in rows
                         if r["series"] == BULK and r["model"] == model)
        bulk[model] = {f"{s}/{e}": counts[s, e] for s, e in arms}
        expected.update((BULK, model, s, e, "24h", rep)
                        for s, e in arms for rep in ["1", "2", "3"])
    for state, drug in zip(states, ["DMSO", "sotorasib"]):
        expected.add((SCREEN, "H358", state, "reference", "T0", "NA"))
        expected.update((SCREEN, "H358", state, drug, "T1", rep) for rep in ["1", "2"])
    if keys != expected:
        raise ValueError(f"Design drift: missing {sorted(expected - keys)}, "
                         f"unexpected {sorted(keys - expected)}.")

    time_counts = Counter((r["model"], r["time"]) for r in rows if r["series"] == SC)
    observed = {(r["state"], r["exposure"]) for r in rows
                if r["series"] == SCREEN and r["time"] == "T1"}
    missing = set(product(states, ["DMSO", "sotorasib"])) - observed
    return {
        "scope": "Metadata only. No expression or perturbation values were analyzed.",
        "samples": len(seen),
        "series_counts": dict(Counter(r["series"] for r in rows)),
        SC: {"model_time_groups": len(time_counts),
             "samples_per_group": sorted(set(time_counts.values())),
             "interpretation": "Describe time trends. No matched vehicle time course is listed."},
        BULK: {"samples_per_arm": bulk,
               "interpretation": "Assess the state-by-SR-4835 contrast within each model."},
        SCREEN: {"missing_endpoint_arms": ["/".join(pair) for pair in sorted(missing)],
                 "state_by_drug_estimable": not missing,
                 "interpretation": "State and exposure are confounded at the endpoint."},
    }


def snapshot(path=SOURCE):
    """Record a line-ending-independent hash of the curated input."""
    result = audit(read_rows(path))
    result["sha256_utf8_lf"] = hashlib.sha256(path.read_text(encoding="utf-8").encode()).hexdigest()
    return result


if __name__ == "__main__":
    print(json.dumps(snapshot(), indent=2, sort_keys=True))
