"""Recalculate the reported gates from the public PlumeScanner development summary."""

import argparse
import csv
from hashlib import sha256
import math
from pathlib import Path


CANDIDATES = ("P3", "P4")
BASELINES = ("P0", "P1")
REQUIRED = {
    "scope", "study_signature", "run_commit", "speed", "size", "scenario", "candidate",
    "reference", "comparison_role", "paired_seeds", "pairs", "candidate_mean_j_over_t",
    "reference_mean_j_over_t", "paired_interval_lower", "paired_interval_upper",
    "practical_threshold_j_over_t", "classification",
}


def compare(row):
    reference = float(row["reference_mean_j_over_t"])
    candidate = float(row["candidate_mean_j_over_t"])
    low, high = (float(row[key]) for key in ("paired_interval_lower", "paired_interval_upper"))
    threshold = 0.01 * reference
    recorded = float(row["practical_threshold_j_over_t"])
    values = (reference, candidate, low, high, recorded)
    if not all(math.isfinite(value) for value in values) or min(reference, candidate) < 0 or low > high:
        raise ValueError("Invalid mean losses or paired interval")
    if not math.isclose(recorded, threshold, rel_tol=1e-12, abs_tol=1e-15):
        raise ValueError("Recorded threshold differs from one percent of the fixed mean loss")

    decision = "unresolved"
    if high < -threshold:
        decision = "improved"
    elif low > threshold:
        decision = "worsened"
    if decision != row["classification"]:
        raise ValueError(f"Recalculated classification differs from the archive: {decision}")
    return reference, candidate, decision


def check(rows):
    cells = {}
    provenance = set()
    for row in rows:
        if row["scope"] != "development_only":
            raise ValueError("Expected a development-only results table")
        provenance.add((row["study_signature"], row["run_commit"]))
        candidate, baseline = row["candidate"], row["reference"]
        if row["scenario"] == "blank" or row["comparison_role"] != "declared_baseline":
            continue
        if candidate not in CANDIDATES or baseline not in BASELINES:
            continue
        condition = (row["speed"], row["size"], row["scenario"])
        comparisons = cells.setdefault(condition, {})
        key = candidate, baseline
        if key in comparisons:
            raise ValueError(f"Duplicate comparison: {condition}, {key}")
        seeds = tuple(int(seed) for seed in row["paired_seeds"].split())
        if len(set(seeds)) != len(seeds) or set(seeds) != set(range(5)) or len(seeds) != int(row["pairs"]):
            raise ValueError(f"Expected the five declared paired development seeds: {condition}, {key}")
        comparisons[key] = (seeds, *compare(row))

    if len(provenance) != 1 or len(cells) != 30:
        raise ValueError("Expected one development run signature and 30 nonblank conditions")

    passes = dict.fromkeys(CANDIDATES, 0)
    corridor_lower = 0
    expected = {(candidate, baseline) for candidate in CANDIDATES for baseline in BASELINES}
    for condition, comparisons in cells.items():
        if comparisons.keys() != expected or len({r[0] for r in comparisons.values()}) != 1:
            raise ValueError(f"Incomplete or unpaired comparisons: {condition}")
        for baseline in BASELINES:
            if comparisons["P3", baseline][1] != comparisons["P4", baseline][1]:
                raise ValueError(f"Inconsistent fixed baseline mean in {condition}: {baseline}")
        for candidate in CANDIDATES:
            left, right = (comparisons[candidate, b] for b in BASELINES)
            if left[2] != right[2]:
                raise ValueError(f"Inconsistent candidate mean in {condition}: {candidate}")
            passes[candidate] += int(left[3] == right[3] == "improved")
        corridor_lower += int(comparisons["P3", "P1"][1] < comparisons["P3", "P0"][1])
    return provenance.pop(), len(cells), passes, corridor_lower


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path, help="public summary.csv")
    parser.add_argument("--expected-sha256", help="optional SHA-256 of the pinned CSV")
    args = parser.parse_args()
    try:
        digest = sha256(args.summary.read_bytes()).hexdigest()
        if args.expected_sha256 and digest != args.expected_sha256.lower():
            raise ValueError(f"CSV SHA-256 mismatch: {digest}")
        with args.summary.open(encoding="utf-8-sig", newline="") as file:
            reader = csv.DictReader(file)
            if not REQUIRED.issubset(reader.fieldnames or []):
                raise ValueError("CSV is missing required development summary columns")
            provenance, conditions, passes, corridor_lower = check(reader)
    except (OSError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.exit(1, f"Audit failed: {error}\n")

    signature, run_commit = provenance
    print(f"CSV SHA-256: {digest}")
    print(f"Archive run commit: {run_commit}")
    print(f"Study signature: {signature}")
    for candidate, count in passes.items():
        print(f"{candidate} met both fixed-baseline gates: {count}/{conditions}")
    print(f"P1 had lower mean loss than P0: {corridor_lower}/{conditions}")


if __name__ == "__main__":
    main()
