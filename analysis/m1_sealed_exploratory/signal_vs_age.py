"""EXPLORATORY, not pre-registered: paired day-block intervals for MIX/MIXW vs WFIX and RR
on the already-opened MIRICO sealed segment, reusing the frozen Week 2 code path unchanged.

Writes only to outputs/m1_sealed_exploratory_20261207_001/. Checks that every policy mean equals
the frozen sealed run's policy_m1.csv before writing anything.
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "analysis/m1_tau_index"))
import week2_m1 as w  # noqa: E402

OUT = ROOT / "outputs/m1_sealed_exploratory_20261207_001"
SEALED = ROOT / "outputs/m1_week2_20261206_001/sealed"
PAIRS = [("MIXW", "WFIX"), ("MIX", "WFIX"), ("MIXW", "RR"), ("WFIX", "RR"), ("MIXW", "W-whittle")]
rows_out = []
original = w.contrasts


def capturing_contrasts(matrix, draws, base):
    n = len(w.POLICIES)
    means = matrix.mean(axis=0)
    for cand, ref in PAIRS:
        i, j = w.POLICIES.index(cand), w.POLICIES.index(ref)
        for capped in (0, 1):
            o = capped * n
            point = 100 * (1 - means[o + i] / means[o + j])
            samples = 100 * (1 - draws[:, o + i] / draws[:, o + j])
            lo, hi = np.percentile(samples, [2.5, 97.5])
            rows_out.append(dict(drop_retro4=base["drop_retro4"], stride=base["stride"], period_s=base["period_s"],
                                 capped=capped, candidate=cand, reference=ref, reduction_pct=point,
                                 lo=lo, hi=hi, scored_frames=base["scored_frames"], day_blocks=base["day_blocks"],
                                 m1_candidate=means[o + i], m1_reference=means[o + j]))
    return original(matrix, draws, base)


w.contrasts = capturing_contrasts
frozen = json.loads((ROOT / "outputs/m1_week2_20261206_001/FREEZE.json").read_text(encoding="utf-8"))
window = w.WINDOWS["sealed"]
rows, _ = w.read_rows(w.RAW, window)
params = pd.read_csv(w.PARAMS, float_precision="round_trip")
tables, _ = w.analyze(rows, window, "sealed", frozen["development_anchor_ns"], params)

ref = pd.read_csv(SEALED / "policy_m1.csv").set_index(["drop_retro4", "stride", "capped", "policy"]).m1_ppm2
mine = pd.DataFrame(tables["policy_m1.csv"]).set_index(["drop_retro4", "stride", "capped", "policy"]).m1_ppm2
diff = float((mine - ref.loc[mine.index]).abs().max())
if diff > 1e-15:
    raise SystemExit(f"Policy means differ from the frozen sealed run by {diff}")
with (OUT / "signal_vs_age_exploratory.csv").open("w", newline="", encoding="utf-8") as stream:
    writer = csv.DictWriter(stream, fieldnames=list(rows_out[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows_out)
(OUT / "CHECK.json").write_text(json.dumps(dict(label="EXPLORATORY, not pre-registered", max_abs_m1_diff_vs_frozen=diff,
                                                rows=len(rows_out), bootstrap="frozen Week 2 day-block draws, seed 271828, 1000"),
                                           indent=2), encoding="utf-8")
print("ok", diff, len(rows_out))
