# Shulun Gao · Adaptive methane scanning

**Fall 2026 · Undergraduate Research Apprentice Program (URAP)**

I conducted this research in the **BEST Lab at UC Berkeley** under **Professor Alice M. Agogino**. [Faculty and lab profile][best-lab] · [URAP project][urap-project]

I built scan-planning and observation-delivery tools for PlumeScanner and tested when adaptive scanning improved on fixed routes. The results below come from simulated scans and software checks.

[中文导览](README.zh-CN.md) · [Contribution record](docs/contributions.md) · [Reproduce a check](docs/reproduce.md) · [GitHub profile](https://github.com/Shuluun)

## Evidence-gated scanning cleared both fixed baselines in 9 of 30 settings

I built a paired comparison with the same full-field startup, estimator, and 60-second scoring window. The gate required improvement against both fixed full-field scanning (P0) and a fixed corridor (P1). [Study declaration][development-report]

![Development grid by scan time, plume width, and scenario. P3 cleared both fixed baselines in 9 of 30 settings and P4 in 2 of 30.](docs/figures/development-gates.png)

P4 cleared both gates in **2/30** settings. The fixed corridor P1 had lower mean loss than full-field P0 in **30/30**. Each cell in the figure counts the fixed policies for which the adaptive policy cleared the improvement gate. [Recalculate the gates and regenerate the figure](docs/reproduce.md#recalculate-the-development-gate)

**Where adaptation lost.** For a small plume with continuous emission, P3 had **56.17%, 50.66%, and 10.80% higher map loss** than the fixed full scan at the three tested scan times, from fastest to slowest. All three comparisons crossed the study's deterioration threshold. [Paired development table][development-data]

## Fixed and adaptive two-scan policies each confirmed 7 of 12 leaks

I built a planner that can choose its second scan using readings delivered by the first. The archived C3 comparison covered 12 positive and 12 negative synthetic test cases. [C3 report and release][c3-report]

| Outcome | Fixed two-region (F) | Adaptive two-step (A) |
| --- | ---: | ---: |
| Leak confirmations | **7/12** | **7/12** |
| False alarms | 0/12 | 0/12 |
| Restricted mean confirmation delay after READY | **7.912 s** | **9.067 s** |

A miss contributes the full 16-second delay horizon. The software demo checks reading delivery and scan completion receipts. [Run the C3 demo](docs/reproduce.md#run-the-c3-active-sensing-demo)

## Wind drift erased the practical gain in one matched setting

I kept the controller's assumed wind fixed and perturbed the simulated direction by up to 22.5°. The table compares P3 with P0 at the same scan speed across eight paired worlds. [Directional-drift sensitivity][drift]

| Continuous emission, medium plume | P3 / P0 mean online map loss [paired 95% interval] |
| --- | ---: |
| Without drift | **0.8597** [0.8582, 0.8611] |
| With untracked drift | **1.0066** [1.0060, 1.0073] |

Under drift, the interval fell within the exploratory equivalence band of 0.99–1.01. [Sensitivity protocol and results][drift]

## Lookahead increased map loss and decision time in one synthetic case

I compared two information-gain search depths with the evidence-gated policy using a shared synthetic setting and seed. Wall time here measures computation per decision. [Engineering log][p5-report]

| Policy | Change in map loss versus P3 | Mean decision wall time |
| --- | ---: | ---: |
| P3 evidence gate | Reference | 0.214 s |
| P5 depth 1 | +16.33% | 2.122 s |
| P5 depth 2 | +16.88% | 9.006 s |

## STFC archives · Weighted fixed scheduling beat the OU index in MIRICO

I replayed measurement schedules with matched budgets on two public STFC methane archives. At Chilbolton, recent-reading priority reduced reconstruction error **6.34%** at the 50-second setting. In exploratory MIRICO replay, weighted fixed scheduling reduced error **37.49%** relative to round robin. [Datasets, paired intervals, and methods](docs/archive-replays.md)

![Chilbolton recent-reading priority lowered MSE relative to fixed rotation. In exploratory MIRICO replay, weighted fixed scheduling lowered MSE relative to round robin, and Whittle increased MSE relative to weighted fixed.](docs/figures/archive-policy-effects.png)

The OU model predicted a gain for Whittle at the native MIRICO cadence. In the replay, Whittle had **14.22% higher MSE** than weighted fixed scheduling. A shared revisit rule reduced late visits for WFIX and OU-greedy in development. The formal MIRICO evaluation is frozen and pending. [OU model and revisit comparisons](docs/archive-replays.md) · [Redraw the figure](docs/reproduce.md#redraw-the-open-path-archive-comparison)

A separate public infrared recording helped verify the observation extraction pipeline. [Public video diagnostic](docs/archive-replays.md#public-infrared-video-diagnostic)

## My public code and experiment records

| Work | Public commit | Evidence |
| --- | --- | --- |
| Numerical audit | [`bba1653`][audit-commit] | [Invalid loss, pairing and snapshot checks][audit-report] |
| Directed column scan (C2) | [`3c93923`][c2-commit] | [Two routes from the same initial scan and a shared scoring window][c2-report] |
| Two-step active sensing (C3) | [`2eed618`][c3-commit] | [Delivered readings, completion receipts and the historical comparison][c3-report] |
| Known-source observation refresh | [`acd8d60`][refresh-commit] | [When to reuse a reading or request a new scan][refresh-report] |
| Adaptive versus fixed benchmark | [`a5198d0`][development-commit] | [Paired development design, fixed baselines and decision gates][development-report] |
| Scan speed and wind sensitivity | [`2d1e5df`][drift-commit] | [Timing proxy, slow-scan paired controls, and directional-drift replay][drift] |
| Information-gain prototype (P5) | [`be30a5b`][p5-commit] | [One-case loss, decision time and causal replay checks][p5-report] |

The BEST Lab team maintains the PlumeScanner platform. My contributions build on the team’s scanner compiler, estimator, acquisition interfaces, and simulator. Related work by Xilin Yan examines source-strength inference with fixed reading histories. [Xilin Yan’s Analysis PR #16][xilin-source]

[audit-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/bba1653e6d6a328697468a835fa98ec81bb6e693
[audit-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/bba1653e6d6a328697468a835fa98ec81bb6e693/PlumeScanner/docs/reviews/code-review-2026-10-29.md
[c2-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/3c93923493cc592eb5023268e78b21323f2fef0b
[c2-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/3c93923493cc592eb5023268e78b21323f2fef0b/PlumeScanner/docs/scan-order-study.md
[c3-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2eed618c983e1836f79e960cd27befadd6777f8d
[c3-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner/docs/c3-active-sensing/README.md
[refresh-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/acd8d60161d4e53cc7a358b80daac151e9e93770
[refresh-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/acd8d60161d4e53cc7a358b80daac151e9e93770/PlumeScanner/docs/source-activity-refresh.md
[development-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/a5198d0005311136ba93b81dea1961d05a8b9181
[development-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md
[development-data]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv
[drift-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2d1e5df5909367cc058b164677f37290708a335d
[p5-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/be30a5b03d212b9831cbf581c735242444b360a7
[p5-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/be30a5b03d212b9831cbf581c735242444b360a7/PlumeScanner/docs/studies/adaptive-vs-fixed/P5-dev-log.md
[drift]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2d1e5df5909367cc058b164677f37290708a335d/PlumeScanner/docs/studies/adaptive-vs-fixed/exploratory/REPORT.md
[xilin-source]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/pull/16
[best-lab]: https://best.berkeley.edu/best-director-alice-m-agogino/
[urap-project]: https://urapprojects.berkeley.edu/detail.php?id=19091-1
