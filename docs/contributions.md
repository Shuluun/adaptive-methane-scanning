# Published contribution record

[Portfolio home](../README.md) · [Reproduce a check](reproduce.md) · [中文导览](../README.zh-CN.md)

The links below are pinned to exact public revisions in the PlumeScanner team repository. A commit page provides the author and code changes. A report explains the method, result, and available checks. These records cover contributions on research branches.

## Numerical audit and verification

I reviewed the numerical assumptions behind the scanner comparisons and added checks for invalid losses, incompatible paired inputs, and state snapshots. The work made it easier to distinguish a real policy difference from an evaluation error. The audit documents the tested contracts and remaining limitations. [Authored commit][audit-commit] · [Audit report][audit-report]

## C2 · Scan-order planning

I implemented directed column routing, route replay, and a portable runner that executes two routes from the same prepared state. Its preselected synthetic case charges an 8 s action budget and evaluates the routes over a common 12 s window. The published Windows release reports 159 passing scoped tests. That verification concerns the single-case demo and the relevant scanner regressions. [Authored commit][c2-commit] · [Demo setup and verification][c2-report]

## C3 · Two-step active sensing

I packaged a finite Bayesian planner with a guarded interface that accepts readings when delivered, checks completion receipts, and uses the actual first-scan result to pick the second action. In the historical comparison on 24 synthetic test bases, fixed and adaptive methods each confirmed 7 of 12 leak cases and raised 0 false alarms in 12 negative cases. Their mean capped confirmation delays were 7.912 s and 9.067 s respectively. The release demo checks interface behavior. [Authored commit][c3-commit] · [Historical results and run instructions][c3-report]

## Known-source observation refresh

I connected a known-source activity model with a fresh-reading request. The adapter can reuse a timely reading, request a new scan when both the deadline and full-scan budget permit it, and record measurement acceptance separately from scan completion. The published branch documents the observation and receipt contract. The activity weight depends on a specified prior and two declared models. [Authored commit][refresh-commit] · [Adapter and examples][refresh-report]

## Matched adaptive-versus-fixed benchmark

I built the study around a shared full-field startup, causal receipt timing, a common estimator, and one simulated scoring window. The public development grid covers 768 policy runs across 159 paired worlds. Across 30 nonblank development settings, the evidence-gated policy P3 met both fixed-policy improvement criteria in 9. Fixed corridor had lower mean map loss than fixed full-field scanning in all 30. The P4 recovery reserve met both fixed-policy criteria in 2/30. The comparison uses simulated online map error averaged over a common 60 s window. [Authored development commit][development-commit] · [Comparison contract][declaration] · [Per-setting results][development-data] · [Recovery reserve][recovery-report]

The improvement rule uses the upper end of the paired interval for candidate minus fixed mean loss. It must be below −1% of the fixed policy's mean loss against each fixed policy. The included check applies that rule to the archived development summary and verifies that each comparison uses the same paired seeds. [Recalculate the gate from the public CSV](reproduce.md#recalculate-the-development-gate)

I also tested slower scanning and untracked directional drift. In one matched simulated setting, a drift perturbation raised the adaptive-to-fixed loss ratio from 0.8597 to 1.0066. The exploratory report documents conditions, paired intervals, and differences in scoring windows for the scan-speed study. [Authored sensitivity commit][exploration-commit] · [Exploratory report][exploration-report] · [Original figure][exploration-figure]

In the development grid, the full-field fixed scan also beat P3 in all three scan-time settings for small, continuously emitting simulated plumes. The separate timing study compiled a 45.125-second, 516-point instrument proxy from assumed scan parameters. The proxy places a candidate design on the simulation's time axis. [Per-setting results][development-data] · [Instrument proxy and assumptions][exploration-report]

## P5 · Information-gain prototype

I implemented a lookahead policy and compared two search depths under one matched synthetic setting. Relative to the simpler evidence-gated policy P3, the two variants increased mean map loss by 16.33% and 16.88%. Average decision wall time rose from 0.214 s to 2.122 s and 9.006 s. The record is a single-seed engineering check. [Authored commit][p5-commit] · [Engineering log and checks][p5-report]

[audit-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/bba1653e6d6a328697468a835fa98ec81bb6e693
[audit-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/bba1653e6d6a328697468a835fa98ec81bb6e693/PlumeScanner/docs/reviews/code-review-2026-10-29.md
[c2-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/3c93923493cc592eb5023268e78b21323f2fef0b
[c2-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/3c93923493cc592eb5023268e78b21323f2fef0b/PlumeScanner/docs/scan-order-study.md
[c3-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2eed618c983e1836f79e960cd27befadd6777f8d
[c3-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner/docs/c3-active-sensing/README.md
[refresh-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/acd8d60161d4e53cc7a358b80daac151e9e93770
[refresh-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/acd8d60161d4e53cc7a358b80daac151e9e93770/PlumeScanner/docs/source-activity-refresh.md
[development-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/a5198d0005311136ba93b81dea1961d05a8b9181
[declaration]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md
[development-data]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv
[recovery-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/d18a42a72b43ef69213153e552c9d66101a8edc5/PlumeScanner/docs/recovery-reserve.md
[exploration-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2d1e5df5909367cc058b164677f37290708a335d
[exploration-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2d1e5df5909367cc058b164677f37290708a335d/PlumeScanner/docs/studies/adaptive-vs-fixed/exploratory/REPORT.md
[exploration-figure]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2d1e5df5909367cc058b164677f37290708a335d/PlumeScanner/docs/studies/adaptive-vs-fixed/exploratory/figures/headline.png
[p5-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/be30a5b03d212b9831cbf581c735242444b360a7
[p5-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/be30a5b03d212b9831cbf581c735242444b360a7/PlumeScanner/docs/studies/adaptive-vs-fixed/P5-dev-log.md
