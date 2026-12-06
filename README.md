# Shulun Gao · Adaptive methane scanning

**UC Berkeley Undergraduate Research Apprentice Program · Fall 2026**

I developed and evaluated ways for a mechanically steered methane sensor to choose where to measure next. My work on the Berkeley PlumeScanner project spans scan planning, observation delivery, and controlled comparisons with fixed scanning. The linked GitHub commits show the changes I contributed. The linked reports describe how each result was obtained.

[Contribution record](docs/contributions.md) · [中文导览](README.zh-CN.md) · [GitHub profile](https://github.com/Shuluun)

## Selected work

| Contribution | What a reader can verify |
| --- | --- |
| **Numerical audit and verification** | I audited the scanner’s comparisons and added checks for invalid losses, mismatched pairs, and snapshots. [Audit findings and regression coverage][audit] |
| **Scan-order planning** | I added directed column planning, a route audit, and a runnable comparison that starts both routes from the same state, charges planning time, and scores both over the same window. [Demo and release checks][c2] |
| **Two-step active sensing** | I built an opt-in Bayesian planner and an interface for delivered readings and completion receipts. In the historical synthetic comparison, fixed and adaptive methods each confirmed 7/12 positives, with a longer mean capped delay under adaptive feedback. [Interface and paired results][c3] |
| **Refreshing evidence for a known source** | I implemented a request for a timely reading, including reuse of a recent observation and a budget check before scheduling a new full scan. [Adapter contract and examples][source-activity] |
| **Fair adaptive-versus-fixed comparison** | I built a matched simulation benchmark with a shared startup, estimator, and scoring clock. The evidence-gated policy met both fixed-baseline improvement criteria in 9/30 nonblank development settings. [Study declaration][declaration] · [Development results][development] |
| **Information-gain prototype** | I implemented and tested a lookahead comparison on one matched synthetic case. Both tested depths raised simulated map loss and took longer per decision than the simpler policy. [Engineering record][p5] |

One finding I would carry into the next experiment is to test the baseline under the same conditions as adaptation. In the published directional-drift sensitivity, a fixed-wind adaptive policy’s loss relative to fixed full scanning went from **0.8597 to 1.0066** in one matched simulated setting. That shift illustrates how an apparently useful policy can lose its advantage when the assumed transport direction changes. [Paired sensitivity report][exploration]

## Project credit

Berkeley’s Expert Systems Technologies Lab maintains the PlumeScanner research platform. The team’s existing work supplied the scanner compiler, estimator, acquisition interfaces, and simulator. The contributions linked above are my additions and evaluations on top of that platform. The numerical evidence comes from simulated development or software checks.

[audit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/bba1653e6d6a328697468a835fa98ec81bb6e693/PlumeScanner/docs/reviews/code-review-2026-10-29.md
[c2]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/3c93923493cc592eb5023268e78b21323f2fef0b/PlumeScanner/docs/scan-order-study.md
[c3]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner/docs/c3-active-sensing/README.md
[source-activity]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/acd8d60161d4e53cc7a358b80daac151e9e93770/PlumeScanner/docs/source-activity-refresh.md
[declaration]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md
[development]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv
[exploration]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2d1e5df5909367cc058b164677f37290708a335d/PlumeScanner/docs/studies/adaptive-vs-fixed/exploratory/REPORT.md
[p5]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/be30a5b03d212b9831cbf581c735242444b360a7/PlumeScanner/docs/studies/adaptive-vs-fixed/P5-dev-log.md
