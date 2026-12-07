# PlumeScanner work on my other branches

[`../PlumeScanner/`](../PlumeScanner/) is a snapshot of my `shulun/adaptive-vs-fixed` branch at lab commit `9c1ce8c`. Two of my other lab branches split off from older commits and were never merged into that branch. This folder keeps the files each of them added or changed, at the paths they have under `PlumeScanner/`. These files are overlays, not a complete tree. To run them, check out the full branch from the lab repository or copy the overlay onto the base commit given below.

| Folder | Lab branch and tip | Base commit | What it adds |
| --- | --- | --- | --- |
| [`c3-active-sensing/`](c3-active-sensing/) | `shulun/c3-active-sensing` at [`2eed618`](https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/tree/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner), 2026-11-01 | `5cac633` | **C2 scan order** (`3c93923`, also the whole of `shulun/scan-order-study`): fixed-support column orders B versus L_up, an R2 dynamic and mechanics check, and a scan-order demo. **C3 two-stage sensing** (`2eed618`): a finite Bayesian two-stage scan-design prototype, an active-rescan study with a locked threshold, historical analysis records and a demo. 36 files, all new, with 5 test modules. |
| [`p5-info-gain/`](p5-info-gain/) | `shulun/p5-info-gain` at [`be30a5b`](https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/tree/be30a5b03d212b9831cbf581c735242444b360a7/PlumeScanner), 2026-12-02 | `d18a42a` | **P5 information-gain scan planning**: the policy, its execution hook, a `p5-smoke` runner mode, the design note and the development log, and 11 tests. 14 files; 9 of them modify files that already existed, so the full diff is in [`p5-info-gain.patch`](p5-info-gain/p5-info-gain.patch). |

Status. The C2 and C3 results are documented in `c3-active-sensing/docs/scan-order-study.md` and `c3-active-sensing/docs/c3-active-sensing/README.md`. P5 reached only an engineering smoke test (one seed, one cell). In that test, depth 1 and depth 2 had 16.3% and 16.9% higher loss than P3, and each decision took 10 to 40 times longer. P5 was therefore not included in the frozen comparison or the sealed test.

The files were copied byte for byte with `git archive` from the branch tips above. They add no generated runs.
