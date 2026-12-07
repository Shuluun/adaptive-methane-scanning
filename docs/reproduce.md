# Verify the scanning results

[Portfolio home](../README.md) · [Contribution record](contributions.md)

| Check | What it produces | Evidence scope |
| --- | --- | --- |
| [Development gate](#recalculate-the-development-gate) | Counts of settings where each adaptive policy cleared both fixed baselines | Recalculation from published paired summaries |
| [STFC archive comparison](#redraw-the-open-path-archive-comparison) | Comparison figure with paired intervals | Rendering from reported open-path archive estimates |
| [C2 scan-order demo](#run-the-c2-scan-order-demo) | Two routes, delivered readings, and online mean squared error | One fixed synthetic case |
| [C3 active-sensing demo](#run-the-c3-active-sensing-demo) | The first observation history, second scan, and completion receipts | One interface example |

## Recalculate the development gate

From the portfolio root, save the CSV from the pinned public revision and run the standard-library Python checker. The storage revision is `a5198d0`. The CSV records `d18a42a` as the run commit. [Pinned CSV][csv] · [Study declaration][declaration]

```powershell
curl.exe -fL -o summary.csv "https://raw.githubusercontent.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv"
python scripts/check_development_summary.py summary.csv --expected-sha256 f42d079682289eafc458e08ded96360008c5dc778c6c8fff6911328f64883803
```

Expected counts are **9/30** for the evidence-gated policy P3 and **2/30** for the recovery-reserve policy P4. Each count requires both fixed comparisons to clear the improvement threshold. The mean loss of the fixed corridor P1 was lower than the mean loss of the fixed full-field scan P0 in **30/30** conditions.

The checker confirms five matching development seeds per nonblank condition and applies the 1% practical threshold to the published paired intervals. It reads an aggregate CSV, so the intervals come from the archived runs. The metric is simulated 60-second online reconstruction error. [Comparison and scoring details][declaration]

With Matplotlib installed, regenerate the 30-condition figure from the same checked file. The value in each cell is the number of fixed baselines for which the published interval crossed the improvement gate. The grid lists the nominal scan-time ratio, using the estimator's 6-second half-life as the denominator. [Published figure](figures/development-gates.png)

```powershell
python scripts/plot_development_gates.py summary.csv docs/figures/development-gates.png
```

## Redraw the open-path archive comparison

With Matplotlib installed, redraw this figure from the aggregate estimates derived from two public STFC archives. Negative values indicate lower reconstruction error relative to the reference named on the row. [Aggregate estimates](../evidence/archive-comparisons.csv) · [Archive methods and source data](archive-replays.md)

```powershell
python scripts/plot_archive_comparisons.py evidence/archive-comparisons.csv docs/figures/archive-policy-effects.png
```

## Run the C2 scan-order demo

Follow the setup instructions in a fresh clone and check out revision `3c93923493cc592eb5023268e78b21323f2fef0b` before installing. From the installed `PlumeScanner` directory, run `scripts/run-scan-order-demo.py`. It writes `outputs/scan-order-demo/RESULTS.json`, the two routes and their readings. Check that both routes start from the same full-scan observation history, pay their planning fees from the same 8-second action budget, and use the same 12-second scoring window. The published Windows acceptance run reports 159 passing scoped tests. [Pinned C2 setup and acceptance record][c2]

## Run the C3 active-sensing demo

Follow the setup instructions in a fresh clone and check out revision `2eed618c983e1836f79e960cd27befadd6777f8d` before installing. Run `scripts/run-c3-demo.py` from `PlumeScanner`. In `outputs/c3-software-demo/RESULTS.json`, inspect the observation history available at each choice and the separate scan completion receipts. The published Windows acceptance run reports 157 passing scoped tests. The 24 historical test cases have separate archived results and reported detection and delay. [Pinned C3 setup, acceptance, and historical results][c3]

[csv]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv
[declaration]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md
[c2]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/3c93923493cc592eb5023268e78b21323f2fef0b/PlumeScanner/docs/scan-order-study.md
[c3]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner/docs/c3-active-sensing/README.md
